# A PLASIMO output directory: all files `<prefix>_*` written by one run.

"""
    PlasimoOutput(dir; prefix=nothing, mesh=nothing, dim=nothing, structured=nothing)

The output of one PLASIMO drift-diffusion run in directory `dir` (the
`Directory` of `MainIterConfig`). `prefix` is the run's `Prefix`; it may be
omitted when `dir` holds a single `<prefix>_inputfile.gum`.

The copied input file `<prefix>_inputfile.gum` supplies the context that the
header-less unstructured output needs: grid type, gmsh mesh file, coordinate
system. The mesh is looked up at the `File` path of the `Grid` block (with
`\$(...)` expanded), then by name in `dir` and its parent; pass `mesh` (a path or
[`GmshMesh`](@ref)) to override. Without a mesh, unstructured data can still be
read, but cells cannot be drawn.

Index with a file key, e.g. `out["plasma_densities"]` ([`DataFile`](@ref)), and
`out["plasma_densities", "e"]` ([`FieldSeries`](@ref)). See `keys(out)`,
`histories(out)`, `history(out, key)`.
"""
mutable struct PlasimoOutput
    const dir::String
    const prefix::String
    const input::Union{Nothing,GumNode}
    dim::Int                          # 0 until a field file tells (see `refresh!`)
    const structured::Union{Nothing,Bool}   # nothing: unknown (no input file), detected per file
    const coordsys::String
    const mesh::Union{Nothing,GmshMesh}
    const species::Union{Nothing,Vector{String}}
    const files::Dict{String,String}        # key => path, field files
    const histories::Dict{String,String}    # key => path, tables
    const opened::Dict{String,DataFile}
    const openedhist::Dict{String,HistoryTable}
end

function _prefixes(dir)
    [f[1:end-length("_inputfile.gum")] for f in readdir(dir) if endswith(f, "_inputfile.gum")]
end

"""
    readspecies(path) -> Vector{String}

Species names from a `<prefix>_specieslist_latex.tex` file, converted to
PLASIMO notation (`\$\\spec{He_2^+}\$` becomes `He2+`, `He[*]` becomes `He*`).
"""
function readspecies(path::AbstractString)
    sp = String[]
    for l in eachline(path)
        m = match(r"^\s*\d+\s*&\s*\$\\spec\{(.*)\}\$\s*&", l)
        m === nothing && continue
        push!(sp, replace(m[1], r"[_^{}\[\]\\ ]" => ""))
    end
    return sp
end

function _find_mesh(input, dir)
    input === nothing && return nothing
    g = get(input, "Grid", nothing)
    g === nothing && return nothing
    f = gumvalue(g, "File", nothing)
    f === nothing && return nothing
    p = expandvars(f)
    for cand in (p, joinpath(dir, basename(p)), joinpath(dirname(normpath(dir)), basename(p)))
        isfile(cand) && return cand
    end
    @warn "gmsh mesh $p not found (also looked in $dir and its parent); pass `mesh=`"
    return nothing
end

function PlasimoOutput(dir::AbstractString; prefix::Union{Nothing,AbstractString}=nothing,
                       mesh=nothing, dim::Union{Nothing,Int}=nothing, structured::Union{Nothing,Bool}=nothing)
    isdir(dir) || error("$dir is not a directory")
    allprefixes = _prefixes(dir)
    if prefix === nothing
        length(allprefixes) == 1 ||
            error(isempty(allprefixes) ? "no *_inputfile.gum in $dir; pass `prefix`" :
                  "several runs in $dir ($(join(allprefixes, ", "))); pass `prefix`")
        prefix = allprefixes[1]
    end
    prefix = String(prefix)
    inputpath = joinpath(dir, prefix * "_inputfile.gum")
    input = isfile(inputpath) ? readgum(inputpath) : nothing

    gridnode = input === nothing ? nothing : get(input, "Grid", nothing)
    gtype = gridnode === nothing ? "" : gumvalue(gridnode, "Type", "")
    coordsys = lowercase(gtype) == "cylindrical" ? "cylindrical" :
               gridnode !== nothing && lowercase(gumvalue(gridnode, "X3Type", "")) == "cylindrical" ? "cylindrical" :
               "cartesian"
    if structured === nothing && !isempty(gtype)
        structured = uppercase(gtype) != "GMSH"
    end

    if mesh isa AbstractString
        mesh = readgmsh(mesh)
    elseif mesh === nothing && structured === false
        mp = _find_mesh(input, dir)
        mesh = mp === nothing ? nothing : readgmsh(mp)
    end
    if dim === nothing && mesh !== nothing
        dim = mesh.dim
    end

    spfile = joinpath(dir, prefix * "_specieslist_latex.tex")
    species = isfile(spfile) ? readspecies(spfile) : nothing

    files, hist = _scanfiles(dir, prefix)
    dim === nothing && (dim = _files_dim(dir, files))
    PlasimoOutput(String(dir), prefix, input, something(dim, 0), structured,
                  coordsys, mesh, species, files, hist, Dict{String,DataFile}(), Dict{String,HistoryTable}())
end

# Field files and history tables of the run `prefix` in `dir`, as key => path.
function _scanfiles(dir, prefix)
    # files of runs whose prefix extends ours (`needle_u` vs `needle`) are not ours
    others = filter(p -> p != prefix && startswith(p, prefix * "_"), _prefixes(dir))
    files = Dict{String,String}(); hist = Dict{String,String}()
    for f in readdir(dir)
        (startswith(f, prefix * "_") && endswith(f, ".dat")) || continue
        any(p -> startswith(f, p * "_"), others) && continue
        key = f[length(prefix)+2:end-4]
        path = joinpath(dir, f)
        if occursin("history", key) || key == "times"
            hist[key] = path
        elseif key != "status" && _isfieldfile(path)
            files[key] = path
        end
    end
    return files, hist
end

# Dimension from the first field file with a header; `nothing` without field files.
function _files_dim(dir, files)
    for (_, p) in sort!(collect(files))
        d = _header_dim(p)
        d === nothing || return d
    end
    isempty(files) || error("cannot determine the dimension of the output in $dir; pass `dim`")
    return nothing
end

function _isfieldfile(path)
    open(path) do io
        eof(io) ? false : startswith(readline(io), "# time =")
    end
end

# Number of coordinate columns from the header of the first snapshot, if any.
function _header_dim(path)
    hdr = String[]
    open(path) do io
        readline(io)
        while !eof(io)
            l = readline(io)
            startswith(l, '#') || (isempty(strip(l)) && isempty(hdr)) || break
            isempty(strip(l)) || push!(hdr, l)
        end
    end
    cols = _columns(hdr)
    cols === nothing && return nothing
    return count(c -> c.iscoord, cols)
end

"""
    keys(out) -> Vector{String}

Keys of the field files, `<region>_<quantity>` (e.g. `"plasma_densities"`).
"""
Base.keys(out::PlasimoOutput) = sort!(collect(keys(out.files)))
Base.haskey(out::PlasimoOutput, key::AbstractString) = haskey(out.files, key)

function _region_quantity(out::PlasimoOutput, key)
    regions = String["interior"]
    if out.input !== nothing && haskey(out.input, "Grid")
        geo = get(out.input["Grid"], "Geometry", nothing)
        geo === nothing || append!(regions, gumvalue(r, "Name", "") for r in findall(geo, "Region"))
    end
    for r in sort!(regions; by=length, rev=true)
        startswith(key, r * "_") && return r, key[length(r)+2:end]
    end
    i = findfirst('_', key)
    return i === nothing ? ("", key) : (key[1:i-1], key[i+1:end])
end

function Base.getindex(out::PlasimoOutput, key::AbstractString)
    haskey(out.opened, key) && return out.opened[key]
    path = get(out.files, key) do
        throw(KeyError("$key (files: $(join(keys(out), ", ")))"))
    end
    region, quantity = _region_quantity(out, key)
    df = DataFile(path; key, region, quantity, dim=out.dim == 0 ? nothing : out.dim, structured=out.structured,
                  mesh=out.mesh, species=out.species, coordsys=out.coordsys)
    out.opened[key] = df
    return df
end

Base.getindex(out::PlasimoOutput, key::AbstractString, var::AbstractString) = out[key][var]

"""
    histories(out) -> Vector{String}

Keys of the history tables: `*_history_*` files (volume averages, electrode
`Current`, `ElectrodePotential` etc. when the `HistoryData` has an
`OutputFile`), `status_history` and `times`.
"""
histories(out::PlasimoOutput) = sort!(collect(keys(out.histories)))

"""
    history(out, key) -> HistoryTable

The history table `key` (see [`histories`](@ref)), read once and updated by
`refresh!(out)`.
"""
function history(out::PlasimoOutput, key::AbstractString)
    get!(out.openedhist, key) do
        readhistory(get(out.histories, key) do
            throw(KeyError("$key (histories: $(join(histories(out), ", ")))"))
        end)
    end
end

"""
    refresh!(out)

Pick up new snapshots in the opened files, new rows in the opened history
tables, and new output files.
"""
function refresh!(out::PlasimoOutput)
    files, hist = _scanfiles(out.dir, out.prefix)
    merge!(out.files, files); merge!(out.histories, hist)
    out.dim == 0 && (out.dim = something(_files_dim(out.dir, out.files), 0))   # opened before the first output
    foreach(refresh!, values(out.opened))
    foreach(refresh!, values(out.openedhist))
    return out
end

"""
    axisnames(out) -> NTuple{3,String}

Coordinate names: `("x", "y", "z")`, or `("z", "r", "φ")` for cylindrical runs.
"""
axisnames(out::PlasimoOutput) = AXISNAMES[out.coordsys]

_gridkind(out::PlasimoOutput) = out.structured === nothing ? "grid type unknown" : out.structured ? "structured" : "unstructured"

function Base.show(io::IO, out::PlasimoOutput)
    print(io, "PlasimoOutput(", repr(out.prefix), ", ", out.dim, "D ", _gridkind(out),
          ", ", length(out.files), " field files)")
end

function Base.show(io::IO, ::MIME"text/plain", out::PlasimoOutput)
    println(io, "PlasimoOutput ", repr(out.prefix), " in ", out.dir)
    println(io, "  ", out.dim, "D, ", _gridkind(out), ", ", out.coordsys,
            out.mesh === nothing ? "" : ", mesh $(out.mesh)")
    out.species === nothing || println(io, "  species: ", join(out.species, ", "))
    println(io, "  fields:    ", join(keys(out), ", "))
    print(io, "  histories: ", join(histories(out), ", "))
end
