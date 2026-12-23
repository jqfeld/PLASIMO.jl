# Lazy reader for PLASIMO field output files (`<prefix>_<region>_<quantity>.dat`).
#
# A file holds a sequence of snapshots, each starting with `# time = t`. Within
# a snapshot there are one or more blocks of rows `coords... values...`; several
# blocks (`# point location: k`) occur for staggered flux components on
# structured grids. Three header dialects exist:
#
#  * structured 2D/3D:   `# - column 3: densities e`
#  * 1D:                 `#   - column 2: 'densities' [m^-3] [field name n_e]`
#  * unstructured (UCC): no column header at all
#
# On open, only the snapshot offsets and the first snapshot are read. Snapshots
# are parsed on demand and cached.

const AXISNAMES = Dict("cartesian" => ("x", "y", "z"), "cylindrical" => ("z", "r", "φ"))

# Symbols PLASIMO's structured writers use for each quantity; used to name
# the header-less unstructured columns the same way.
const QUANTITY_SYMBOLS = Dict(
    "potential" => "V", "E_magnitude" => "E_magnitude", "chemical_energy_loss" => "Leps",
    "current_density" => "J", "elastic_energy_transfer" => "ElasLoss", "electric_field" => "E",
    "electric_field_vector" => "E", "electron_temperature" => "Te", "mean_electron_energy" => "epsilon",
    "mean_energy_density" => "n", "mean_energy_diffusion" => "D_ElectronEnergy",
    "mean_energy_flux_density" => "phi_ElectronEnergy", "mean_energy_mobility" => "mu_ElectronEnergy",
    "mean_energy_source" => "S", "power_dissipation" => "P", "reduced_electric_field" => "E_N",
)

# SI units as written in the 1D headers; used when a file has no unit info.
const QUANTITY_UNITS = Dict(
    "potential" => "V", "E_magnitude" => "V/m", "chemical_energy_loss" => "W/m^3",
    "current_density" => "A/m^2", "densities" => "m^-3", "elastic_energy_transfer" => "W/m^3",
    "electric_field" => "V/m", "electric_field_vector" => "V/m", "electron_temperature" => "K",
    "mean_electron_energy" => "J", "mean_energy_density" => "J/m^3",
    "mean_energy_flux_density" => "W/m^2", "mean_energy_source" => "W/m^3",
    "power_dissipation" => "W/m^3", "reduced_electric_field" => "V*m^2",
)

"""
    Variable

One named data column of a [`DataFile`](@ref): it lives in block `block` of
each snapshot, value column `column` (after the coordinates).
"""
struct Variable
    name::String
    unit::String
    block::Int
    column::Int
end

struct Block
    grid::AbstractGrid
    nvalues::Int
end

"""
    DataFile

A lazily read PLASIMO field output file. Index it by variable name to get a
[`FieldSeries`](@ref): `df["e"]`. Useful functions: `variables(df)`,
`times(df)`, `grid(df, name)`, `snapshot(df, name, k)`, `refresh!(df)`.
"""
mutable struct DataFile
    path::String
    key::String
    region::String
    quantity::String
    dim::Int
    blocks::Vector{Block}
    vars::Vector{Variable}
    times::Vector{Float64}
    offsets::Vector{Int}           # byte offset (0-based) of each `# time` line
    complete::Bool                 # the last snapshot is fully written
    scanned::Int                   # bytes indexed so far
    cache::Dict{Int,Vector{Matrix{Float64}}}
    cachesize::Int
    recent::Vector{Int}            # cached snapshots other than the first, least recently used first
end

const TIMETAG = codeunits("# time = ")

# Offsets of lines starting with `# time = ` in `bytes`, from byte `start`
# (0-based, must be at a line start).
function _scan_times(bytes::AbstractVector{UInt8}, start::Int; limit::Int=typemax(Int))
    offs = Int[]; ts = Float64[]
    n = length(bytes)
    i = start + 1
    m = length(TIMETAG)
    while i <= n
        if bytes[i] == UInt8('#') && i + m - 1 <= n && view(bytes, i:i+m-1) == TIMETAG
            j = i + m
            while j <= n && bytes[j] != UInt8('\n')
                j += 1
            end
            j > n && break                      # header line not finished yet
            push!(offs, i - 1)
            push!(ts, parse(Float64, strip(String(bytes[i+m:j-1]))))
            length(offs) >= limit && break
            i = j + 1
            continue
        end
        # skip to next line
        k = findnext(==(UInt8('\n')), bytes, i)
        k === nothing && break
        i = k + 1
    end
    return offs, ts
end

_endscomplete(bytes) = length(bytes) >= 3 && bytes[end] == UInt8('\n') && bytes[end-1] == UInt8('\n') && bytes[end-2] == UInt8('\n')

_mmap(path) = filesize(path) == 0 ? UInt8[] : open(io -> Mmap.mmap(io, Vector{UInt8}), path)

_parsefloat(s) = something(tryparse(Float64, s), NaN)

# Parse the text of one snapshot into blocks: (header comment lines, rows).
function _parse_snapshot(text::AbstractString)
    blocks = Vector{Tuple{Vector{String},Vector{Vector{Float64}}}}()
    hdr = String[]; rows = Vector{Vector{Float64}}()
    for line in eachsplit(text, '\n')
        l = strip(line)
        isempty(l) && continue
        if startswith(l, '#')
            if startswith(l, "# point location:") && !isempty(rows)
                push!(blocks, (hdr, rows)); hdr = String[]; rows = Vector{Vector{Float64}}()
            end
            push!(hdr, String(l))
        else
            push!(rows, [_parsefloat(t) for t in eachsplit(l)])
        end
    end
    (isempty(rows) && isempty(hdr)) || push!(blocks, (hdr, rows))
    return blocks
end

function _tomatrix(rows)   # ncols × nrows
    isempty(rows) && return zeros(0, 0)
    n = length(rows[1])
    all(r -> length(r) == n, rows) || error("rows of unequal length (file still being written?)")
    return reduce(hcat, rows)
end

struct ColInfo
    name::String
    unit::String
    iscoord::Bool
end

# Columns described by a header, or `nothing` if the block has none.
function _columns(hdr::Vector{String})
    cols = Dict{Int,ColInfo}()
    dsets = Tuple{UnitRange{Int},String,String}[]
    for l in hdr
        if (m = match(r"^#\s*-\s*column (\d+):\s*'([^']*)'\s*(?:\[([^\]]*)\])?\s*(?:\[(?:field name|component)\s+((?:[^\[\]]|\[[^\]]*\])*)\])?", l)) !== nothing
            k = parse(Int, m[1])
            name = m[4] !== nothing ? m[4] : m[2]
            cols[k] = ColInfo(name, something(m[3], ""), false)
        elseif (m = match(r"^#\s*-\s*column (\d+):\s*(.*?)\s*$", l)) !== nothing
            k = parse(Int, m[1]); s = m[2]
            if (c = match(r"^([xyz]) coordinate$", s)) !== nothing
                cols[k] = ColInfo(c[1], "m", true)
            else
                sp = findfirst(' ', s)
                cols[k] = ColInfo(sp === nothing ? s : s[sp+1:end], "", false)
            end
        elseif (m = match(r"^#\s*\*columns?\s*\[?(\d+)(?::(\d+))?\]?:\s*data set '([^']*)'\s*(?:\[([^\]]*)\])?", l)) !== nothing
            a = parse(Int, m[1]); b = m[2] === nothing ? a : parse(Int, m[2])
            push!(dsets, (a:b, m[3], something(m[4], "")))
        end
    end
    isempty(cols) && return nothing
    if !isempty(dsets)   # 1D dialect: columns outside data sets are coordinates
        insets = reduce(vcat, collect.(first.(dsets)))
        for (k, c) in cols
            k in insets || (cols[k] = ColInfo(c.name, c.unit, true))
        end
    end
    n = maximum(keys(cols))
    return [get(cols, k, ColInfo("col$k", "", false)) for k in 1:n]
end

# The 1D writer names densities `n_e`, `nHe`; the others use the species name.
function _speciesname(name, quantity, species)
    (quantity == "densities" && species !== nothing && !(name in species)) || return name
    for p in ("n_", "n")
        startswith(name, p) && name[length(p)+1:end] in species && return name[length(p)+1:end]
    end
    return name
end

# Names for header-less (unstructured) value columns.
function _infer_names(quantity::String, nvals::Int, dim::Int, species, axes)
    sym = get(QUANTITY_SYMBOLS, quantity, quantity)
    if nvals == 1
        return [sym]
    elseif quantity == "densities" && species !== nothing && length(species) == nvals
        return copy(species)
    elseif nvals == dim
        return [sym * "_" * axes[d] for d in 1:dim]
    else
        return [sym * "_$k" for k in 1:nvals]
    end
end

"""
    DataFile(path; key, region, quantity, dim, structured, mesh, species, coordsys, cachesize=8)

Open a field output file. Normally constructed by [`PlasimoOutput`](@ref),
which supplies the context that header-less unstructured files need:

* `dim`: spatial dimension (needed when the file has no header),
* `structured`: `true`/`false`, or `nothing` to detect from the coordinates,
* `mesh`: [`GmshMesh`](@ref) to match unstructured points to,
* `species`: species names, to name the columns of header-less density files,
* `coordsys`: `"cartesian"` or `"cylindrical"` (names vector components),
* `cachesize`: number of parsed snapshots kept in memory (the first is always kept).
"""
function DataFile(path::AbstractString; key=splitext(basename(path))[1], region="", quantity=key,
                  dim::Union{Nothing,Int}=nothing, structured::Union{Nothing,Bool}=nothing,
                  mesh::Union{Nothing,GmshMesh}=nothing, species=nothing, coordsys="cartesian",
                  cachesize::Int=8)
    bytes = _mmap(path)
    offs, ts = _scan_times(bytes, 0)
    isempty(offs) && error("$path: no `# time =` line; not a PLASIMO field file")
    length(offs) == 1 && !_endscomplete(bytes) &&
        error("$path: the first snapshot is still being written; open the file again in a moment")
    stop = length(offs) > 1 ? offs[2] : length(bytes)
    raw = _parse_snapshot(String(bytes[offs[1]+1:stop]))
    axes = get(AXISNAMES, coordsys, AXISNAMES["cartesian"])
    blocks = Block[]; vars = Variable[]
    cache1 = Matrix{Float64}[]
    nb = length(raw)
    for (b, (hdr, rows)) in enumerate(raw)
        M = _tomatrix(rows)
        ncol = size(M, 1)
        cols = _columns(hdr)
        if cols !== nothing
            length(cols) == ncol || error("$path: header lists $(length(cols)) columns, data has $ncol")
            ci = findall(c -> c.iscoord, cols)
            ci == 1:length(ci) || error("$path: coordinate columns are not first")
            d = length(ci)
            names = [_speciesname(c.name, quantity, species) for c in cols[d+1:end]]
            units = [c.unit for c in cols[d+1:end]]
        else
            d = dim === nothing ? error("$path has no column header; pass `dim`") : dim
            names = _infer_names(quantity, ncol - d, d, species, axes)
            units = fill("", ncol - d)
        end
        dim !== nothing && d != dim && error("$path: $d coordinate columns, expected dim = $dim")
        dim = d
        P = M[1:d, :]
        grid = if structured === true
            StructuredGrid(P; coordsys)
        elseif structured === false || cols === nothing   # only unstructured output lacks headers
            UnstructuredGrid(P, mesh)
        else
            g = try StructuredGrid(P; coordsys) catch; nothing end
            g !== nothing && npoints(g) > 0.2 * prod(size(g)) ? g : UnstructuredGrid(P, mesh)
        end
        push!(blocks, Block(grid, ncol - d))
        push!(cache1, M[d+1:end, :])
        for (j, nm) in enumerate(names)
            u = isempty(units[j]) ? get(QUANTITY_UNITS, quantity, "") : units[j]
            # staggered components on structured grids: one block per axis
            vn = nb > 1 ? nm * "_" * (b <= length(axes) ? axes[b] : string(b)) : nm
            push!(vars, Variable(vn, u, b, j))
        end
    end
    # A staggered file pauses between its component blocks (one per axis) with
    # the blank lines that also end a snapshot.
    length(offs) == 1 && nb >= 1 && nb != dim && any(startswith("# point location:"), raw[1][1]) &&
        error("$path: the first snapshot is still being written ($nb of $dim blocks); open the file again in a moment")
    df = DataFile(String(path), String(key), String(region), String(quantity), dim, blocks, vars,
                  ts, offs, true, length(bytes), Dict(1 => cache1), cachesize, Int[])
    df.complete = _lastcomplete(df, bytes)
    return df
end

"""
    refresh!(df) -> Int

Index snapshots appended since the file was opened (e.g. by a running
simulation). Returns the number of new complete snapshots. A file that was
rewritten (the run was started again) is indexed anew, assuming the same
grid; the result is then the change in the number of snapshots.
"""
function refresh!(df::DataFile)
    bytes = _mmap(df.path)
    if !_stillindexed(df, bytes)
        offs, ts = _scan_times(bytes, 0)
        isempty(offs) && error("$(df.path) was rewritten and holds no snapshot yet; refresh! again in a moment")
        nc0 = nsnapshots(df)
        df.offsets = offs; df.times = ts
        empty!(df.cache); empty!(df.recent)
        df.scanned = length(bytes)
        df.complete = _lastcomplete(df, bytes)
        return nsnapshots(df) - nc0
    end
    length(bytes) == df.scanned && return 0
    start = df.offsets[end]
    offs, ts = _scan_times(bytes, start)
    if !isempty(offs) && offs[1] == start
        popfirst!(offs); popfirst!(ts)
    end
    nc0 = nsnapshots(df)
    append!(df.offsets, offs); append!(df.times, ts)
    df.scanned = length(bytes)
    df.complete = _lastcomplete(df, bytes)
    return nsnapshots(df) - nc0
end

# Does the file still hold the indexed snapshots? Checks that the last indexed
# `# time` line is where it was.
function _stillindexed(df::DataFile, bytes)
    length(bytes) >= df.scanned || return false
    offs, ts = _scan_times(bytes, df.offsets[end]; limit=1)
    return !isempty(offs) && offs[1] == df.offsets[end] && ts[1] == df.times[end]
end

"""
    times(df) -> Vector{Float64}

Times of the complete snapshots, in s. A last snapshot that is still being
written is excluded (see [`refresh!`](@ref)).
"""
times(df::DataFile) = df.complete ? df.times : df.times[1:end-1]

"""
    nsnapshots(df)
"""
nsnapshots(df::DataFile) = length(times(df))

"""
    variables(df) -> Vector{String}
"""
variables(df::DataFile) = [v.name for v in df.vars]

function _var(df::DataFile, name::AbstractString)
    i = findfirst(v -> v.name == name, df.vars)
    i === nothing && throw(KeyError("$name (variables of $(df.key): $(join(variables(df), ", ")))"))
    return df.vars[i]
end

"""
    grid(df[, name]) -> AbstractGrid

Grid of variable `name` (default: the first variable).
"""
grid(df::DataFile, name::AbstractString) = df.blocks[_var(df, name).block].grid
grid(df::DataFile) = df.blocks[1].grid

"""
    unit(df, name) -> String
"""
unit(df::DataFile, name::AbstractString) = _var(df, name).unit

# End (exclusive byte offset) of snapshot k in the current file contents: the
# next `# time` line, which may have been appended after indexing.
function _snapshot_stop(df::DataFile, bytes, k::Int)
    k < length(df.offsets) && return df.offsets[k+1]
    offs, _ = _scan_times(bytes, df.offsets[k]; limit=2)
    return length(offs) > 1 ? offs[2] : length(bytes)
end

# Is the last indexed snapshot fully written? It is if another snapshot
# follows; otherwise the file must end with the snapshot terminator and the
# snapshot must hold all blocks and rows (a pause between the blocks of a
# staggered file also ends in blank lines).
function _lastcomplete(df::DataFile, bytes)
    n = length(df.offsets)
    _snapshot_stop(df, bytes, n) < length(bytes) && return true
    _endscomplete(bytes) || return false
    try
        _read_snapshot(df, bytes, n)
        return true
    catch
        return false
    end
end

# All value columns of snapshot k, one `nvalues × npoints` matrix per block.
function _snapshot_blocks(df::DataFile, k::Int)
    1 <= k <= nsnapshots(df) || throw(BoundsError(times(df), k))
    if haskey(df.cache, k)
        k == 1 || (filter!(!=(k), df.recent); push!(df.recent, k))
        return df.cache[k]
    end
    out = _read_snapshot(df, _mmap(df.path), k)
    while length(df.recent) >= max(df.cachesize - 1, 1)   # drop the least recently used
        delete!(df.cache, popfirst!(df.recent))
    end
    df.cache[k] = out
    k == 1 || push!(df.recent, k)
    return out
end

function _read_snapshot(df::DataFile, bytes, k::Int)
    stop = _snapshot_stop(df, bytes, k)
    raw = _parse_snapshot(String(bytes[df.offsets[k]+1:stop]))
    length(raw) == length(df.blocks) ||
        error("$(df.path): snapshot $k has $(length(raw)) blocks, expected $(length(df.blocks)) (still being written?)")
    out = Matrix{Float64}[]
    for (b, (_, rows)) in enumerate(raw)
        M = _tomatrix(rows)
        g = df.blocks[b].grid
        size(M, 2) == npoints(g) ||
            error("$(df.path): snapshot $k block $b has $(size(M, 2)) rows, expected $(npoints(g)) (still being written?)")
        push!(out, M[df.dim+1:end, :])
    end
    return out
end

"""
    snapshot(df, name, k) -> Vector{Float64}

Values of variable `name` at snapshot `k`, in file order (one per grid point).
See [`field`](@ref) for values arranged on the grid.
"""
function snapshot(df::DataFile, name::AbstractString, k::Integer)
    v = _var(df, name)
    return _snapshot_blocks(df, Int(k))[v.block][v.column, :]
end

"""
    field(df, name, k)

Values of `name` at snapshot `k` arranged on the grid: an `N`-dimensional
array (`NaN` outside the domain) for structured grids, a vector in file order
for unstructured ones.
"""
function field(df::DataFile, name::AbstractString, k::Integer)
    g = grid(df, name)
    v = snapshot(df, name, k)
    return g isa StructuredGrid ? toarray(g, v) : v
end

"""
    timeindex(df, t) -> Int

Index of the snapshot nearest to time `t`.
"""
timeindex(df::DataFile, t::Real) = argmin(abs.(times(df) .- t))

function Base.show(io::IO, df::DataFile)
    print(io, "DataFile(", repr(df.key), ", ", df.dim, "D, ", nsnapshots(df), " snapshots)")
end

function Base.show(io::IO, ::MIME"text/plain", df::DataFile)
    println(io, "DataFile ", repr(df.key), " (", df.path, ")")
    ts = times(df)
    println(io, "  ", length(ts), " snapshots", isempty(ts) ? "" : ", t = $(ts[1]) to $(ts[end]) s",
            df.complete ? "" : " (+1 being written)")
    for (b, blk) in enumerate(df.blocks)
        vs = filter(v -> v.block == b, df.vars)
        println(io, "  ", blk.grid, ": ", join((isempty(v.unit) ? v.name : "$(v.name) [$(v.unit)]" for v in vs), ", "))
    end
end

"""
    FieldSeries

One variable of a [`DataFile`](@ref) over time: `fs = df["e"]`. `fs[k]` is
[`field`](@ref)`(df, "e", k)`, `fs(t)` the snapshot nearest to time `t`;
`times(fs)`, `grid(fs)`, `unit(fs)`, `length(fs)`.
"""
struct FieldSeries
    file::DataFile
    name::String
end

Base.getindex(df::DataFile, name::AbstractString) = (_var(df, name); FieldSeries(df, String(name)))
Base.getindex(df::DataFile, name::AbstractString, k::Integer) = field(df, name, k)
Base.haskey(df::DataFile, name::AbstractString) = any(v -> v.name == name, df.vars)
Base.keys(df::DataFile) = variables(df)

Base.getindex(fs::FieldSeries, k::Integer) = field(fs.file, fs.name, k)
Base.length(fs::FieldSeries) = nsnapshots(fs.file)
Base.firstindex(::FieldSeries) = 1
Base.lastindex(fs::FieldSeries) = length(fs)
Base.iterate(fs::FieldSeries, k=1) = k > length(fs) ? nothing : (fs[k], k + 1)
Base.eltype(::Type{FieldSeries}) = Array{Float64}
(fs::FieldSeries)(t::Real) = fs[timeindex(fs.file, t)]
times(fs::FieldSeries) = times(fs.file)
grid(fs::FieldSeries) = grid(fs.file, fs.name)
unit(fs::FieldSeries) = unit(fs.file, fs.name)
snapshot(fs::FieldSeries, k::Integer) = snapshot(fs.file, fs.name, k)

Base.show(io::IO, fs::FieldSeries) =
    print(io, "FieldSeries(", repr(fs.name), " in ", repr(fs.file.key), ", ", length(fs), " snapshots, ", grid(fs), ")")
