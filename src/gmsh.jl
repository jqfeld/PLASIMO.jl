# Reader for gmsh ASCII mesh files (MSH 2.2 and 4.1), as used by PLASIMO's
# unstructured (UCC) models.

# gmsh element type => (dimension, number of corner nodes)
const GMSH_ELEMENTS = Dict{Int,Tuple{Int,Int}}(
    15 => (0, 1),
    1 => (1, 2), 8 => (1, 2), 26 => (1, 2), 27 => (1, 2), 28 => (1, 2),
    2 => (2, 3), 9 => (2, 3), 20 => (2, 3), 21 => (2, 3), 22 => (2, 3), 23 => (2, 3), 24 => (2, 3), 25 => (2, 3),
    3 => (2, 4), 10 => (2, 4), 16 => (2, 4),
    4 => (3, 4), 11 => (3, 4), 29 => (3, 4), 30 => (3, 4), 31 => (3, 4),
    5 => (3, 8), 12 => (3, 8), 17 => (3, 8), 92 => (3, 8), 93 => (3, 8),
    6 => (3, 6), 13 => (3, 6), 18 => (3, 6), 90 => (3, 6), 91 => (3, 6),
    7 => (3, 5), 14 => (3, 5), 19 => (3, 5),
)

const GMSH_NNODES = Dict{Int,Int}(
    15 => 1, 1 => 2, 2 => 3, 3 => 4, 4 => 4, 5 => 8, 6 => 6, 7 => 5,
    8 => 3, 9 => 6, 10 => 9, 11 => 10, 12 => 27, 13 => 18, 14 => 14,
    16 => 8, 17 => 20, 18 => 15, 19 => 13, 20 => 9, 21 => 10, 22 => 12, 23 => 15,
    24 => 15, 25 => 21, 26 => 4, 27 => 5, 28 => 6, 29 => 20, 30 => 35, 31 => 56,
    90 => 40, 91 => 75, 92 => 64, 93 => 125,
)

"""
    GmshMesh

A gmsh mesh. `nodes` is `3 × nnodes`; element `i` has gmsh type `eltype[i]`,
dimension `eldim[i]`, corner nodes `elements[i]` (indices into the columns of
`nodes`, higher-order nodes dropped) and physical group `physical[i]` (0 if none).
`physicalnames[(dim, tag)]` names the physical groups. `dim` is the highest
element dimension.
"""
struct GmshMesh
    dim::Int
    nodes::Matrix{Float64}
    elements::Vector{Vector{Int}}
    eltype::Vector{Int}
    eldim::Vector{Int}
    physical::Vector{Int}
    physicalnames::Dict{Tuple{Int,Int},String}
    path::String
end

Base.show(io::IO, m::GmshMesh) = print(io, "GmshMesh($(m.dim)D, $(size(m.nodes, 2)) nodes, ",
    count(==(m.dim), m.eldim), " cells, ", length(m.eldim), " elements)")

"""
    readgmsh(path) -> GmshMesh

Read an ASCII gmsh `.msh` file, format 2.2 or 4.1.
"""
function readgmsh(path::AbstractString)
    lines = readlines(path)
    i = findfirst(==("\$MeshFormat"), strip.(lines))
    i === nothing && error("$path: no \$MeshFormat section")
    hdr = split(lines[i+1])
    ver = parse(Float64, hdr[1])
    hdr[2] == "0" || error("$path: binary gmsh files are not supported")
    if ver < 3
        return _readgmsh2(lines, path)
    elseif ver >= 4.1
        return _readgmsh4(lines, path)
    else
        error("$path: unsupported gmsh format version $ver (2.2 and 4.1 are read; convert with `gmsh -format msh41`)")
    end
end

function _sections(lines)
    secs = Dict{String,UnitRange{Int}}()
    i = 1
    while i <= length(lines)
        l = strip(lines[i])
        if startswith(l, "\$") && !startswith(l, "\$End")
            name = l[2:end]
            j = i + 1
            while j <= length(lines) && strip(lines[j]) != "\$End" * name
                j += 1
            end
            secs[name] = (i+1):(j-1)
            i = j
        end
        i += 1
    end
    return secs
end

function _physnames(lines, secs)
    names = Dict{Tuple{Int,Int},String}()
    haskey(secs, "PhysicalNames") || return names
    r = secs["PhysicalNames"]
    for l in lines[r[2:end]]
        m = match(r"^\s*(\d+)\s+(\d+)\s+\"(.*)\"", l)
        m === nothing && continue
        names[(parse(Int, m[1]), parse(Int, m[2]))] = m[3]
    end
    return names
end

function _finish(nodes, tagmap, elems, types, phys, names, path)
    conn = Vector{Vector{Int}}(undef, length(elems))
    dims = Vector{Int}(undef, length(elems))
    for (k, (t, ns)) in enumerate(zip(types, elems))
        d, nc = get(GMSH_ELEMENTS, t) do
            error("$path: unsupported gmsh element type $t")
        end
        dims[k] = d
        conn[k] = [tagmap[ns[j]] for j in 1:nc]
    end
    GmshMesh(maximum(dims; init=0), nodes, conn, types, dims, phys, names, String(path))
end

function _readgmsh2(lines, path)
    secs = _sections(lines)
    rn = secs["Nodes"]
    nn = parse(Int, lines[rn[1]])
    nodes = Matrix{Float64}(undef, 3, nn)
    tagmap = Dict{Int,Int}()
    for k in 1:nn
        f = split(lines[rn[1]+k])
        tagmap[parse(Int, f[1])] = k
        for d in 1:3
            nodes[d, k] = parse(Float64, f[1+d])
        end
    end
    re = secs["Elements"]
    ne = parse(Int, lines[re[1]])
    elems = Vector{Vector{Int}}(undef, ne)
    types = Vector{Int}(undef, ne)
    phys = Vector{Int}(undef, ne)
    for k in 1:ne
        f = parse.(Int, split(lines[re[1]+k]))
        types[k] = f[2]
        ntags = f[3]
        phys[k] = ntags >= 1 ? f[4] : 0
        elems[k] = f[4+ntags:end]
    end
    _finish(nodes, tagmap, elems, types, phys, _physnames(lines, secs), path)
end

function _readgmsh4(lines, path)
    secs = _sections(lines)
    # entity (dim, tag) => first physical tag
    entphys = Dict{Tuple{Int,Int},Int}()
    if haskey(secs, "Entities")
        r = secs["Entities"]
        counts = parse.(Int, split(lines[r[1]]))
        li = r[1] + 1
        for d in 0:3, _ in 1:counts[d+1]
            f = split(lines[li]); li += 1
            tag = parse(Int, f[1])
            off = d == 0 ? 5 : 8            # points: tag x y z nphys...; others: tag bbox(6) nphys...
            np = parse(Int, f[off])
            entphys[(d, tag)] = np > 0 ? abs(parse(Int, f[off+1])) : 0
        end
    end
    r = secs["Nodes"]
    nblocks, nn = parse.(Int, split(lines[r[1]]))[1:2]
    nodes = Matrix{Float64}(undef, 3, nn)
    tagmap = Dict{Int,Int}()
    li = r[1] + 1
    k = 0
    for _ in 1:nblocks
        f = parse.(Int, split(lines[li])); li += 1
        nb = f[4]
        tags = [parse(Int, lines[li+j-1]) for j in 1:nb]
        li += nb
        for j in 1:nb
            k += 1
            tagmap[tags[j]] = k
            c = split(lines[li]); li += 1
            for d in 1:3
                nodes[d, k] = parse(Float64, c[d])
            end
        end
    end
    r = secs["Elements"]
    nblocks, ne = parse.(Int, split(lines[r[1]]))[1:2]
    elems = Vector{Vector{Int}}(); types = Int[]; phys = Int[]
    li = r[1] + 1
    for _ in 1:nblocks
        edim, etag, t, nb = parse.(Int, split(lines[li])); li += 1
        p = get(entphys, (edim, etag), 0)
        for _ in 1:nb
            f = parse.(Int, split(lines[li])); li += 1
            push!(elems, f[2:end]); push!(types, t); push!(phys, p)
        end
    end
    _finish(nodes, tagmap, elems, types, phys, _physnames(lines, secs), path)
end

"""
    centroid(mesh, i) -> Vector{Float64}

Mean of the corner nodes of element `i` (3 components).
"""
function centroid(m::GmshMesh, i::Integer)
    c = zeros(3)
    ns = m.elements[i]
    for n in ns, d in 1:3
        c[d] += m.nodes[d, n]
    end
    return c ./ length(ns)
end

"""
    physicalname(mesh, i)

Name of the physical group of element `i`, or `""`.
"""
physicalname(m::GmshMesh, i::Integer) = get(m.physicalnames, (m.eldim[i], m.physical[i]), "")
