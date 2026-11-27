# Grids on which PLASIMO writes field data.
#
# Both grid types keep the order of the rows in the output file: the values of
# one snapshot are read as a vector in file order, and the grid knows where each
# row lives (an index into a rectangular array, or a mesh element).

"""
    AbstractGrid{N}

Locations of the rows of an `N`-dimensional output file. Subtypes:
[`StructuredGrid`](@ref) and [`UnstructuredGrid`](@ref).
"""
abstract type AbstractGrid{N} end

Base.ndims(::AbstractGrid{N}) where {N} = N

"""
    npoints(grid)

Number of rows (data points) per snapshot.
"""
function npoints end

"""
    points(grid) -> Matrix{Float64}

`N × npoints` coordinates of the rows, in file order.
"""
function points end

"""
    StructuredGrid{N}

Rows on a tensor-product grid with axis coordinates `coords` (sorted). The rows
need not fill the box (PLASIMO skips electrodes and regions the quantity is not
defined on): row `i` sits at linear index `index[i]` of an array of size
`size(grid)`. Use [`toarray`](@ref) to scatter a value vector into such an
array, `NaN` elsewhere, and [`mask`](@ref) for the occupied entries.

`coordsys` is `"cartesian"` or `"cylindrical"`; the axes are then `(z, r)` in
2D and `(z, r, φ)` in 3D (φ in rad). PLASIMO writes 3D cylindrical output in
Cartesian coordinates `(z, r cos φ, r sin φ)`; it is converted on reading.
"""
struct StructuredGrid{N} <: AbstractGrid{N}
    coords::NTuple{N,Vector{Float64}}
    index::Vector{Int}
    coordsys::String
end

Base.size(g::StructuredGrid) = map(length, g.coords)
Base.size(g::StructuredGrid, d::Integer) = length(g.coords[d])
npoints(g::StructuredGrid) = length(g.index)

function points(g::StructuredGrid{N}) where {N}
    ci = CartesianIndices(size(g))
    p = Matrix{Float64}(undef, N, npoints(g))
    for (k, li) in enumerate(g.index), d in 1:N
        p[d, k] = g.coords[d][ci[li][d]]
    end
    return p
end

"""
    mask(grid::StructuredGrid) -> BitArray

`true` where the grid has a data point.
"""
function mask(g::StructuredGrid)
    m = falses(size(g))
    m[g.index] .= true
    return m
end

"""
    toarray(grid::StructuredGrid, v::AbstractVector; fill=NaN) -> Array

Values `v` (file order) scattered into an array of size `size(grid)`; entries
without a data point are `fill`.
"""
function toarray(g::StructuredGrid, v::AbstractVector; fill=NaN)
    length(v) == npoints(g) || throw(DimensionMismatch("expected $(npoints(g)) values, got $(length(v))"))
    A = Base.fill(convert(promote_type(eltype(v), typeof(fill)), fill), size(g))
    A[g.index] .= v
    return A
end

# Sorted cluster representatives of `v`: values closer than `tol` merge.
function _uniquetol(v::AbstractVector, tol)
    s = sort(v)
    reps = Float64[]
    i = 1
    while i <= length(s)
        j = i
        while j < length(s) && s[j+1] - s[j] <= tol
            j += 1
        end
        push!(reps, s[i] == s[j] ? s[i] : sum(view(s, i:j)) / (j - i + 1))
        i = j + 1
    end
    return reps
end

function _nearestindex(reps, x)
    i = searchsortedfirst(reps, x)
    i > length(reps) && return length(reps)
    i > 1 && x - reps[i-1] < reps[i] - x && return i - 1
    return i
end

# (z, y, x3) rows of 3D cylindrical output => (z, r, φ), φ in [0, 2π]. The φ
# planes come in ascending order, the last one being the periodic copy at 2π
# (written with sin φ ≈ -0): a φ ≈ 0 after φ > π is 2π. Rows on the axis have
# no φ; they precede the rows of their φ plane, so take φ from the next row off
# the axis.
function _cyl3d(p::AbstractMatrix)
    n = size(p, 2)
    q = similar(p, Float64)
    rmax = maximum(k -> hypot(p[2, k], p[3, k]), 1:n; init=0.0)
    onaxis = falses(n)
    last = 0.0
    for k in 1:n
        r = hypot(p[2, k], p[3, k])
        q[1, k] = p[1, k]; q[2, k] = r
        if r <= 1e-9 * rmax
            onaxis[k] = true; q[2, k] = 0.0
        else
            φ = atan(p[3, k], p[2, k])
            φ = φ < -1e-5 ? φ + 2π : abs(φ) <= 1e-5 ? (last > π ? 2π : 0.0) : φ
            q[3, k] = last = φ
        end
    end
    next = 0.0
    for k in n:-1:1
        onaxis[k] ? (q[3, k] = next) : (next = q[3, k])
    end
    return q
end

"""
    StructuredGrid(p::AbstractMatrix; coordsys="cartesian")

Detect the tensor grid of the `N × n` row coordinates `p`. Coordinates closer
than `1e-5` times the axis extent are taken as equal (PLASIMO prints 6
significant digits).
"""
function StructuredGrid(p::AbstractMatrix{<:Real}; coordsys::AbstractString="cartesian")
    N = size(p, 1)
    if coordsys == "cylindrical" && N == 3
        p = _cyl3d(p)
    end
    coords = ntuple(N) do d
        v = view(p, d, :)
        ext = isempty(v) ? 0.0 : maximum(abs, v)
        _uniquetol(v, 1e-5 * ext)
    end
    lin = LinearIndices(map(length, coords))
    idx = Vector{Int}(undef, size(p, 2))
    for k in axes(p, 2)
        ijk = ntuple(d -> _nearestindex(coords[d], p[d, k]), N)
        idx[k] = lin[ijk...]
    end
    allunique(idx) || error("several rows fall on one point of the tensor grid: not structured output, or a grid " *
                            "with cells below 1e-5 of the axis extent, which the 6 printed digits do not resolve " *
                            "(read it with `structured=false`)")
    return StructuredGrid{N}(coords, idx, String(coordsys))
end

function Base.show(io::IO, g::StructuredGrid{N}) where {N}
    print(io, "StructuredGrid{$N}(", join(size(g), "×"), ", ", npoints(g), " points)")
end

"""
    UnstructuredGrid{N}

Rows at arbitrary points `points` (`N × n`, file order). When the gmsh `mesh`
is known, each row is matched to a mesh entity by its coordinates:
`location[i]` is `:cell` (centroid of an `N`-dimensional element),
`:boundary` (centroid of a lower-dimensional element of the mesh file, i.e. a
boundary face), `:face` (centroid of another cell face), `:node`, or `:none`;
`entity[i]` is the element or node index (0 for `:face` and `:none`).
"""
struct UnstructuredGrid{N} <: AbstractGrid{N}
    points::Matrix{Float64}
    mesh::Union{Nothing,GmshMesh}
    location::Vector{Symbol}
    entity::Vector{Int}
end

npoints(g::UnstructuredGrid) = size(g.points, 2)
points(g::UnstructuredGrid) = g.points

"""
    UnstructuredGrid(p, mesh=nothing; rtol=1e-5)

Grid for row coordinates `p` (`N × n`), matched to `mesh` within a distance of
`rtol` times the coordinate magnitude (PLASIMO prints 6 significant digits).
"""
function UnstructuredGrid(p::AbstractMatrix{<:Real}, mesh::Union{Nothing,GmshMesh}=nothing; rtol=1e-5)
    N = size(p, 1)
    n = size(p, 2)
    loc = fill(:none, n)
    ent = zeros(Int, n)
    if mesh !== nothing
        cand = Vector{NTuple{3,Float64}}()
        kind = Symbol[]
        id = Int[]
        for i in eachindex(mesh.eldim)
            d = mesh.eldim[i]
            d == 0 && continue
            c = centroid(mesh, i)
            push!(cand, (c[1], c[2], c[3])); push!(id, i)
            push!(kind, d == N ? :cell : :boundary)
        end
        for k in axes(mesh.nodes, 2)
            push!(cand, (mesh.nodes[1, k], mesh.nodes[2, k], mesh.nodes[3, k])); push!(id, k); push!(kind, :node)
        end
        # interior faces (boundary faces are elements of the mesh file already)
        known = Set(sort(mesh.elements[i]) for i in eachindex(mesh.eldim) if mesh.eldim[i] == N - 1)
        for f in _faces(mesh, N)
            f in known && continue
            push!(known, f)
            c = ntuple(d -> sum(mesh.nodes[d, n] for n in f) / length(f), 3)
            push!(cand, c); push!(id, 0); push!(kind, :face)
        end
        C = Matrix{Float64}(undef, N, length(cand))
        for (j, c) in enumerate(cand), d in 1:N
            C[d, j] = c[d]
        end
        tree = KDTree(C)
        scale = maximum(abs, C; init=0.0)
        idxs, dists = nn(tree, Matrix{Float64}(p))
        for k in 1:n
            mag = sqrt(sum(abs2, view(p, :, k)))
            if dists[k] <= rtol * mag + 1e-9 * scale
                loc[k] = kind[idxs[k]]
                ent[k] = id[idxs[k]]
            end
        end
    end
    return UnstructuredGrid{N}(Matrix{Float64}(p), mesh, loc, ent)
end

# Local corner indices of the faces of linear gmsh cells.
const GMSH_FACES = Dict{Int,Vector{Vector{Int}}}(
    2 => [[1, 2], [2, 3], [3, 1]],
    3 => [[1, 2], [2, 3], [3, 4], [4, 1]],
    4 => [[1, 2, 3], [1, 2, 4], [1, 3, 4], [2, 3, 4]],
    5 => [[1, 2, 3, 4], [5, 6, 7, 8], [1, 2, 6, 5], [2, 3, 7, 6], [3, 4, 8, 7], [4, 1, 5, 8]],
    6 => [[1, 2, 3], [4, 5, 6], [1, 2, 5, 4], [2, 3, 6, 5], [3, 1, 4, 6]],
    7 => [[1, 2, 3, 4], [1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]],
)
const GMSH_LINEAR = Dict(9 => 2, 20 => 2, 21 => 2, 22 => 2, 23 => 2, 24 => 2, 25 => 2, 10 => 3, 16 => 3,
                         11 => 4, 29 => 4, 30 => 4, 31 => 4, 12 => 5, 17 => 5, 92 => 5, 93 => 5,
                         13 => 6, 18 => 6, 90 => 6, 91 => 6, 14 => 7, 19 => 7)

# Unique faces (sorted node vectors) of the N-dimensional cells.
function _faces(m::GmshMesh, N)
    fs = Set{Vector{Int}}()
    for i in eachindex(m.eldim)
        m.eldim[i] == N || continue
        t = get(GMSH_LINEAR, m.eltype[i], m.eltype[i])
        for lf in get(GMSH_FACES, t, Vector{Int}[])
            push!(fs, sort(m.elements[i][lf]))
        end
    end
    return fs
end

function Base.show(io::IO, g::UnstructuredGrid{N}) where {N}
    print(io, "UnstructuredGrid{$N}(", npoints(g), " points")
    if g.mesh !== nothing
        cnt = Dict{Symbol,Int}()
        for l in g.location
            cnt[l] = get(cnt, l, 0) + 1
        end
        print(io, "; ", join(("$(v) $(k)" for (k, v) in sort!(collect(cnt); by=first)), ", "))
    end
    print(io, ")")
end

"""
    cellvalues(grid::UnstructuredGrid, v) -> (elements, values)

The mesh elements that rows are cell centres of, with their values.
"""
function cellvalues(g::UnstructuredGrid, v::AbstractVector)
    sel = findall(==(:cell), g.location)
    return g.entity[sel], v[sel]
end

"""
    nodevalues(grid::UnstructuredGrid, v) -> Vector

Cell-centre values `v` interpolated to the mesh nodes, as the average over the
cells sharing a node, weighted by inverse distance to the cell centroid. Nodes
not touched by a cell get `NaN`.
"""
function nodevalues(g::UnstructuredGrid{N}, v::AbstractVector) where {N}
    m = g.mesh
    m === nothing && error("grid has no mesh")
    nn = size(m.nodes, 2)
    num = zeros(nn); den = zeros(nn)
    for k in eachindex(g.location)
        g.location[k] == :cell || continue
        isfinite(v[k]) || continue
        e = g.entity[k]
        for n in m.elements[e]
            w = 1 / (sqrt(sum(d -> abs2(m.nodes[d, n] - g.points[d, k]), 1:N)) + eps())
            num[n] += w * v[k]; den[n] += w
        end
    end
    return [den[i] > 0 ? num[i] / den[i] : NaN for i in 1:nn]
end
