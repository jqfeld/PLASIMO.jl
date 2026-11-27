# Export to VTKHDF (UnstructuredGrid with time steps), e.g. for ParaView.
#
# The geometry (`VTKMesh`) is built here; writing the HDF5 file is done by the
# HDF5 package extension (`using HDF5`).
#
#  * Structured grids: the rows become the points (point data). Neighbouring
#    points of the tensor grid are joined into lines/quads/hexahedra. Boundary
#    face values form sparse lines of the tensor grid ("face lines"); these are
#    skipped when joining the volume cells, and joined among themselves into
#    cells of one dimension less (e.g. lines along an electrode surface).
#    Points in no cell get a vertex cell.
#  * Unstructured grids with a mesh: the mesh nodes are the points, the rows
#    on cell centroids and boundary faces are cells (cell data). Without cell
#    rows (data on faces) or a mesh, the rows are written as vertices with
#    point data.
#
# 2D (z, r) maps to (x, y); 3D cylindrical is written in Cartesian coordinates
# (z, r cos φ, r sin φ).

const VTK_VERTEX, VTK_LINE, VTK_TRIANGLE, VTK_QUAD = 0x01, 0x03, 0x05, 0x09
const VTK_TETRA, VTK_HEXAHEDRON, VTK_WEDGE, VTK_PYRAMID = 0x0a, 0x0c, 0x0d, 0x0e

# linear gmsh element type => VTK type (same corner order for these)
const GMSH_VTK = Dict(15 => VTK_VERTEX, 1 => VTK_LINE, 2 => VTK_TRIANGLE, 3 => VTK_QUAD,
                      4 => VTK_TETRA, 5 => VTK_HEXAHEDRON, 6 => VTK_WEDGE, 7 => VTK_PYRAMID)
const GMSH_NCORNERS = Dict(15 => 1, 1 => 2, 2 => 3, 3 => 4, 4 => 4, 5 => 8, 6 => 6, 7 => 5)

"""
    VTKMesh

VTK unstructured-grid geometry for a PLASIMO grid: `points` (3 × np),
0-based `connectivity`, `offsets` (ncells + 1), VTK cell `types`, and where
the rows go: `association` is `:point` or `:cell`, `rows[i]` the row whose
value point/cell `i` gets (0: none, `NaN` is written).
"""
struct VTKMesh
    points::Matrix{Float64}
    connectivity::Vector{Int64}
    offsets::Vector{Int64}
    types::Vector{UInt8}
    association::Symbol
    rows::Vector{Int}
end

ncells(m::VTKMesh) = length(m.types)

# Cartesian coordinates of the rows
function _xyz(p::AbstractMatrix, coordsys)
    N, n = size(p)
    q = zeros(3, n)
    for k in 1:n
        if N == 3 && coordsys == "cylindrical"
            q[1, k] = p[1, k]; q[2, k] = p[2, k] * cos(p[3, k]); q[3, k] = p[2, k] * sin(p[3, k])
        else
            for d in 1:N
                q[d, k] = p[d, k]
            end
        end
    end
    return q
end

# Grid lines (per axis) occupied much more sparsely than both neighbours:
# boundary-face values between two lines of cell centres.
function _sparselines(m::AbstractArray{Bool}, d)
    n = size(m, d)
    occ = [count(selectdim(m, d, i)) for i in 1:n]
    return [1 < i < n && occ[i] < 0.5 * min(occ[i-1], occ[i+1]) for i in 1:n]
end

"""
    VTKMesh(grid)

Build the VTK geometry for a [`StructuredGrid`](@ref) or
[`UnstructuredGrid`](@ref) (see the notes at the top of `src/vtk.jl`).
"""
function VTKMesh(g::StructuredGrid{N}) where {N}
    sz = size(g)
    M = mask(g)
    row = zeros(Int, sz)
    row[g.index] .= 1:npoints(g)
    sparse = ntuple(d -> _sparselines(M, d), N)
    # next non-sparse index along each axis (0: none)
    nxt = ntuple(N) do d
        s = sparse[d]; v = zeros(Int, sz[d]); j = 0
        for i in sz[d]:-1:1
            v[i] = j
            s[i] || (j = i)
        end
        v
    end
    conn = Int64[]; offs = Int64[0]; types = UInt8[]
    covered = falses(npoints(g))
    corners = Int[]
    for I in CartesianIndices(sz)
        row[I] == 0 && continue
        free = [d for d in 1:N if !sparse[d][I[d]]]
        k = length(free)
        k == 0 && continue
        any(d -> nxt[d][I[d]] == 0, free) && continue
        empty!(corners)
        ok = true
        for bits in _cornerbits(k)
            J = ntuple(d -> (j = findfirst(==(d), free); j !== nothing && bits[j] ? nxt[d][I[d]] : I[d]), N)
            r = row[J...]
            r == 0 && (ok = false; break)
            push!(corners, r)
        end
        ok || continue
        append!(conn, corners .- 1); push!(offs, length(conn))
        push!(types, (VTK_LINE, VTK_QUAD, VTK_HEXAHEDRON)[k])
        covered[corners] .= true
    end
    for r in findall(!, covered)
        push!(conn, r - 1); push!(offs, length(conn)); push!(types, VTK_VERTEX)
    end
    return VTKMesh(_xyz(points(g), g.coordsys), conn, offs, types, :point, collect(1:npoints(g)))
end

# corner order of VTK lines, quads and hexahedra in terms of (axis 1, 2, 3) steps
_cornerbits(k) = k == 1 ? ((false,), (true,)) :
                 k == 2 ? ((false, false), (true, false), (true, true), (false, true)) :
                 ((false, false, false), (true, false, false), (true, true, false), (false, true, false),
                  (false, false, true), (true, false, true), (true, true, true), (false, true, true))

function VTKMesh(g::UnstructuredGrid{N}) where {N}
    m = g.mesh
    if m === nothing || !any(==(:cell), g.location)
        n = npoints(g)
        return VTKMesh(_xyz(g.points, "cartesian"), collect(Int64, 0:n-1), collect(Int64, 0:n),
                       fill(VTK_VERTEX, n), :point, collect(1:n))
    end
    conn = Int64[]; offs = Int64[0]; types = UInt8[]; rows = Int[]
    used = falses(size(m.nodes, 2))
    for k in eachindex(g.location)
        g.location[k] in (:cell, :boundary) || continue
        e = g.entity[k]
        t = get(GMSH_LINEAR, m.eltype[e], m.eltype[e])
        vt = get(GMSH_VTK, t, nothing)
        vt === nothing && continue
        ns = m.elements[e][1:GMSH_NCORNERS[t]]
        append!(conn, ns .- 1); push!(offs, length(conn)); push!(types, vt); push!(rows, k)
        used[ns] .= true
    end
    # keep only the nodes of written cells
    newid = cumsum(used)
    conn .= newid[conn .+ 1] .- 1
    return VTKMesh(m.nodes[:, used], conn, offs, types, :cell, rows)
end

# Pull the values `v` (file order) onto the mesh points/cells.
function _onmesh(m::VTKMesh, v::AbstractVector)
    return [r == 0 ? NaN : Float64(v[r]) for r in m.rows]
end

_samegrid(a::StructuredGrid, b::StructuredGrid) = a.coords == b.coords && a.index == b.index
_samegrid(a::UnstructuredGrid, b::UnstructuredGrid) = a.points == b.points && a.location == b.location
_samegrid(a, b) = false

_sametimes(a, b) = length(a) == length(b) && all(isapprox(x, y; rtol=1e-9, atol=0) for (x, y) in zip(a, b))

_arrayname(s) = replace(s, '/' => '_')

"""
    savevtkhdf(dir, out::PlasimoOutput; files=keys(out), steps=:, region=nothing) -> Vector{String}
    savevtkhdf(path, df::DataFile; steps=:)

Write the field output as VTKHDF files (UnstructuredGrid with time steps, for
ParaView ≥ 5.12 / VTK ≥ 9.3). Needs `using HDF5`.

All variables of `files` that live on the same grid with the same output
times go into one file, named `<prefix>_<region>.vtkhdf` for the grid with
the most variables of a region and `<prefix>_<region>_<first variable>.vtkhdf`
for others (staggered flux components, face data). `steps` selects snapshots
(indices, e.g. `1:10:100` or `[nsnapshots(out[f])]`; `:` for all). Returns
the paths written.

Structured data is written as point data on the grid points (joined into
cells, boundary-face lines as lower-dimensional cells), unstructured data as
cell data on the gmsh elements. A variable whose name is already taken in a
file gets the quantity as prefix (`<quantity>_<name>`).
"""
function savevtkhdf(dir::AbstractString, out::PlasimoOutput; files=keys(out), steps=Colon(),
                    region::Union{Nothing,AbstractString}=nothing)
    groups = NamedTuple[]
    for key in sort!(collect(files))
        df = out[key]
        region === nothing || df.region == region || continue
        ts = times(df)
        isempty(ts) && continue
        for (b, blk) in enumerate(df.blocks)
            vars = [v for v in df.vars if v.block == b]
            isempty(vars) && continue
            i = findfirst(gr -> gr.region == df.region && _samegrid(gr.grid, blk.grid) && _sametimes(gr.times, ts), groups)
            if i === nothing
                push!(groups, (; region=df.region, grid=blk.grid, times=ts, vars=Tuple{DataFile,Variable}[]))
                i = length(groups)
            end
            append!(groups[i].vars, ((df, v) for v in vars))
        end
    end
    isempty(groups) && error("no field data to write")
    mkpath(dir)
    paths = String[]
    for r in unique(gr.region for gr in groups)
        rg = filter(gr -> gr.region == r, groups)
        main = argmax(gr -> length(gr.vars), rg)
        for gr in rg
            base = isempty(r) ? out.prefix : "$(out.prefix)_$r"
            name = gr === main ? base : "$(base)_$(_arrayname(gr.vars[1][2].name))"
            while joinpath(dir, name * ".vtkhdf") in paths
                name *= "_"
            end
            path = joinpath(dir, name * ".vtkhdf")
            _savegroup(path, gr.grid, gr.times, gr.vars, steps)
            push!(paths, path)
        end
    end
    return paths
end

function savevtkhdf(path::AbstractString, df::DataFile; steps=Colon())
    blocks = unique(v.block for v in df.vars)
    length(blocks) == 1 ||
        error("$(df.key) has $(length(blocks)) grids (staggered components); use savevtkhdf(dir, out; files=[\"$(df.key)\"])")
    _savegroup(path, df.blocks[blocks[1]].grid, times(df), [(df, v) for v in df.vars], steps)
    return path
end

function _savegroup(path, grid, ts, vars, steps)
    ks = collect(eachindex(ts)[steps])
    isempty(ks) && error("no snapshots selected")
    mesh = VTKMesh(grid)
    names = String[]
    for (df, v) in vars
        n = _arrayname(v.name)
        n in names && (n = _arrayname("$(df.quantity)_$(v.name)"))
        while n in names
            n *= "_"
        end
        push!(names, n)
    end
    getvalues(j, k) = _onmesh(mesh, snapshot(vars[j][1], vars[j][2].name, k))
    _writevtkhdf(path, mesh, names, ts[ks], ks, getvalues)
    return path
end

# Implemented by the HDF5 extension:
# _writevtkhdf(path, mesh, names, times, ks, getvalues), getvalues(j, k) = values of array j at snapshot k
function _writevtkhdf(args...)
    error("savevtkhdf needs the HDF5 package: `using HDF5`")
end
