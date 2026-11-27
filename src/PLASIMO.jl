"""
    PLASIMO

Edit and run PLASIMO input files, read output of the PLASIMO drift-diffusion
models (structured and unstructured grids, 1D/2D/3D) and view it with Makie.

```julia
using PLASIMO
m = readgum("plasmaneedle.gum")
m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "400*V"
run = runplasimo(m; prefix="needle")    # see also writegum, gumvalue, enable!/disable!

out = PlasimoOutput(run)                # or PlasimoOutput("run/data"; prefix="needle")
ne  = out["plasma_densities", "e"]     # FieldSeries
ne[end]                                 # last snapshot on the grid
times(ne)

using GLMakie   # or WGLMakie
plasimoview(out)
```
"""
module PLASIMO

using Mmap
using NearestNeighbors: KDTree, nn

export readgum, parsegum, gumvalue, expandvars, plasimo_dir, GumNode
export writegum, gumstring, gumleaf, gumblock, enable!, disable!, isdisabled
export readgmsh, GmshMesh, centroid, physicalname
export AbstractGrid, StructuredGrid, UnstructuredGrid, npoints, points, mask, toarray, cellvalues, nodevalues
export DataFile, FieldSeries, Variable, variables, times, nsnapshots, grid, unit, snapshot, field, timeindex, refresh!
export PlasimoOutput, HistoryTable, readhistory, readstatushistory, nrows, timecolumn, readspecies, histories, history, axisnames
export plasimoview, plasimoplot!
export savevtkhdf, VTKMesh
export runplasimo, PlasimoRun, readlog, plasimo_env, plasimo_exe

include("gum.jl")
include("gmsh.jl")
include("grids.jl")
include("datafile.jl")
include("history.jl")
include("output.jl")
include("vtk.jl")
include("run.jl")

"""
    plasimoview(out::PlasimoOutput; file, variable, history=true, size, colormap=:plasma)
    plasimoview(dir; prefix, mesh, kwargs...)
    plasimoview(run::PlasimoRun; kwargs...)

Interactive viewer. Controls: file, variable, snapshot slider, toggles for log
scale, locked colour range, smooth (node-interpolated) unstructured cells and
the mesh overlay; for 3D data the slice normal and position. Below the field,
a time-history panel (`history=false` hides it) with table, column and log-y
selection, a marker at the current snapshot, and click-to-jump to the nearest
snapshot. *reload* picks up new output of a running simulation; a slider on
the last snapshot follows the newest one. Needs a Makie backend
(`using GLMakie` or `using WGLMakie`). Returns the `Figure`.
"""
function plasimoview end

"""
    plasimoplot!(ax, fs::FieldSeries, k=lastindex(fs); log=false, smooth=false, showmesh=false,
                 slice=nothing, colorrange=automatic, colormap=:plasma, kwargs...)

Plot snapshot `k` of a field into the Makie axis `ax`: a line in 1D; in 2D a
heatmap (structured), a cell-coloured mesh (unstructured with mesh;
node-interpolated with `smooth=true`) or a scatter (unstructured without cell
rows); in 3D a slice of these. Returns the plot object. Needs a Makie backend.
"""
function plasimoplot! end

end
