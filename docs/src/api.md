# API reference

```@meta
CurrentModule = PLASIMO
```

```@docs
PLASIMO
```

## Input files

```@docs
GumNode
readgum
parsegum
writegum
gumstring
gumvalue
gumleaf
gumblock
disable!
enable!
isdisabled
Base.setindex!(::GumNode, ::Any, ::AbstractString)
Base.push!(::GumNode, ::GumNode...)
Base.delete!(::GumNode, ::AbstractString)
Base.keys(::GumNode)
Base.findall(::GumNode, ::AbstractString)
expandvars
plasimo_dir
```

## Running

```@docs
runplasimo
PlasimoRun
readlog
plasimo_env
plasimo_exe
```

## Output

```@docs
PlasimoOutput
refresh!
axisnames
readspecies
DataFile
Variable
variables
times
nsnapshots
unit
snapshot
field
timeindex
FieldSeries
```

## Grids and meshes

```@docs
AbstractGrid
StructuredGrid
UnstructuredGrid
grid
npoints
points
mask
toarray
cellvalues
nodevalues
readgmsh
GmshMesh
centroid
physicalname
```

## Histories

```@docs
HistoryTable
histories
history
readhistory
readstatushistory
nrows
timecolumn
```

## Viewer

These need a Makie backend (`using GLMakie`, `WGLMakie` or `CairoMakie`).

```@docs
plasimoview
plasimoplot!
```

## VTKHDF export

`savevtkhdf` needs `using HDF5`.

```@docs
savevtkhdf
VTKMesh
```
