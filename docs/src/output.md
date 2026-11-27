# Reading output

A drift-diffusion run writes its fields to files
`<prefix>_<region>_<quantity>.dat` in its output directory, one snapshot per
output time. [`PlasimoOutput`](@ref) collects the files of one run. The
examples use the trimmed outputs in the package's test data: `struct2d` (2D,
structured, cylindrical) and `ucc2d` (2D, unstructured).

```@example out
using PLASIMO
data = joinpath(pkgdir(PLASIMO), "test", "data")
out = PlasimoOutput(data; prefix="struct2d")
```

`prefix` may be left out when the directory holds a single run. The keys of
`out` are the file names without the prefix and the extension:

```@example out
keys(out)
```

## Fields

Indexing with a key gives a [`DataFile`](@ref). Snapshots are indexed lazily
and parsed only when they are needed:

```@example out
df = out["plasma_densities"]
```

```@example out
variables(df), times(df), unit(df, "e")
```

Indexing with a variable name gives a [`FieldSeries`](@ref). Indexing that
with a snapshot number gives the values on the grid: an array for structured
grids, with `NaN` where the variable is not defined (electrodes, other
regions), and a vector for unstructured grids. `fs(t)` picks the snapshot
closest to time `t`.

```@example out
ne = df["e"]          # same as out["plasma_densities", "e"]
size(ne[end])
```

[`snapshot`](@ref) returns the raw values in file order, and [`grid`](@ref)
returns where they are.

## Grids

A [`StructuredGrid`](@ref) holds the axis coordinates and, for each row of the
file, its position in the box. [`toarray`](@ref) and [`mask`](@ref) place
values on the grid. The axes are `(x, y, z)`, or `(z, r)` and `(z, r, φ)` for
cylindrical runs ([`axisnames`](@ref)).

```@example out
g = grid(df, "e")
```

```@example out
axisnames(out), length.(g.coords)
```

An [`UnstructuredGrid`](@ref) keeps the row coordinates. If the gmsh mesh is
found, each row is also matched to a mesh entity. `location[i]` is one of:

* `:cell`: an element centroid;
* `:boundary`: a boundary element of the mesh file;
* `:face`: an interior cell face;
* `:node` or `:none`.

[`cellvalues`](@ref) and [`nodevalues`](@ref) build on this matching. The mesh
is looked up from the `Grid/File` entry of the input. Pass `mesh="path.msh"`
to [`PlasimoOutput`](@ref) to use a different one.

```@example out
outu = PlasimoOutput(data; prefix="ucc2d")
grid(outu["plasma_densities"], "e")
```

Staggered flux components, such as `plasma_electric_field` or the
`*_flux_density` and `*_vector` files, become one variable per axis, e.g.
`E_z` and `E_r`. Each lives on its own grid:

```@example out
variables(out["plasma_electric_field"])
```

## Time histories

[`histories`](@ref) lists the history tables of a run, and [`history`](@ref)
reads one into a [`HistoryTable`](@ref):

```@example out
histories(outu)
```

```@example out
I = history(outu, "plasma_history_Current")
```

```@example out
I["t"][1:3], unit(I, timecolumn(I))
```

* Electrode histories (`Current`, `ElectrodePotential`, `ConductionCurrent`,
  `DisplacementCurrent`) are written only when the `HistoryData` block in the
  input has an `OutputFile` leaf. They have one row per time step.
* `status_history` is read from the `name = value unit` lines that PLASIMO
  writes at every output time. It therefore always has the electrode voltages,
  currents and the power:

```@example out
st = history(outu, "status_history")
keys(st)
```

## Simulations still running

Files are indexed with `mmap`, which takes about 0.1 s for 1.2 GB. Snapshots
are parsed on demand and cached; a 5000-cell, 8-species snapshot takes about
5 ms. [`refresh!`](@ref) picks up snapshots, history rows and files that were
written since the last read. A last snapshot that is still being written
counts only once all its blocks and rows are there.

```julia
out = PlasimoOutput("running/data")
refresh!(out)                 # later: new snapshots, rows and files
```

The copy of the input that PLASIMO writes next to its output is available as
`out.input`, a [`GumNode`](@ref) tree.
