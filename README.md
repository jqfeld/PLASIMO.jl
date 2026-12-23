# PLASIMO.jl

Read, edit and run PLASIMO input files from Julia, read the output of
PLASIMO's drift-diffusion models, browse it with an interactive Makie viewer
(GLMakie or WGLMakie), and export it to ParaView (VTKHDF).

Supported: structured 1D/2D/3D grids (Cartesian and cylindrical) and
unstructured (UCC, gmsh) 2D grids. Unstructured 3D output goes through the same
reader but has no test fixture.

Full documentation (with an API reference) is built with Documenter:

```
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl      # then open docs/build/index.html
```

## Reading output

```julia
using PLASIMO

out = PlasimoOutput("run/data"; prefix="needle")   # prefix optional if the dir holds one run
keys(out)          # "plasma_densities", "em-region_potential", "plasma_electric_field", ...

df = out["plasma_densities"]                        # DataFile: lazily indexed
variables(df)      # ["e", "He*", "He+", ...]
times(df)          # snapshot times [s]

ne = df["e"]                                        # FieldSeries
ne[end]            # last snapshot on the grid: N-d array (NaN outside) or vector (unstructured)
ne(1e-9)           # snapshot nearest to t = 1 ns
snapshot(df, "e", 3)                                # raw values in file order
unit(df, "e")      # "m^-3"

g = grid(df, "e")  # StructuredGrid or UnstructuredGrid
```

Structured grids (`StructuredGrid{N}`) hold axis coordinates `g.coords`
plus each row's position in the box; `toarray(g, v)` and `mask(g)` place
values on the grid. Axes are `(x, y, z)`, or `(z, r)`/`(z, r, φ)` for
cylindrical runs (`axisnames(out)`).

Unstructured grids (`UnstructuredGrid{N}`) keep the row coordinates and,
when the gmsh mesh is found, match each row to a mesh entity:
`g.location[i]` is `:cell`, `:boundary` (a boundary element in the mesh file),
`:face` (an interior cell face), `:node` or `:none`. `cellvalues(g, v)` and
`nodevalues(g, v)` (cell values interpolated to nodes) build on that. The mesh
is located from the `Grid/File` entry of `<prefix>_inputfile.gum`, otherwise by
file name in the data directory or its parent. Pass `mesh="path.msh"` to
override.

Staggered flux components (`plasma_electric_field`, `*_flux_density`, and
`*_vector` files) become one variable per axis, e.g. `E_z` and `E_r`, each on
its own grid.

### Time histories

```julia
histories(out)     # "plasma_history_Current", "plasma_history_volume_averaged_Density", "status_history", "times", ...
I = history(out, "plasma_history_Current")
I["t"], I["Powered"], unit(I, "Powered")        # one row per time step

st = history(out, "status_history")             # one row per output time (dt_log)
st["V(Powered)"], st["I(Powered)"], st["P"], st["n e"]
```

Electrode histories (`Current`, `ElectrodePotential`, `ConductionCurrent`,
`DisplacementCurrent`) are only written when the `HistoryData` block has an
`OutputFile` leaf. `status_history` is parsed from the `name = value unit`
lines PLASIMO writes at every output time, so it always has electrode
voltages, currents and the power. `refresh!` appends only rows written since
the last read.

The copied input file is available as a parsed tree: `out.input["Grid"]`,
`gumvalue(out.input["MainIterConfig"], "Prefix")`. `readgum` and `readgmsh`
can also be used on their own.

### Simulations still running

Files are indexed via `mmap` (about 0.1 s for 1.2 GB), and snapshots are parsed
on demand and cached (about 5 ms for a 5000-cell, 8-species snapshot).
`refresh!(out)` (or the viewer's *reload* button) picks up new snapshots and
new files. A last snapshot that is still being written is not counted until
all its blocks and rows are there. The viewer does not poll: click *reload*,
and if the time slider is on the last snapshot it jumps to the newest one.

## Input files and running PLASIMO

```julia
using PLASIMO
m = readgum("plasmaneedle.gum")                 # GumNode tree
gumvalue(m, "MainIterConfig/Prefix")            # "needle"
m["MainIterConfig/TimeSchedule/ScheduleBlock/BlockDuration"] = "1e-6*s"
m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "400*V"
m["Grid/Geometry/Stretch[2]/Point"] = (0.02, 5)  # several values
a, b = m["MatrixSolver"], m["_MatrixSolver"]    # switch to the disabled alternative
disable!(a); enable!(b)
delete!(m, "InitViews")
writegum("needle_400V.gum", m)

run = runplasimo(m; prefix="needle_400V")      # waits, prints PLASIMO's output
out = PlasimoOutput(run)
```

A path is made of `/`-separated keys. A segment selects an entry in one of
three ways:
* `Key`: the first entry with that key;
* `Key[k]`: the k-th entry with that key;
* `Key[Child=value]`: the first block whose leaf `Child` has that value.

Editing:
* Assigning a string or number sets a leaf; a tuple or vector sets several
  values. A leaf that doesn't exist yet is appended to its block.
* Assigning a `GumNode` (`gumleaf`, `gumblock`, or a part of another tree)
  replaces or adds an entry. `push!(block, entries...)` appends.
* `disable!` and `enable!` add or remove the leading `_` that PLASIMO uses for
  disabled entries. Lookups match keys exactly, so `"MatrixSolver"` never finds
  `_MatrixSolver`.

`#` comments are kept. `writegum` and `gumstring` write the same layout as
PLASIMO's own `<prefix>_inputfile.gum`: tab-separated, with quotes only where
needed (so `"Density"` becomes `Density`, as in PLASIMO's echo). Reading the
written file gives the same tree again.

`readgum(path; includes=true)` inlines the `Include` entries like PLASIMO
does. The result is the model as PLASIMO echoes it.

`runplasimo(model_or_path; kwargs...)` starts the `plasimo` executable
directly. It uses the `PLASIMO_*` variables of the Julia process; only unset
ones get the defaults that `run_plasimo_app.sh` would set. The model is written
to `<datadir>/<prefix>.gum`, and the console output goes to
`<datadir>/<prefix>_plasimo.log`.

* `prefix`: output prefix (sets the model's `Prefix`).
* `outputdir`: `PLASIMO_OUTPUT_DIR` for this run; it is created if missing.
  This is useful for parameter scans.
* `env`: extra environment variables, e.g. values for `$(NAME)` in the model.
* `cwd = pwd()`: working directory. PLASIMO resolves:
  * other relative file paths (e.g. a mesh `File`) against `cwd`;
  * a relative `Directory` against `PLASIMO_OUTPUT_DIR`;
  * a relative `Include` against the file that contains it. `runplasimo`
    makes these paths absolute, so they keep working from the new location.
* `wait = true`: block until PLASIMO finishes. If the run fails, this throws an
  error that contains the end of the log (e.g. PLASIMO's input-checking
  messages).
* `echo = wait`: also print the output.
* `loglevel`: console log level, from 0 (noisy) to 3 (quiet); 2 is the
  shipped default. PLASIMO 11 has no command-line option for this; it reads
  `LogLevel` from the runtime config. `runplasimo` therefore writes a copy of
  `PLASIMO_CONFIG` with the new level to `<datadir>/<prefix>_runtimecnf` and
  uses it for this run.
* `flags`, e.g. `["--ignore"]` (run despite input-specification errors).

With `wait=false` the call returns a `PlasimoRun` at once. You can then use
`process_running`, `wait`, `success`, `kill` and `readlog` on it.
`plasimoview(run)` watches the run while it is going; use *reload* to pick up
new snapshots once the first output file exists.

A parameter scan:

```julia
base = readgum("model.gum")
runs = map([200, 300, 400]) do V
    m = deepcopy(base)
    m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "$(V)*V"
    runplasimo(m; prefix="V$V", wait=false)
end
foreach(wait, runs)
```

## Viewer

```julia
using PLASIMO, GLMakie        # or WGLMakie
plasimoview("run/data"; prefix="needle")
```

The viewer has menus for the file and the variable, a time slider, and
toggles for log scale, locking the colour range, smooth display
(unstructured only: cell values interpolated to nodes) and the mesh. It draws:

* 1D: a line,
* 2D structured: a heatmap,
* 2D unstructured: the mesh cells coloured by cell value; face data as points,
* 3D: a slice normal to a chosen axis, positioned with a slider.

The *mesh* toggle draws the grid over the field: the occupied cell edges of a
structured grid (also on 3D slices), the cell edges of an unstructured mesh,
the grid points in 1D (no overlay for 3D unstructured). 2D plots keep equal
scaling in r and z but extend the axis limits to fill the panel instead of
leaving white bands; φ slices use free scaling.

Below the field plot is a history panel. Menus choose the table and the column
("all" draws every column with a legend), and there is a log-y toggle. A
dashed line marks the time of the current snapshot, and clicking in the panel
jumps to the nearest snapshot. Long histories are drawn min/max-decimated
(at most 8000 points per line), so short spikes stay visible. Pass
`history=false` to hide the panel.

Remote viewing with WGLMakie (e.g. on a cluster node, then forward the port):

```julia
using PLASIMO, WGLMakie, Bonito
out = PlasimoOutput("run/data")
server = Bonito.Server(App(() -> plasimoview(out)), "0.0.0.0", 8080)
```

Call `WGLMakie.activate!(resize_to=:body)` before `plasimoview` so the figure
follows the size of the browser window (otherwise it keeps its fixed `size`).

To use the plot inside your own figures:

```julia
fig = Figure(); ax = Axis(fig[1, 1]; aspect=DataAspect())
p = plasimoplot!(ax, out["plasma_densities", "e"], 5; log=true)
Colorbar(fig[1, 2], p)
```

`k` (snapshot), `log`, `smooth` and `showmesh` (mesh overlay, default `false`)
also accept `Observable`s.

## Export to ParaView (VTKHDF)

```julia
using PLASIMO, HDF5
out = PlasimoOutput("run/data"; prefix="needle")
savevtkhdf("vtk", out)                              # all files, all snapshots
savevtkhdf("vtk", out; files=["plasma_densities"], steps=1:10:nsnapshots(out["plasma_densities"]))
savevtkhdf("ne.vtkhdf", out["plasma_densities"])   # one file
```

This writes VTKHDF UnstructuredGrid files with time steps (format 2.0; needs
ParaView ≥ 5.12). ParaView opens them directly and shows the snapshots as
time steps. All variables on the same grid with the same output times share
one file: `<prefix>_<region>.vtkhdf` for the main grid of a region, and
`<prefix>_<region>_<first variable>.vtkhdf` for other grids, e.g.
`needle_plasma_J_z.vtkhdf` holds the z flux components (E_z, J_z, ...), which
live on the z faces. If a variable name already exists in a file, the
quantity is added in front: `<quantity>_<name>`. Units are not stored.

* Structured grids: point data on the data points. Neighbouring points are
  joined into lines, quads or hexahedra. Boundary-face lines (e.g. the pin
  surface) become lines in 2D and quads in 3D, and points in no cell become
  vertices. 3D cylindrical output is written in Cartesian coordinates. 2D
  (z, r) becomes (x, y).
* Unstructured grids: cell data on the gmsh elements. Boundary-face values are
  line cells (2D), so *Extract Cells By Type* separates them. Face data
  (`*_vector` files) are written as vertices with point data.

The geometry is shared between steps, so a file is about
`8 bytes × points × variables × steps`. Exporting all 120 snapshots of a
500 MB 2D run takes about 8 s.

## PLASIMO output formats (as found in PLASIMO 11.1)

| | header | coordinates | blocks |
|---|---|---|---|
| structured 2D/3D | `# - column 3: densities e` | `x y [z]` | blank line between grid lines; `# point location: k` per staggered component |
| 1D | `#   - column 2: 'densities' [m^-3] [field name n_e]` | `position` | |
| unstructured (UCC) | none | `x y` | one block |

Every snapshot starts with `# time = t` and ends with two blank lines; all
snapshots are appended to one file. Some details the reader handles:

* Structured output includes boundary-face values (e.g. on the electrode
  surface). These form sparse grid lines in the tensor grid. The viewer fills
  them from their neighbours for display only; the data are unchanged.
* 3D cylindrical output is written in Cartesian coordinates `(z, r cos φ, r sin φ)`,
  axis rows once per φ plane, and the periodic φ = 2π plane included. The
  reader converts it back to `(z, r, φ)`.
* Header-less unstructured columns are named like the structured writers name
  them (`V`, `Te`, `E_N`, species names from `<prefix>_specieslist_latex.tex`).
  Units come from a table of the SI units the 1D headers state.
* The 1D writer names densities `n_e`, `nHe`. They are renamed to the species
  names, so `out["plasma_densities", "e"]` works in every dimension.

## Tests

`julia --project -e 'using Pkg; Pkg.test()'`. The fixtures in `test/data` are
trimmed outputs of the shipped examples, built by `test/data/make_fixtures.jl`.
The tests that run PLASIMO itself are skipped (one `Broken` entry in the
summary, with the reason logged) unless an installation is found; set
`PLASIMO_DIR` to point to it.
