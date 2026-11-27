# PLASIMO.jl

PLASIMO.jl connects Julia to [PLASIMO](https://plasimo.phys.tue.nl). It can:

* read, edit and write input files (`.gum`/`.gin`) and run PLASIMO on them,
  for example for parameter scans;
* read the output of the drift-diffusion models: structured 1D, 2D and 3D
  grids (Cartesian and cylindrical) and unstructured 2D grids (UCC, gmsh), as
  well as time histories;
* browse output in an interactive Makie viewer (GLMakie, or WGLMakie in a
  browser), also while a simulation is still running;
* export to ParaView as VTKHDF files with time steps.

Unstructured 3D output goes through the same reader but has no test fixture.

## Installation

The package is not registered. Install it from its directory:

```julia
using Pkg
Pkg.develop(path="/path/to/PLASIMO.jl")
```

The viewer needs a Makie backend (`GLMakie`, `WGLMakie` or `CairoMakie`), and
the VTKHDF export needs `HDF5`. Both are optional dependencies: the matching
functionality becomes available once you load them.

Running PLASIMO needs a PLASIMO installation (tested with 11.1). The package
uses the `PLASIMO_*` environment variables of the Julia process (see
[Running PLASIMO](@ref)).

## Quick start

```julia
using PLASIMO

# edit and run a model
m = readgum("plasmaneedle.gum")
m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "400*V"
run = runplasimo(m; prefix="needle_400V")

# read the output
out = PlasimoOutput(run)                   # or PlasimoOutput("data/"; prefix="needle_400V")
ne = out["plasma_densities", "e"]          # electron density, all snapshots
ne[end]                                    # last snapshot, as an array on the grid
history(out, "status_history")["P"]        # dissipated power over time

# look at it
using GLMakie
plasimoview(out)

# or in ParaView
using HDF5
savevtkhdf("vtk", out)
```

## Contents

```@contents
Pages = ["inputs.md", "running.md", "output.md", "viewer.md", "vtk.md", "formats.md", "api.md"]
Depth = 2
```
