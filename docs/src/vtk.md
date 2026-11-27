# Export to ParaView

[`savevtkhdf`](@ref) writes the output as VTKHDF files, which ParaView (≥ 5.12)
opens directly, with the snapshots as time steps. It needs the HDF5 package:

```julia
using PLASIMO, HDF5
out = PlasimoOutput("run/data"; prefix="needle")
savevtkhdf("vtk", out)                               # all files, all snapshots
savevtkhdf("vtk", out; files=["plasma_densities"], steps=1:10:nsnapshots(out["plasma_densities"]))
savevtkhdf("ne.vtkhdf", out["plasma_densities"])    # one file
```

The files are VTKHDF 2.0 `UnstructuredGrid`s with a `Steps` group. The mesh is
stored once and the data of all steps follow each other. A file therefore
takes about `8 bytes × points × variables × steps`. Exporting all 120
snapshots of a 500 MB 2D run takes about 8 s.

## Which files

All variables that live on the same grid and have the same output times go
into one file:

* `<prefix>_<region>.vtkhdf`: the grid with the most variables of a region,
  i.e. the densities, potential, temperatures etc.;
* `<prefix>_<region>_<first variable>.vtkhdf`: other grids. For example,
  `needle_plasma_J_z.vtkhdf` holds the z components of the fluxes (`E_z`,
  `J_z` etc.), which live on the z faces.

If a variable name is already taken in a file, the quantity is put in front
(`<quantity>_<name>`). Units are not stored.

## Geometry

* Structured grids:
  * The values are point data on the data points. Neighbouring points are
    joined into lines (1D), quads (2D) or hexahedra (3D).
  * Boundary-face values, e.g. on an electrode surface, form lines in 2D and
    quads in 3D.
  * Points that are in no cell become vertices.
  * 2D `(z, r)` becomes `(x, y)`, and 3D cylindrical output is written in
    Cartesian coordinates.
* Unstructured grids:
  * The values are cell data on the gmsh elements. Boundary-face values are
    line cells (in 2D), so ParaView's *Extract Cells By Type* filter separates
    them.
  * Face data (`*_vector` files) are written as vertices with point data.

[`VTKMesh`](@ref) builds this geometry. You can also use it directly:

```@example vtk
using PLASIMO
data = joinpath(pkgdir(PLASIMO), "test", "data")
m = VTKMesh(grid(PlasimoOutput(data; prefix="struct2d")["plasma_densities"], "e"))
size(m.points), m.association, length(m.types)
```
