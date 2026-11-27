# Output formats

The field files of PLASIMO 11.1's drift-diffusion models come in three
dialects:

| | header | coordinates | blocks |
|:--|:--|:--|:--|
| structured 2D/3D | `# - column 3: densities e` | `x y [z]` | a blank line between grid lines; `# point location: k` per staggered component |
| 1D | `#   - column 2: 'densities' [m^-3] [field name n_e]` | `position` | |
| unstructured (UCC) | none | `x y` | one block |

Every snapshot starts with `# time = t` and ends with two blank lines. All
snapshots are appended to one file.

The reader handles these details:

* Structured output includes values on boundary faces, e.g. on an electrode
  surface. These form sparse grid lines in the tensor grid. For display only,
  the viewer fills them in from their neighbours; the data are not changed.
* 3D cylindrical output is written in Cartesian coordinates
  `(z, r cos φ, r sin φ)`. The axis rows are repeated for each φ plane, and
  the periodic plane φ = 2π is included. The reader converts the coordinates
  back to `(z, r, φ)`.
* Unstructured output has no header. Its columns are named the way the
  structured writers name them (`V`, `Te`, `E_N` etc., with species names from
  `<prefix>_specieslist_latex.tex`). Units come from a table of the SI units
  that the 1D headers state. The rows are cell centroids and boundary-face
  midpoints; the `*_vector` files are on faces.
* The 1D writer names densities `n_e`, `nHe` etc. They are renamed to the
  species names, so `out["plasma_densities", "e"]` works in every dimension.
* History tables (`*_history_*.dat`, `*_times.dat`) use the 1D header
  style. `*_status_history.dat` consists of `# time` blocks of
  `name = value unit` lines.
