# Builds the test fixtures in this directory from full PLASIMO runs of the
# drift_diffusion examples shipped with PLASIMO 11.1 (shortened schedules):
#
#   plasmaneedle.gum        -> prefix struct2d (2D structured, cylindrical)
#   plasmaneedle_unstr.gum  -> prefix ucc2d    (2D unstructured, gmsh; with `OutputFile` added
#                              to the four electrode HistoryData blocks, run prefix hist2d)
#   1d_DBD_lowpressure.gum  -> prefix struct1d
#   3d_qtube.gum            -> prefix struct3d (3D structured, cylindrical)
#
# Usage: julia make_fixtures.jl <run data dir> <hist2d data dir> <mesh file>
#        (run prefixes: needle, 1d_dbd, 3d-qtube in the first, hist2d in the second;
#        the mesh is plplugins/drift_diffusion/input/plasmaneedle_grid_unstr.msh of the
#        PLASIMO installation)
#
# Files are cut to their first two snapshots, and rows are thinned so the
# fixtures stay small: structured files keep a sub-box (still a tensor grid with
# masked parts), unstructured files keep every 8th row (same rows in every
# snapshot).

const SRC = ARGS[1]
const SRC_UCC = ARGS[2]
const SRC_MESH = ARGS[3]
const DST = @__DIR__

function trim(src, dst; keep::Function, nsnap=2)
    open(dst, "w") do out
        snap = 0; row = 0
        for l in eachline(src)
            if startswith(l, "# time =")
                snap += 1; row = 0
                snap > nsnap && break
            end
            if isempty(strip(l)) || startswith(l, '#')
                println(out, l)
            else
                row += 1
                x = parse.(Float64, split(l))
                keep(x, row) && println(out, l)
            end
        end
    end
end

function copyrun(from, to; keep, fields, src=SRC, histories=String[])
    for f in fields
        trim(joinpath(src, "$(from)_$f.dat"), joinpath(DST, "$(to)_$f.dat"); keep)
    end
    for f in ["inputfile.gum", "specieslist_latex.tex", "plasma_history_volume_averaged_Density.dat",
              "times.dat", "status_history.dat", ("$h.dat" for h in histories)...]
        s = read(joinpath(src, "$(from)_$f"), String)
        write(joinpath(DST, "$(to)_$f"), s)
    end
end

copyrun("needle", "struct2d"; keep=(x, _) -> 0.0025 <= x[1] <= 0.0035 && x[2] <= 0.0005,
        fields=["em-region_potential", "plasma_densities", "plasma_electric_field"])
copyrun("hist2d", "ucc2d"; keep=(_, i) -> i % 8 == 1, src=SRC_UCC,
        fields=["interior_potential", "plasma_densities", "plasma_electric_field_vector"],
        histories=["plasma_history_Current", "plasma_history_ElectrodePotential"])
copyrun("1d_dbd", "struct1d"; keep=(_, i) -> true,
        fields=["interior_potential", "plasma_densities", "plasma_electric_field"])
copyrun("3d-qtube", "struct3d"; keep=(x, _) -> x[1] <= 0.02,
        fields=["em-region_potential", "plasma_densities", "plasma_electric_field"])
cp(SRC_MESH,
   joinpath(DST, "plasmaneedle_grid_unstr.msh"); force=true)
