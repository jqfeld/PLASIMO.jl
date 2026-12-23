using PLASIMO
using Test

const DATA = joinpath(@__DIR__, "data")
const MESH = joinpath(DATA, "plasmaneedle_grid_unstr.msh")

# First data row of snapshot k of a file, parsed independently of the package.
function rawrows(path, k)
    rows = Vector{Vector{Float64}}()
    snap = 0
    for l in eachline(path)
        startswith(l, "# time =") && (snap += 1; continue)
        snap == k || continue
        (isempty(strip(l)) || startswith(l, '#')) && continue
        push!(rows, parse.(Float64, split(l)))
    end
    return rows
end

# Why the tests that run PLASIMO cannot be done here, or `nothing` if they can:
# they need the executable, its runtime config and the data files of the model.
function plasimo_missing(inputfile)
    exe = try plasimo_exe() catch; return "no plasimo executable; set PLASIMO_DIR" end
    e = plasimo_env()
    config = runtimeconfig(e)
    isfile(config) || return "found $exe, but not the runtime config $config; set PLASIMO_DIR"
    for m in eachmatch(r"^\s*File\s+(.+?)\s*$"m, read(inputfile, String))
        f = expandvars(strip(m[1], '"'); vars=e)
        isfile(f) || return "found $exe, but not the input data $f; set PLASIMO_DIR"
    end
    return nothing
end

# PLASIMO_CONFIG may be relative to the `config` directory of the installation.
runtimeconfig(e) = joinpath(e["PLASIMO_DIR"], "config", e["PLASIMO_CONFIG"])

@testset "PLASIMO.jl" begin

@testset "gum" begin
    g = parsegum("""
    A\t1 2
    Block x {
        Leaf "quoted value
    over lines"
        _Disabled 3
        Inner { K v }
    }
    _Block { Z 0 }
    """)
    @test gumvalue(g, "A") == "1 2"
    b = g["Block"]
    @test b.values == ["x"] && b.isblock
    @test gumvalue(b, "Leaf") == "quoted value\nover lines"
    @test !haskey(b, "Disabled") && haskey(b, "_Disabled")
    @test gumvalue(b["Inner"], "K") == "v"
    @test length(findall(g, "Block")) == 1
    @test_throws KeyError g["Missing"]
    @test_throws ErrorException parsegum("A {")

    @test expandvars("\$(PLASIMO_INPUTDATA_DIR)/x") == get(ENV, "PLASIMO_INPUTDATA_DIR", plasimo_dir()) * "/x"
    @test expandvars("\$(FOO)/x"; vars=Dict("FOO" => "bar")) == "bar/x"
    @test expandvars("\$(SURELY_UNDEFINED_VAR_123)") == "\$(SURELY_UNDEFINED_VAR_123)"

    inp = readgum(joinpath(DATA, "ucc2d_inputfile.gum"))
    @test gumvalue(inp["Grid"], "Type") == "GMSH"
    @test gumvalue(inp["MainIterConfig"], "Prefix") == "hist2d"   # fixture renamed from this run
end

@testset "gum syntax and writer" begin
    # comments (also after values and with quotes/braces in them), `{` on the next line
    src = """
    # header comment "with quote" {
    Isotope\tDb\t260*amu #AKA Hahnium
    Temperature\t"360*K" # + 10000*K*x/m"
    Sec
    {
    \tLeaf\t"two words"\t""\t"{"
    }
    Annotation {
    \t"a bare string"
    }
    """
    g = parsegum(src)
    @test keys(g) == ["Isotope", "Temperature", "Sec", "Annotation"]
    @test gumvalue(g, "Isotope") == "Db 260*amu"
    @test gumvalue(g, "Temperature") == "360*K"
    @test g["Sec"].isblock && g["Sec/Leaf"].values == ["two words", "", "{"]
    @test g.children[1].key == "#" && g.children[1].values == [" header comment \"with quote\" {"]
    s = gumstring(g)
    @test parsegum(s) == g && gumstring(parsegum(s)) == s
    @test occursin("\tLeaf\t\"two words\"\t\"\"\t\"{\"\n", s)
    @test occursin("\t\"a bare string\"\n", s)
    @test_throws ArgumentError gumstring(gumleaf("A", "say \"hi\" now"))
    @test_throws ErrorException parsegum("A \"unterminated")

    # PLASIMO's own echo of an input is reproduced byte for byte
    for f in filter(endswith("_inputfile.gum"), readdir(DATA; join=true))
        @test gumstring(readgum(f)) == read(f, String)
    end
end

@testset "gum editing" begin
    m = readgum(joinpath(DATA, "struct2d_inputfile.gum"))
    @test m.source == joinpath(DATA, "struct2d_inputfile.gum")
    @test gumvalue(m, "MainIterConfig/Prefix") == "needle"
    @test m["MainIterConfig/Prefix"] === m["MainIterConfig"]["Prefix"]
    @test haskey(m, "Grid/Geometry") && !haskey(m, "Grid/Nope") && !haskey(m, "Nope/Deeper")
    @test get(m, "Nope/Deeper", 0) == 0
    @test_throws KeyError m["Nope/Deeper"]

    # selectors
    pots = findall(m["EM/EMScheduleBlock"], "Potential")
    @test m["EM/EMScheduleBlock/Potential[2]"] === pots[2]
    @test m["EM/EMScheduleBlock/Potential[Type=Constant]"] === pots[2]
    @test m["EM/EMScheduleBlock/Potential[ApplyAt=Powered]"] === pots[1]
    @test get(m, "EM/EMScheduleBlock/Potential[9]", nothing) === nothing
    @test_throws ArgumentError m["EM/EMScheduleBlock/Potential[x]"]

    # set values: existing leaf, new leaf, several values, numbers
    m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "400*V"
    @test gumvalue(pots[1], "Amplitude") == "400*V"
    m["MainIterConfig/NewLeaf"] = (1, 2.5, "x y")
    @test m["MainIterConfig/NewLeaf"].values == ["1", "2.5", "x y"]
    @test m["MainIterConfig"].children[end].key == "NewLeaf"
    m["MainIterConfig/MaximumIterations"] = 5
    @test gumvalue(m, "MainIterConfig/MaximumIterations") == "5"
    @test_throws ArgumentError m["MainIterConfig/TimeSchedule"] = "x"     # a block
    @test_throws KeyError m["Nope/Leaf"] = 1
    @test_throws ArgumentError m["MainIterConfig/Bad"] = [1, nothing]
    @test !haskey(m, "MainIterConfig/Bad")                                   # no leaf added on error

    # replace and insert blocks
    m["MatrixSolver"] = gumblock("Whatever", gumleaf("Type", "SuperLUSolver"))
    @test gumvalue(m, "MatrixSolver/Type") == "SuperLUSolver" && m["MatrixSolver"].key == "MatrixSolver"
    push!(m["MatrixSolver"], gumleaf("Ordering", "COLAMD"))
    @test gumvalue(m, "MatrixSolver/Ordering") == "COLAMD"
    blk = gumblock("Extra", gumleaf("A", 1); values=("v",))
    m["Extra"] = blk
    @test m["Extra"] == blk && m["Extra"] !== blk                           # a copy

    # enable/disable, delete
    a, b = m["MatrixSolver"], m["_MatrixSolver"]
    disable!(a); enable!(b)
    @test isdisabled(a) && !isdisabled(b) && m["MatrixSolver"] === b
    disable!(a); @test a.key == "_MatrixSolver"                            # idempotent
    enable!(m, "_MatrixSolver"); @test !isdisabled(a)
    @test enable!(gumleaf("__A", 1)).key == "_A" && enable!(gumleaf("A", 1)).key == "A"
    disable!(m, "InitViews"); @test haskey(m, "_InitViews") && !haskey(m, "InitViews")
    delete!(m, "_InitViews"); @test !haskey(m, "_InitViews")
    @test_throws KeyError delete!(m, "_InitViews")

    # the edited model survives writing
    @test parsegum(gumstring(m)) == m
end

@testset "gum includes" begin
    dir = mktempdir()
    mkpath(joinpath(dir, "sub"))
    write(joinpath(dir, "model.gum"), "Sec {\n\tInclude\tflat.gin\tFlat\n\tInclude\tsub/sub.gin\n\tLeaf 0\n}\n_Include missing.gin\n")
    write(joinpath(dir, "flat.gin"), "# comment\nLeafF\t1\n")
    write(joinpath(dir, "sub", "sub.gin"), "Include\tdeep.gin\tDeep\nLeafS\t4\n")
    write(joinpath(dir, "sub", "deep.gin"), "LeafD\t\$(DEEPVAL)\n")
    g = readgum(joinpath(dir, "model.gum"))
    @test gumvalue(g, "Sec/Include") == "flat.gin Flat"                     # not followed by default
    e = readgum(joinpath(dir, "model.gum"); includes=true)
    @test gumvalue(e, "Sec/Flat/LeafF") == "1"
    @test !any(PLASIMO.iscomment, e["Sec/Flat"].children)                            # comments of included files dropped
    @test gumvalue(e, "Sec/LeafS") == "4"                                    # no name: inline
    @test gumvalue(e, "Sec/Deep/LeafD") == "\$(DEEPVAL)"                     # relative to sub/
    @test gumvalue(e, "Sec/Leaf") == "0" && haskey(e, "_Include")
    @test count(c -> c.key == "#", e["Sec"].children) == 3                  # flat, sub, and deep (inlined with sub)
    @test e["Sec"].children[1].values == [" included from file 'flat.gin':"]
    write(joinpath(dir, "loop.gin"), "Include loop.gin\n")
    @test_throws ErrorException readgum(joinpath(dir, "loop.gin"); includes=true)
    write(joinpath(dir, "missing.gum"), "Include\tnothere.gin\n")
    @test_throws ErrorException readgum(joinpath(dir, "missing.gum"); includes=true)
end

@testset "runplasimo" begin
    e = plasimo_env(; outputdir="rel", env=Dict("FOO" => 1))
    @test e["PLASIMO_OUTPUT_DIR"] == abspath("rel") && e["FOO"] == "1"
    @test all(haskey(e, k) for k in ("PLASIMO_DIR", "PLASIMO_INPUTDATA_DIR", "PLASIMO_CONFIG"))
    @test any(p -> startswith(p, e["PLASIMO_DIR"]), split(e["LD_LIBRARY_PATH"], ':'))
    # a PLASIMO_DIR in `env` also sets what is derived from it
    dir = mktempdir()                                                       # an empty installation
    e = withenv("PLASIMO_INPUTDATA_DIR" => nothing, "PLASIMO_CONFIG" => nothing, "LD_LIBRARY_PATH" => nothing) do
        plasimo_env(; env=Dict("PLASIMO_DIR" => dir))
    end
    @test e["PLASIMO_INPUTDATA_DIR"] == dir && e["LD_LIBRARY_PATH"] == joinpath(dir, "lib")
    @test e["PLASIMO_CONFIG"] == joinpath(dir, "config", "runtimecnf.local")
    @test_throws ErrorException withenv(() -> plasimo_exe(dir), "PATH" => "")

end

@testset "PLASIMO runs" begin
    inputfile = joinpath(DATA, "struct1d_inputfile.gum")
    reason = plasimo_missing(inputfile)
    if reason !== nothing
        @info "Skipping the PLASIMO runs: $reason"
        @test_skip false                                                    # shown as `Broken` in the summary
    else
        base = readgum(inputfile)
        base["MainIterConfig/TimeSchedule/ScheduleBlock/BlockDuration"] = "2e-7*s"
        base["MainIterConfig/TimeSchedule/ScheduleBlock/dt_log"] = "1e-7*s"
        tmp = mktempdir()

        r = runplasimo(base; outputdir=joinpath(tmp, "o"), prefix="a", echo=false)
        @test success(r) && !process_running(r)
        @test r.datadir == joinpath(tmp, "o", "data") * "/" && r.prefix == "a"
        @test gumvalue(base, "MainIterConfig/Prefix") == "1d_dbd"                 # the model is not changed
        @test readgum(r.inputfile) == r.model && gumvalue(r.model, "MainIterConfig/Prefix") == "a"
        @test any(contains("Unloading library"), readlog(r))
        out = PlasimoOutput(r)
        @test times(out["plasma_densities"]) ≈ [0, 1e-7, 2e-7] rtol = 0.05
        @test occursin("finished", repr(r))

        # Directory from an environment variable; relative paths against cwd
        m = deepcopy(base)
        m["MainIterConfig/Directory"] = "\$(PLASIMOJL_TESTDIR)/d/"
        r = runplasimo(m; env=Dict("PLASIMOJL_TESTDIR" => tmp), echo=false)
        @test success(r) && r.datadir == joinpath(tmp, "d") * "/"
        @test r.env["PLASIMOJL_TESTDIR"] == tmp
        m["MainIterConfig/Directory"] = "rel/data/"
        cwd = mktempdir()
        r = runplasimo(m; cwd, outputdir=tmp, prefix="relrun", echo=false)          # relative to PLASIMO_OUTPUT_DIR
        @test success(r) && r.cwd == cwd && isfile(joinpath(tmp, "rel", "data", "relrun_plasma_densities.dat"))
        @test_throws ErrorException runplasimo(gumblock("", gumleaf("A", 1)); echo=false)
        m["MainIterConfig/Directory"] = "\$(PLASIMOJL_UNSET_VAR)/x"
        @test_throws ErrorException runplasimo(m; echo=false)

        # a relative Include keeps working when the model is written elsewhere
        src = joinpath(tmp, "src"); mkpath(src)
        mix = base["PlasmaRegion/Mixture"]
        writegum(joinpath(src, "mix.gin"), gumblock("", mix.children...))
        m = deepcopy(base)
        pr = m["PlasmaRegion"].children
        pr[findfirst(c -> c.key == "Mixture", pr)] = gumleaf("Include", "mix.gin", "Mixture")
        writegum(joinpath(src, "model.gum"), m)
        r = runplasimo(joinpath(src, "model.gum"); outputdir=joinpath(tmp, "o"), prefix="inc", echo=false)
        @test success(r)
        @test gumvalue(r.model, "PlasmaRegion/Include") == joinpath(src, "mix.gin") * " Mixture"
        @test readgum(r.inputfile; includes=true)["PlasmaRegion/Mixture"] == mix

        # log level through a copy of the runtime config
        n = Dict(lv => (r = runplasimo(base; outputdir=joinpath(tmp, "o"), prefix="log$lv", loglevel=lv, echo=false);
                        @test success(r);
                        [count(startswith("Log($k)"), readlog(r)) for k in 0:4]) for lv in (0, 3))
        @test n[0][2] > 0 && n[3][1:3] == [0, 0, 0] && n[3][4] > 0
        cfg = readgum(joinpath(tmp, "o", "data", "log3_runtimecnf"))
        @test gumvalue(cfg, "LogLevel") == "3"
        e = plasimo_env()
        orig = readgum(runtimeconfig(e)); orig["LogLevel"] = 3
        PLASIMO._absincludes!(orig, dirname(runtimeconfig(e)), e)               # the copy is in another directory
        @test cfg == orig                                                       # only LogLevel changed
        @test_throws ArgumentError runplasimo(base; loglevel=7)

        # echo, async run, failure
        r = redirect_stdout(devnull) do
            runplasimo(base; outputdir=joinpath(tmp, "o"), prefix="echo")
        end
        @test success(r) && length(readlog(r)) > 10
        r = runplasimo(base; outputdir=joinpath(tmp, "o"), prefix="async", wait=false)
        @test r isa PlasimoRun
        wait(r)
        @test success(r)
        bad = deepcopy(base)
        bad["MainIterConfig/TimeSchedule/ScheduleBlock/BlockDuration"] = "2e-7*kg"
        err = try runplasimo(bad; outputdir=joinpath(tmp, "o"), prefix="bad", echo=false); nothing catch x; x end
        @test err isa ErrorException && occursin("incompatible with expected unit", err.msg)
    end
end

@testset "gmsh" begin
    m = readgmsh(MESH)
    @test m.dim == 2
    @test size(m.nodes) == (3, 2593)
    @test length(m.elements) == 5184
    @test count(==(2), m.eldim) == 4921 + 96
    @test Set(values(m.physicalnames)) == Set(["Powered", "Substrate", "Boundary", "Discharge", "Perspex"])
    tri = findfirst(==(2), m.eldim)
    @test physicalname(m, tri) in ("Discharge", "Perspex")
    @test centroid(m, tri) ≈ sum(m.nodes[:, n] for n in m.elements[tri]) / 3
end

@testset "gmsh versions" begin
    mktempdir() do dir
        p = joinpath(dir, "m.msh")
        write(p, "\$MeshFormat\n4 0 8\n\$EndMeshFormat\n")
        @test_throws "unsupported gmsh format version 4.0" readgmsh(p)
    end
end

@testset "species list" begin
    @test readspecies(joinpath(DATA, "struct2d_specieslist_latex.tex")) ==
          ["e", "He*", "He+", "He2+", "He2", "N2+", "He", "N2"]
end

@testset "prefix detection" begin
    @test_throws ErrorException PlasimoOutput(DATA)   # several runs in one directory
    @test_throws ErrorException PlasimoOutput(joinpath(DATA, "nonexistent"))
end

@testset "2D structured" begin
    out = PlasimoOutput(DATA; prefix="struct2d")
    @test out.dim == 2 && out.structured && out.coordsys == "cylindrical"
    @test axisnames(out)[1:2] == ("z", "r")
    @test keys(out) == ["em-region_potential", "plasma_densities", "plasma_electric_field"]
    df = out["plasma_densities"]
    @test variables(df) == out.species
    @test unit(df, "e") == "m^-3"
    @test nsnapshots(df) == 2
    @test times(df) ≈ [0.0, 1.02371e-9]
    g = grid(df, "e")
    @test g isa StructuredGrid{2}
    raw = rawrows(df.path, 2)
    @test npoints(g) == length(raw)
    @test count(mask(g)) == npoints(g)
    @test snapshot(df, "e", 2) == [r[3] for r in raw]
    @test snapshot(df, "N2", 2) == [r[10] for r in raw]
    @test points(g) ≈ reduce(hcat, [r[1:2] for r in raw])
    A = df["e", 2]
    @test size(A) == size(g)
    @test count(isfinite, A) == npoints(g)
    @test A[g.index] == snapshot(df, "e", 2)
    # the pin surface z = 2.75 mm is a sparse face line: masked elsewhere
    i = findfirst(==(0.00275), g.coords[1])
    @test 0 < count(mask(g)[i, :]) < size(g, 2) ÷ 2

    fs = out["plasma_densities", "He+"]
    @test length(fs) == 2 && isequal(fs[end], fs(1e-9)) && times(fs) == times(df)
    @test isequal(collect(fs)[1], fs[1])
    @test timeindex(df, 0.9e-9) == 2

    # staggered flux components
    ef = out["plasma_electric_field"]
    @test variables(ef) == ["E_z", "E_r"]
    @test unit(ef, "E_z") == "V/m"
    @test grid(ef, "E_z").coords != grid(ef, "E_r").coords
    @test_throws KeyError ef["E"]
end

@testset "2D unstructured" begin
    out = PlasimoOutput(DATA; prefix="ucc2d", mesh=MESH)
    @test out.dim == 2 && !out.structured && out.mesh !== nothing
    df = out["plasma_densities"]
    @test variables(df) == out.species
    g = grid(df)
    @test g isa UnstructuredGrid{2}
    raw = rawrows(df.path, 1)
    @test npoints(g) == length(raw)
    @test snapshot(df, "He*", 1) == [r[4] for r in raw]
    @test all(!=(:none), g.location)         # cells, boundary faces, interface faces
    cells = findall(==(:cell), g.location)
    @test length(cells) > 0.9 * npoints(g)
    @test all(physicalname(out.mesh, g.entity[k]) == "Discharge" for k in cells)
    for k in cells[1:20:end]                  # cell centre = element centroid (6 digits)
        @test isapprox(centroid(out.mesh, g.entity[k])[1:2], g.points[:, k]; rtol=1e-5)
    end
    els, vals = cellvalues(g, snapshot(df, "e", 2))
    @test length(els) == length(cells) == length(vals)
    nv = nodevalues(g, snapshot(df, "e", 2))
    @test length(nv) == size(out.mesh.nodes, 2)
    @test count(isfinite, nv) > 0
    v = snapshot(df, "e", 2)
    @test minimum(filter(isfinite, nv)) >= minimum(v) * (1 - 1e-12) && maximum(filter(isfinite, nv)) <= maximum(v) * (1 + 1e-12)

    @test variables(out["interior_potential"]) == ["V"]
    @test unit(out["interior_potential"], "V") == "V"
    # Perspex cells belong to the potential region
    gp = grid(out["interior_potential"])
    @test any(k -> gp.location[k] == :cell && physicalname(out.mesh, gp.entity[k]) == "Perspex", 1:npoints(gp))

    ev = out["plasma_electric_field_vector"]
    @test variables(ev) == ["E_z", "E_r"]
    @test all(in((:face, :boundary)), grid(ev).location)

    # mesh found without the keyword (input-file path or the data directory)
    @test PlasimoOutput(DATA; prefix="ucc2d").mesh !== nothing
    # without mesh: data readable, no locations
    df2 = DataFile(df.path; quantity="densities", dim=2, structured=false, species=out.species)
    @test snapshot(df2, "e", 1) == snapshot(df, "e", 1)
    @test all(==(:none), grid(df2).location)
    @test_throws ErrorException DataFile(df.path)   # no header and no dim
end

@testset "1D" begin
    out = PlasimoOutput(DATA; prefix="struct1d")
    @test out.dim == 1 && out.structured
    df = out["plasma_densities"]
    @test variables(df) == ["e", "He+", "He"]     # written as n_e, n_He+, nHe
    fs = df["e"]
    @test fs[1] isa Vector{Float64}
    @test length(fs[1]) == length(grid(fs).coords[1])
    raw = rawrows(df.path, 2)
    @test snapshot(df, "He", 2) == [r[4] for r in raw]
    @test unit(out["plasma_electric_field"], "E") == "V/m"
    @test variables(out["interior_potential"]) == ["V"]
end

@testset "3D structured cylindrical" begin
    out = PlasimoOutput(DATA; prefix="struct3d")
    @test out.dim == 3 && out.coordsys == "cylindrical"
    df = out["em-region_potential"]
    g = grid(df)
    @test g isa StructuredGrid{3} && g.coordsys == "cylindrical"
    z, r, φ = g.coords
    @test minimum(r) == 0 && all(>=(0), r)
    @test φ[1] == 0 && φ[end] ≈ 2π
    @test npoints(g) == length(rawrows(df.path, 1))
    A = df["V", 1]
    @test isequal(isnan.(A[:, :, 1]), isnan.(A[:, :, end]))      # periodic copy of φ = 0
    @test maximum(abs, filter(isfinite, A[:, :, 1] - A[:, :, end])) < 1e-3
    # Cartesian coordinates recovered from (z, r, φ)
    P = points(g)
    raw = reduce(hcat, [x[1:3] for x in rawrows(df.path, 1)])
    off = findall(>(0), P[2, :])
    @test all(isapprox.(raw[2, off], P[2, off] .* cos.(P[3, off]); atol=1e-5 * maximum(r)))
    @test all(isapprox.(raw[3, off], P[2, off] .* sin.(P[3, off]); atol=1e-5 * maximum(r)))
    @test variables(out["plasma_electric_field"]) == ["E_z", "E_r", "E_φ"]
end

@testset "histories" begin
    out = PlasimoOutput(DATA; prefix="struct2d")
    @test histories(out) == ["plasma_history_volume_averaged_Density", "status_history", "times"]
    h = history(out, "plasma_history_volume_averaged_Density")
    @test h.names == ["t", out.species...]
    @test h.units[1] == "s" && unit(h, "e") == "m^-3"
    @test timecolumn(h) == "t"
    @test issorted(h["t"])
    @test history(out, "plasma_history_volume_averaged_Density") === h    # cached
    @test size(Matrix(h)) == (nrows(h), length(h.names))
    t = history(out, "times")
    @test t.names == ["nr_timesteps", "time", "iteration", "residue", "time_step"]
    @test t.units[2] == "s" && timecolumn(t) == "time"

    # electrode histories (HistoryData with OutputFile)
    u = PlasimoOutput(DATA; prefix="ucc2d")
    @test "plasma_history_Current" in histories(u)
    c = history(u, "plasma_history_Current")
    @test c.names == ["t", "Powered", "Substrate"]
    @test unit(c, "Powered") == "A"
    rows = [parse.(Float64, split(l)) for l in eachline(c.path) if !startswith(l, '#') && !isempty(strip(l))]
    @test c["Powered"] == [r[2] for r in rows]
    @test unit(history(u, "plasma_history_ElectrodePotential"), "Substrate") == "V"

    # status history: one row per `# time` block
    st = history(u, "status_history")
    @test st.kind == :status
    @test st["t"] == history(u, "times")["time"]          # both written every dt_log
    @test nrows(st) == count(l -> startswith(l, "# time ="), eachline(st.path))
    @test unit(st, "I(Powered)") == "A" && unit(st, "V(Powered)") == "V" && unit(st, "P") == "W"
    @test unit(st, "Current time") == "s" && unit(st, "n e") == "m^-3"
    @test st["Current time"] == st["t"]
    @test !haskey(st, "FPU status (after iteration)")         # non-numeric lines skipped
    lines = collect(eachline(st.path))
    vline = filter(l -> startswith(l, "V(Powered)"), lines)
    @test st["V(Powered)"] == [parse(Float64, split(l)[3]) for l in vline]

    # growing files: only complete lines/blocks are read, refresh! appends
    mktempdir() do dir
        for (f, n) in (("ucc2d_plasma_history_Current.dat", "Powered"), ("ucc2d_status_history.dat", "I(Powered)"))
            src = joinpath(DATA, f); full = read(src)
            p = joinpath(dir, f)
            cut = length(full) * 2 ÷ 3
            write(p, full[1:cut])
            g = readhistory(p)
            ref = readhistory(src)
            @test 0 < nrows(g) < nrows(ref)
            @test g[n] == ref[n][1:nrows(g)]
            open(io -> write(io, full[cut+1:end]), p, "a")
            n0 = nrows(g)
            @test refresh!(g) == nrows(ref) - n0
            @test nrows(g) == nrows(ref) && isequal(g[n], ref[n])
            @test refresh!(g) == 0
        end

        # rows with another number of columns are skipped, with a warning
        p = joinpath(dir, "t_history_x.dat")
        write(p, "1 2\n3\n4 5\n")
        g = @test_logs (:warn, r"skipped 1 rows") readhistory(p)
        @test g["col1"] == [1, 4]
        # rewritten file (run started again)
        write(p, "7 8\n")
        @test refresh!(g) == 1 && g["col2"] == [8]
        # ... also when the new file is longer
        write(p, "5 6\n7 9\n1 1\n")
        @test refresh!(g) == 3 && g["col2"] == [6, 9, 1]

        # no table yet; header flushed in parts
        p = joinpath(dir, "c_history_Current.dat")
        write(p, "")
        g = readhistory(p)
        @test nrows(g) == 0 && timecolumn(g) == ""
        lines = readlines(joinpath(DATA, "ucc2d_plasma_history_Current.dat"); keep=true)
        write(p, join(lines[1:3]))
        refresh!(g)
        @test g.names == ["t", "Powered"] && nrows(g) == 0
        write(p, join(lines[1:12]))
        @test refresh!(g) == 6
        @test g.names == ["t", "Powered", "Substrate"] && unit(g, "Substrate") == "A"

        # status block read while it is written, at the blank line inside it:
        # the row is completed by the next refresh!
        src = joinpath(DATA, "struct2d_status_history.dat"); full = read(src, String)
        ref = readhistory(src)
        p = joinpath(dir, "struct2d_status_history.dat")
        cut = last(findnext("\n\n", full, first(findfirst("Residue:", full))))
        write(p, full[1:cut])
        g = readhistory(p)
        @test nrows(g) == 1 && !haskey(g, "n e")
        write(p, full)
        @test refresh!(g) == nrows(ref) - 1
        @test g.names == ref.names && g.units == ref.units
        @test all(isequal(g[n], ref[n]) for n in ref.names)
        @test refresh!(g) == 0
        # a finished block followed by an unfinished one
        o2 = PLASIMO._scan_times(codeunits(full), 0)[1][2]
        cut2 = last(findnext("\n\n", full, first(findnext("Residue:", full, o2))))
        write(p, full[1:cut2])
        g = readhistory(p)
        @test nrows(g) == 2 && isnan(g["n e"][2]) && g["n e"][1] == ref["n e"][1]
        write(p, full)
        @test refresh!(g) == nrows(ref) - 2
        @test all(isequal(g[n], ref[n]) for n in ref.names)
    end
end

@testset "growing file / refresh!" begin
    src = joinpath(DATA, "struct2d_plasma_densities.dat")
    full = read(src)
    mktempdir() do dir
        p = joinpath(dir, "x_plasma_densities.dat")
        # cut in the middle of the second snapshot
        offs, _ = PLASIMO._scan_times(full, 0)
        cut = offs[2] + (length(full) - offs[2]) ÷ 2
        write(p, full[1:cut])
        df = DataFile(p; quantity="densities")
        @test nsnapshots(df) == 1
        @test length(df.times) == 2       # indexed, but incomplete
        @test_throws BoundsError snapshot(df, "e", 2)
        @test refresh!(df) == 0
        open(io -> write(io, full[cut+1:end]), p, "a")
        @test refresh!(df) == 1           # the new bytes complete snapshot 2
        @test nsnapshots(df) == 2
        @test snapshot(df, "e", 2) == snapshot(DataFile(src), "e", 2)
        open(io -> write(io, full[offs[2]+1:end]), p, "a")   # one more snapshot
        @test refresh!(df) == 1
        @test nsnapshots(df) == 3
        @test snapshot(df, "e", 3) == snapshot(df, "e", 2)

        # the file grows without refresh!: the last indexed snapshot ends at the next `# time`
        p2 = joinpath(dir, "y_plasma_densities.dat")
        write(p2, full)
        df2 = DataFile(p2; quantity="densities")
        open(io -> write(io, full[offs[2]+1:end]), p2, "a")
        @test nsnapshots(df2) == 2
        @test snapshot(df2, "e", 2) == snapshot(DataFile(src), "e", 2)
        @test refresh!(df2) == 1

        # staggered file paused between its component blocks (also ends in blank lines)
        ef = read(joinpath(DATA, "struct2d_plasma_electric_field.dat"))
        eoffs, _ = PLASIMO._scan_times(ef, 0)
        loc = findnext(codeunits("# point location: 1"), ef, eoffs[2] + 1)
        p3 = joinpath(dir, "z_plasma_electric_field.dat")
        write(p3, ef[1:first(loc)-1])
        @test PLASIMO._endscomplete(read(p3))
        df3 = DataFile(p3; quantity="electric_field")
        @test nsnapshots(df3) == 1
        open(io -> write(io, ef[first(loc):end]), p3, "a")
        @test refresh!(df3) == 1
        @test snapshot(df3, "E_y", 2) == snapshot(DataFile(joinpath(DATA, "struct2d_plasma_electric_field.dat")), "E_y", 2)

        # the run is started again: the file is rewritten from the start
        write(p, full[1:offs[2]])
        @test refresh!(df) == -2 && nsnapshots(df) == 1
        @test snapshot(df, "e", 1) == snapshot(DataFile(src), "e", 1)
        @test_throws BoundsError snapshot(df, "e", 2)
        write(p, full)
        @test refresh!(df) == 1 && snapshot(df, "e", 2) == snapshot(DataFile(src), "e", 2)

        # ... also when the new file is already longer than the old one
        s1 = String(full[1:offs[2]]); s2 = String(full[offs[2]+1:end])
        retime(s, t) = replace(s, r"^# time = .*" => "# time = $t")
        write(p, retime(s2, 7) * retime(s1, 8) * retime(s1, 9))
        @test refresh!(df) == 1 && times(df) == [7, 8, 9]
        @test snapshot(df, "e", 1) == snapshot(DataFile(src), "e", 2)
        @test snapshot(df, "e", 2) == snapshot(DataFile(src), "e", 1)
        write(p, full)

        # snapshot cache: the first and the most recently used are kept
        open(io -> foreach(_ -> write(io, full[offs[2]+1:end]), 1:4), p, "a")
        dfc = DataFile(p; quantity="densities", cachesize=3)
        foreach(k -> snapshot(dfc, "e", k), (1, 2, 3, 2, 4, 5))
        @test sort!(collect(keys(dfc.cache))) == [1, 4, 5]
        foreach(k -> snapshot(dfc, "e", k), (4, 6))
        @test sort!(collect(keys(dfc.cache))) == [1, 4, 6]

        # first snapshot still being written
        p4 = joinpath(dir, "w_plasma_densities.dat")
        write(p4, full[1:offs[2]÷2])
        @test_throws ErrorException DataFile(p4; quantity="densities")

        # ... also when a staggered file pauses between the blocks of its first snapshot
        loc1 = findfirst(codeunits("# point location: 1"), ef)
        p5 = joinpath(dir, "v_plasma_electric_field.dat")
        write(p5, ef[1:first(loc1)-1])
        @test PLASIMO._endscomplete(read(p5))
        @test_throws ErrorException DataFile(p5; quantity="electric_field")
        write(p5, ef[1:eoffs[2]])
        df5 = DataFile(p5; quantity="electric_field")
        @test variables(df5) == ["E_x", "E_y"] && nsnapshots(df5) == 1
    end
end

@testset "output opened before the first field file" begin
    mktempdir() do dir
        cp(joinpath(DATA, "struct2d_inputfile.gum"), joinpath(dir, "struct2d_inputfile.gum"))
        out = PlasimoOutput(dir)
        @test isempty(keys(out))
        @test refresh!(out) === out          # still nothing to read
        for f in ("plasma_densities", "status_history")
            cp(joinpath(DATA, "struct2d_$f.dat"), joinpath(dir, "struct2d_$f.dat"))
        end
        refresh!(out)
        @test keys(out) == ["plasma_densities"]
        @test out.dim == 2
        ref = PlasimoOutput(DATA; prefix="struct2d")
        @test isequal(out["plasma_densities", "e"][end], ref["plasma_densities", "e"][end])
        @test histories(out) == ["status_history"]
    end
end

@testset "output without the input file" begin
    mktempdir() do dir
        cp(joinpath(DATA, "ucc2d_plasma_densities.dat"), joinpath(dir, "u_plasma_densities.dat"))
        cp(joinpath(DATA, "struct2d_plasma_densities.dat"), joinpath(dir, "s_plasma_densities.dat"))
        u = PlasimoOutput(dir; prefix="u", dim=2)
        @test u.structured === nothing && occursin("grid type unknown", sprint(show, u))
        @test grid(u["plasma_densities"]) isa UnstructuredGrid
        @test grid(PlasimoOutput(dir; prefix="s")["plasma_densities"]) isa StructuredGrid
    end
end

@testset "VTK geometry" begin
    # structured 2D: rows are the points, every point in a cell, quads non-degenerate
    df = PlasimoOutput(DATA; prefix="struct2d")["plasma_densities"]
    g = grid(df, "e"); m = VTKMesh(g)
    @test m.association == :point && m.rows == 1:npoints(g) && size(m.points) == (3, npoints(g))
    @test sort!(unique(m.connectivity)) == 0:npoints(g)-1
    @test count(==(PLASIMO.VTK_QUAD), m.types) > 0.8 * npoints(g)
    for i in findall(==(PLASIMO.VTK_QUAD), m.types)
        c = m.connectivity[m.offsets[i]+1:m.offsets[i+1]] .+ 1
        a = sum(m.points[1, c[j]] * m.points[2, c[mod1(j + 1, 4)]] - m.points[1, c[mod1(j + 1, 4)]] * m.points[2, c[j]] for j in 1:4)
        @test abs(a) > 0
    end
    # face lines are joined among themselves, not into the quads
    M = falses(4, 3); M[[1, 2, 4], :] .= true; M[3, 2] = true            # sparse line 3 (one point)
    @test PLASIMO._sparselines(M, 1) == [false, false, true, false] && !any(PLASIMO._sparselines(M, 2))
    zs = [0.0, 1.0, 1.5, 2.0]; rs = [0.0, 1.0, 2.0]
    gs = StructuredGrid(reduce(hcat, [[zs[I[1]], rs[I[2]]] for I in CartesianIndices(M) if M[I]]))
    ms = VTKMesh(gs)
    @test count(==(PLASIMO.VTK_QUAD), ms.types) == 4                     # 2×2 quads, bridging z = 1.5
    @test count(==(PLASIMO.VTK_VERTEX), ms.types) == 1                   # the lone face point
    # 1D: lines between neighbours
    g1 = grid(PlasimoOutput(DATA; prefix="struct1d")["plasma_densities"], "e"); m1 = VTKMesh(g1)
    @test all(==(PLASIMO.VTK_LINE), m1.types) && length(m1.types) == npoints(g1) - 1
    # 3D cylindrical: hexahedra, back in Cartesian coordinates
    g3 = grid(PlasimoOutput(DATA; prefix="struct3d")["em-region_potential"], "V"); m3 = VTKMesh(g3)
    @test count(==(PLASIMO.VTK_HEXAHEDRON), m3.types) > 0
    rmax = maximum(g3.coords[2])
    @test maximum(hypot.(m3.points[2, :], m3.points[3, :])) ≈ rmax
    @test minimum(m3.points[2, :]) < -0.9rmax && minimum(m3.points[3, :]) < -0.9rmax
    # unstructured: mesh nodes as points, cell and boundary rows as cells
    gu = grid(PlasimoOutput(DATA; prefix="ucc2d")["plasma_densities"], "e"); mu = VTKMesh(gu)
    @test mu.association == :cell
    @test length(mu.types) == count(in((:cell, :boundary)), gu.location)
    @test Set(mu.types) == Set([PLASIMO.VTK_TRIANGLE, PLASIMO.VTK_LINE])
    @test all(0 .<= mu.connectivity .< size(mu.points, 2))
    for i in 1:50:length(mu.rows)                                         # cell centroid = row coordinates
        c = mu.connectivity[mu.offsets[i]+1:mu.offsets[i+1]] .+ 1
        @test vec(sum(mu.points[1:2, c]; dims=2)) ./ length(c) ≈ gu.points[:, mu.rows[i]] rtol = 1e-4
    end
    gv = grid(PlasimoOutput(DATA; prefix="ucc2d")["plasma_electric_field_vector"], "E_z")
    @test VTKMesh(gv).association == :point                              # face data: vertices
end

@testset "VTKHDF export" begin
    using HDF5
    dir = mktempdir()
    out = PlasimoOutput(DATA; prefix="struct2d")
    paths = savevtkhdf(dir, out)
    @test basename.(paths) == ["struct2d_em-region.vtkhdf", "struct2d_plasma.vtkhdf",
                               "struct2d_plasma_E_z.vtkhdf", "struct2d_plasma_E_r.vtkhdf"]
    df = out["plasma_densities"]
    h5open(joinpath(dir, "struct2d_plasma.vtkhdf")) do h
        r = h["VTKHDF"]
        @test read(attributes(r)["Version"]) == [2, 0]
        @test read(attributes(r)["Type"]) == "UnstructuredGrid"
        @test HDF5.API.h5t_is_variable_str(HDF5.datatype(attributes(r)["Type"])) == false
        np = read(r["NumberOfPoints"])[1]
        @test size(r["Points"]) == (3, np)
        @test length(r["Offsets"]) == read(r["NumberOfCells"])[1] + 1
        @test read(attributes(r["Steps"])["NSteps"]) == nsnapshots(df)
        @test read(r["Steps/Values"]) == times(df)
        @test size(r["Steps/CellOffsets"]) == (1, nsnapshots(df))
        @test Set(keys(r["PointData"])) == Set(variables(df)) && isempty(keys(r["CellData"]))
        for k in 1:nsnapshots(df)
            o = read(r["Steps/PointDataOffsets/e"])[k]
            @test isequal(r["PointData/e"][o+1:o+np], snapshot(df, "e", k))
        end
    end
    # staggered components: one file per grid
    h5open(joinpath(dir, "struct2d_plasma_E_r.vtkhdf")) do h
        @test keys(h["VTKHDF/PointData"]) == ["E_r"]
    end
    # unstructured: cell data, selected steps
    outu = PlasimoOutput(DATA; prefix="ucc2d")
    p = savevtkhdf(dir, outu; files=["plasma_densities", "interior_potential"], steps=[2])
    @test basename.(p) == ["ucc2d_interior.vtkhdf", "ucc2d_plasma.vtkhdf"]
    h5open(p[2]) do h
        r = h["VTKHDF"]
        @test read(attributes(r["Steps"])["NSteps"]) == 1
        @test read(r["Steps/Values"]) == times(outu["plasma_densities"])[2:2]
        m = VTKMesh(grid(outu["plasma_densities"], "e"))
        @test isequal(read(r["CellData/e"]), snapshot(outu["plasma_densities"], "e", 2)[m.rows])
    end
    # name collisions get the quantity as prefix
    dfp = out["plasma_densities"]; ve = dfp.vars[findfirst(v -> v.name == "e", dfp.vars)]
    PLASIMO._savegroup(joinpath(dir, "c.vtkhdf"), grid(dfp, "e"), times(dfp), [(dfp, ve), (dfp, ve)], :)
    h5open(h -> @test(Set(keys(h["VTKHDF/PointData"])) == Set(["e", "densities_e"])), joinpath(dir, "c.vtkhdf"))
    # single file
    @test savevtkhdf(joinpath(dir, "v.vtkhdf"), out["em-region_potential"]) == joinpath(dir, "v.vtkhdf")
    @test_throws ErrorException savevtkhdf(joinpath(dir, "x.vtkhdf"), out["plasma_electric_field"])
    p3 = savevtkhdf(dir, PlasimoOutput(DATA; prefix="struct3d"); files=["em-region_potential"])
    h5open(only(p3)) do h
        @test haskey(h["VTKHDF/PointData"], "V")
    end
    @test !any(endswith(".part"), readdir(dir))
end

@testset "Makie extension" begin
    using Makie
    # redrawing must not pile up listeners on the controls
    let fig = plasimoview(PlasimoOutput(DATA; prefix="struct2d"))
        nl(o) = length(Makie.Observables.listeners(o))
        menus = filter(b -> b isa Makie.Menu, fig.content)
        ctrls = [first(filter(b -> b isa Makie.Slider, fig.content)).value;
                 [t.active for t in filter(b -> b isa Makie.Toggle, fig.content)]]
        n0 = nl.(ctrls)
        for r in 1:4, m in (menus[2], menus[end])       # field variable, history column
            m.i_selected[] = mod1(r + 1, length(m.options[]))
        end
        @test nl.(ctrls) == n0
    end
    for (p, f) in [("struct2d", "plasma_densities"), ("ucc2d", "plasma_densities"), ("struct1d", "plasma_densities"),
                   ("struct3d", "em-region_potential"), ("ucc2d", "plasma_electric_field_vector"),
                   ("struct2d", "plasma_electric_field")]
        out = PlasimoOutput(DATA; prefix=p)
        fig = plasimoview(out; file=f)
        @test fig isa Figure
        menus = filter(b -> b isa Makie.Menu, fig.content)
        toggles = filter(b -> b isa Makie.Toggle, fig.content)
        slider = first(filter(b -> b isa Makie.Slider, fig.content))
        axs = filter(b -> b isa Axis, fig.content)
        @test length(axs) == 2                  # field + history
        ax, hax = axs
        @test length(ax.scene.plots) >= 1
        for t in toggles
            t.active[] = true
        end
        set_close_to!(slider, 1)
        # switch file and variable
        filemenu, varmenu = menus[1], menus[2]
        filemenu.i_selected[] = findfirst(!=(f), keys(out))
        @test length(ax.scene.plots) >= 1
        varmenu.i_selected[] = length(varmenu.options[])
        @test length(ax.scene.plots) >= 1
        if out.dim == 3
            menus[3].i_selected[] = 1          # slice normal to the first axis
            @test length(ax.scene.plots) >= 1
        end
        # history panel: every table, every column, log y is on (toggled above)
        histmenu, colmenu = menus[end-1], menus[end]
        @test histmenu.options[] == histories(out)
        for i in eachindex(histmenu.options[])
            histmenu.i_selected[] = i
            @test length(hax.scene.plots) >= 2        # lines + time marker
            colmenu.i_selected[] = length(colmenu.options[])
            @test length(hax.scene.plots) == 2
        end
        # clicking in the history jumps to the nearest snapshot
        df = out[filemenu.selection[]]
        tlast = times(df)[end]
        ev = Makie.MouseEvent(Makie.MouseEventTypes.leftclick, 0.0, Point2(tlast, 0.0), Point2f(0, 0),
                              0.0, Point2(tlast, 0.0), Point2f(0, 0))
        hax.interactions[:jump_to_snapshot][2](ev, hax)
        @test slider.value[] == nsnapshots(df)
        reload = only(filter(b -> b isa Makie.Button, fig.content))
        reload.clicks[] += 1
        @test length(hax.scene.plots) == 2
    end
    @test count(b -> b isa Axis, plasimoview(PlasimoOutput(DATA; prefix="struct2d"); history=false).content) == 1

    # mesh overlay geometry
    ext = Base.get_extension(PLASIMO, :PLASIMOMakieExt)
    O = Bool[1 1; 1 0]                                   # three cells of a 2×2 grid
    segs = ext._gridlines([0.0, 1.0], [0.0, 1.0], O)
    @test length(segs) ÷ 2 == 10                         # 10 unique cell edges
    @test ext._edges([0.0, 1.0, 3.0]) == [-0.5, 0.5, 2.0, 4.0]
    gu = grid(PlasimoOutput(DATA; prefix="ucc2d")["interior_potential"])
    ncells = count(==(:cell), gu.location)
    nedges = length(ext._celledges(gu)) ÷ 2
    @test ncells < nedges < 3 * ncells                   # shared edges counted once
    for (p, f, kw) in [("struct2d", "plasma_densities", (;)), ("ucc2d", "plasma_densities", (;)),
                       ("struct1d", "plasma_densities", (;)), ("struct3d", "em-region_potential", (; slice=(3, 2)))]
        fig = Figure(); ax = Axis(fig[1, 1])
        vis = Observable(false)
        plasimoplot!(ax, PlasimoOutput(DATA; prefix=p)[f, first(variables(PlasimoOutput(DATA; prefix=p)[f]))], 1;
                     showmesh=vis, kw...)
        overlay = ax.scene.plots[end]
        @test overlay isa Union{LineSegments,Scatter} && !overlay.visible[]
        vis[] = true
        @test overlay.visible[]
    end

    # min/max decimation keeps the extremes
    x = collect(1.0:100_000.0); y = sin.(x ./ 1000); y[54_321] = 10.0; y[7] = -5.0
    xd, yd = ext._decimate(x, y, 1000)
    @test length(xd) <= 2000 && issorted(xd)
    @test maximum(yd) == 10.0 && minimum(yd) == -5.0
    @test ext._decimate(x[1:10], y[1:10], 1000) == (x[1:10], y[1:10])
    # plotting API
    out = PlasimoOutput(DATA; prefix="ucc2d")
    fig = Figure(); ax = Axis(fig[1, 1])
    k = Observable(1)
    pl = plasimoplot!(ax, out["plasma_densities", "e"], k; log=true, smooth=true)
    @test pl isa Makie.Mesh
    k[] = 2
    out3 = PlasimoOutput(DATA; prefix="struct3d")
    @test_throws ErrorException plasimoplot!(Axis(fig[1, 2]), out3["em-region_potential", "V"], 1)
    @test plasimoplot!(Axis(fig[1, 2]), out3["em-region_potential", "V"], 1; slice=(3, 2)) isa Heatmap
end

end
