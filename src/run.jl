# Running PLASIMO on a (modified) model.
#
# The `plasimo` executable is started directly, in the environment that
# `run_plasimo_app.sh` would set up: the PLASIMO_* variables of the calling
# process are used as they are, and only filled in when unset.

"""
    plasimo_env(; outputdir=nothing, env=Dict()) -> Dict{String,String}

Environment for a PLASIMO run: `ENV` with the entries of `env`, then
`PLASIMO_DIR`, `PLASIMO_INPUTDATA_DIR`, `PLASIMO_OUTPUT_DIR` and
`PLASIMO_CONFIG` filled in as `run_plasimo_app.sh` does when they are unset,
the PLASIMO libraries added to `LD_LIBRARY_PATH` if missing, and
`PLASIMO_OUTPUT_DIR = abspath(outputdir)` if given. A `PLASIMO_DIR` in `env`
also sets the values derived from it.
"""
function plasimo_env(; outputdir=nothing, env::AbstractDict=Dict{String,String}())
    e = Dict{String,String}(ENV)
    for (k, v) in env
        e[String(k)] = string(v)
    end
    dir = get!(plasimo_dir, e, "PLASIMO_DIR")
    get!(e, "PLASIMO_INPUTDATA_DIR", dir)
    get!(e, "PLASIMO_OUTPUT_DIR", dir)
    get!(e, "PLASIMO_CONFIG", joinpath(dir, "config", "runtimecnf.local"))
    get!(e, "OPENBLAS_NUM_THREADS", "1")
    lib = isdir(joinpath(dir, "lib64")) ? joinpath(dir, "lib64") : joinpath(dir, "lib")
    ld = get(e, "LD_LIBRARY_PATH", "")
    if !(normpath(lib) in normpath.(filter(!isempty, split(ld, ':'))))
        e["LD_LIBRARY_PATH"] = isempty(ld) ? lib : lib * ":" * ld
    end
    outputdir === nothing || (e["PLASIMO_OUTPUT_DIR"] = abspath(outputdir))
    return e
end

"""
    plasimo_exe(dir=plasimo_dir()) -> String

The `plasimo` executable: `<dir>/bin/plasimo`, else `plasimo` on the `PATH`.
"""
function plasimo_exe(dir::AbstractString=plasimo_dir())
    p = joinpath(dir, "bin", "plasimo")
    isfile(p) && return p
    q = Sys.which("plasimo")
    q === nothing && error("plasimo executable not found (looked for $p and on the PATH); set PLASIMO_DIR")
    return q
end

# Block holding the output `Directory` and `Prefix` (MainIterConfig, Output,
# DataFiles, ... depending on the model); disabled blocks are skipped.
function _outputblock(m::GumNode)
    for c in m.children
        (c.isblock && !isdisabled(c)) || continue
        haskey(c, "Prefix") && haskey(c, "Directory") && return c
        b = _outputblock(c)
        b === nothing || return b
    end
    return nothing
end

"""
    PlasimoRun

A PLASIMO run started by [`runplasimo`](@ref). Fields: `model` (the model as
run), `inputfile`, `datadir` (output directory), `prefix`, `logfile`, `cwd`,
`env` (the environment of the run), `process`. Use `wait(run)`, `success(run)`, `process_running(run)`,
`kill(run)`, `PlasimoOutput(run)`, `plasimoview(run)` and `readlog(run)`.
"""
struct PlasimoRun
    model::GumNode
    inputfile::String
    datadir::String
    prefix::String
    logfile::String
    cwd::String
    env::Dict{String,String}
    process::Base.Process
    echo::Union{Nothing,Task}
end

"""
    runplasimo(model::GumNode; kwargs...) -> PlasimoRun
    runplasimo(path::AbstractString; kwargs...)

Run PLASIMO on `model` (or the input file `path`). The model is written to
`<datadir>/<prefix>.gum` and run from `cwd`; the output goes where its
`Directory`/`Prefix` leaves (e.g. in `MainIterConfig`) say, and the console
output of PLASIMO to `<datadir>/<prefix>_plasimo.log`.

Keywords:
* `prefix`: set the output prefix (the model's `Prefix` leaf).
* `outputdir`: set `PLASIMO_OUTPUT_DIR` for this run (inputs usually write to
  `\$(PLASIMO_OUTPUT_DIR)/data/`); its `data/` directory is created.
* `env`: extra environment variables, e.g. values for `\$(NAME)` in the model.
* `cwd = pwd()`: working directory; relative file paths in the model (e.g.
  the mesh `File`) are relative to it, as with `plasimo.sh`. Relative
  `Include` paths are relative to the model's source file (made absolute when
  the model is written), a relative `Directory` to `PLASIMO_OUTPUT_DIR`.
* `wait = true`: wait for PLASIMO to finish and throw an error (with the end
  of the log) if it fails. With `wait = false`, return at once, e.g. to watch
  the run with `plasimoview(run)`.
* `echo = wait`: also print PLASIMO's console output.
* `loglevel`: PLASIMO's console log level, 0 (noisy) to 3 (quiet; 2 is the
  shipped default). PLASIMO 11 has no command-line option for it, so the
  runtime config (`PLASIMO_CONFIG`) is copied to `<datadir>/<prefix>_runtimecnf`
  with its `LogLevel` changed, and used for this run.
* `flags`: extra command-line flags (e.g. `["--abort-on-failure"]`).
* `exe`: the executable; default [`plasimo_exe`](@ref) of the run's `PLASIMO_DIR`.
"""
function runplasimo(model::GumNode; prefix=nothing, outputdir=nothing, env::AbstractDict=Dict{String,String}(),
                    cwd::AbstractString=pwd(), wait::Bool=true, echo::Bool=wait, flags=String[],
                    loglevel::Union{Nothing,Integer}=nothing, exe::Union{Nothing,AbstractString}=nothing)
    loglevel === nothing || 0 <= loglevel <= 4 || throw(ArgumentError("loglevel must be 0 to 4, got $loglevel"))
    m = deepcopy(model)
    cwd = abspath(cwd)
    blk = _outputblock(m)
    blk === nothing && error("the model has no block with `Directory` and `Prefix` leaves (e.g. MainIterConfig)")
    prefix === nothing || (blk["Prefix"] = String(prefix))
    pre = gumvalue(blk, "Prefix")
    isempty(pre) && error("empty Prefix")
    e = plasimo_env(; outputdir, env)
    exe === nothing && (exe = plasimo_exe(e["PLASIMO_DIR"]))
    datadir = expandvars(gumvalue(blk, "Directory"); vars=e)
    occursin("\$(", datadir) && error("Directory $(repr(datadir)) has unknown variables; pass them in `env`")
    # PLASIMO takes a relative Directory relative to PLASIMO_OUTPUT_DIR
    datadir = normpath(isabspath(datadir) ? datadir : joinpath(e["PLASIMO_OUTPUT_DIR"], datadir))
    mkpath(datadir)
    srcdir = isempty(model.source) ? cwd : dirname(model.source)
    _absincludes!(m, srcdir, e)
    m.source = joinpath(datadir, pre * ".gum")
    writegum(m.source, m)
    loglevel === nothing || (e["PLASIMO_CONFIG"] = _logconfig(e, loglevel, joinpath(datadir, pre * "_runtimecnf")))
    logfile = joinpath(datadir, pre * "_plasimo.log")
    cmd = Cmd(`$exe $flags $(m.source)`; dir=cwd, env=e)
    log = open(logfile, "w")
    if echo
        pipe = Pipe()
        proc = run(pipeline(cmd; stdout=pipe, stderr=pipe); wait=false)
        close(pipe.in)
        task = @async try
            for line in eachline(pipe)
                println(log, line); flush(log)
                println(stdout, line)
            end
        finally
            close(log)
        end
    else
        proc = run(pipeline(cmd; stdout=log, stderr=log); wait=false)
        close(log)
        task = nothing
    end
    r = PlasimoRun(m, m.source, datadir, pre, logfile, cwd, e, proc, task)
    wait && Base.wait(r)
    wait && !success(r) && error("PLASIMO failed (exit code $(proc.exitcode)); end of $(logfile):\n" * join(last(readlog(r), 15), '\n'))
    return r
end

runplasimo(path::AbstractString; kwargs...) = runplasimo(readgum(path); kwargs...)

# Copy of the runtime config with another LogLevel.
function _logconfig(env, level, path)
    src = env["PLASIMO_CONFIG"]
    isabspath(src) || (src = joinpath(env["PLASIMO_DIR"], "config", src))
    isfile(src) || error("runtime config $(env["PLASIMO_CONFIG"]) not found; cannot set the log level")
    cfg = readgum(src)
    cfg["LogLevel"] = level
    _absincludes!(cfg, dirname(src), env)
    writegum(path, cfg)
    return path
end

# Make relative `Include` paths absolute (relative to `dir`).
function _absincludes!(n::GumNode, dir, env)
    for c in n.children
        if c.key == "Include" && !c.isblock && !isempty(c.values)
            p = c.values[1]
            if !startswith(p, "\$(") && !isabspath(expandvars(p; vars=env))
                c.values[1] = normpath(joinpath(dir, p))
            end
        elseif c.isblock
            _absincludes!(c, dir, env)
        end
    end
    return n
end

function Base.wait(r::PlasimoRun)
    wait(r.process)
    r.echo === nothing || wait(r.echo)
    return r
end
Base.success(r::PlasimoRun) = !process_running(r.process) && success(r.process)
Base.process_running(r::PlasimoRun) = process_running(r.process)
Base.process_exited(r::PlasimoRun) = process_exited(r.process)
Base.kill(r::PlasimoRun, signum::Integer=Base.SIGTERM) = kill(r.process, signum)

"""
    readlog(run::PlasimoRun) -> Vector{String}

PLASIMO's console output so far, as lines.
"""
readlog(r::PlasimoRun) = isfile(r.logfile) ? readlines(r.logfile) : String[]

"""
    PlasimoOutput(run::PlasimoRun; kwargs...)

The output of a run (also while it is running; see `refresh!`).
"""
function PlasimoOutput(r::PlasimoRun; mesh=nothing, kwargs...)
    if mesh === nothing             # a relative mesh path is relative to the run's cwd
        f = gumvalue(r.model, "Grid/File", nothing)
        if f !== nothing
            p = expandvars(f; vars=r.env)
            p = isabspath(p) ? p : joinpath(r.cwd, p)
            isfile(p) && (mesh = p)
        end
    end
    return PlasimoOutput(r.datadir; prefix=r.prefix, mesh, kwargs...)
end

plasimoview(r::PlasimoRun; kwargs...) = plasimoview(PlasimoOutput(r); kwargs...)

function Base.show(io::IO, r::PlasimoRun)
    st = process_running(r.process) ? "running" :
         success(r.process) ? "finished" : "failed (exit code $(r.process.exitcode))"
    print(io, "PlasimoRun(", repr(r.prefix), ", ", st, ", ", r.datadir, ")")
end
