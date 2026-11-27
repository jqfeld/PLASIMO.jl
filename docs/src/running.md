# Running PLASIMO

[`runplasimo`](@ref) runs PLASIMO on a model, given as a [`GumNode`](@ref) or
as the path of an input file:

```julia
using PLASIMO
m = readgum("plasmaneedle.gum")
m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "400*V"
run = runplasimo(m; prefix="needle_400V")     # waits; prints PLASIMO's output
out = PlasimoOutput(run)
```

The `plasimo` executable is started directly ([`plasimo_exe`](@ref)), in the
environment that `run_plasimo_app.sh` would set up ([`plasimo_env`](@ref)).
The `PLASIMO_*` variables of the Julia process are used as they are; only the
unset ones get that script's defaults.

The model is written to `<datadir>/<prefix>.gum`. Here `<datadir>` is the
output directory, given by the `Directory` leaf next to `Prefix` in the model,
e.g. in `MainIterConfig`. PLASIMO's console output goes to
`<datadir>/<prefix>_plasimo.log`.

## Options

* `prefix`: the output prefix. It sets the model's `Prefix` leaf.
* `outputdir`: `PLASIMO_OUTPUT_DIR` for this run. Most inputs write to
  `$(PLASIMO_OUTPUT_DIR)/data/`, so this keeps the runs of a scan apart. The
  data directory is created if it is missing.
* `env`: extra environment variables, e.g. values for `$(NAME)` used in the
  model.
* `cwd = pwd()`: the working directory.
* `wait = true`: wait until PLASIMO finishes. A failed run then throws an
  error that ends with the last lines of the log, e.g. PLASIMO's messages about
  input that does not conform to the specifications.
* `echo = wait`: also print PLASIMO's console output.
* `loglevel`: the console log level, from 0 (noisy) to 3 (quiet; 2 is the
  shipped default). PLASIMO 11 has no command-line option for this; it reads
  the `LogLevel` of its runtime configuration. So `runplasimo` copies the file
  `PLASIMO_CONFIG` points to, sets the new level, and uses the copy
  (`<datadir>/<prefix>_runtimecnf`) for this run.
* `flags`: extra command-line flags. PLASIMO 11.1 knows `--ignore` (run in
  spite of input-specification errors), `--abort-on-failure` and `--test`.

## Paths

PLASIMO resolves relative paths in three ways:

| path | relative to |
|:--|:--|
| `Include` files | the file that contains the `Include` |
| the output `Directory` | `PLASIMO_OUTPUT_DIR` |
| other files, e.g. a mesh `File` | the working directory (`cwd`) |

The model is written next to its output, not to where it came from. So
`runplasimo` turns relative `Include` paths into absolute ones. It resolves
them against the model's source file ([`readgum`](@ref) remembers it) or, for
a model built in memory, against `cwd`.

## Runs in the background

With `wait=false`, `runplasimo` returns a [`PlasimoRun`](@ref) right away:

```julia
run = runplasimo(m; prefix="long", wait=false)
process_running(run)      # true
readlog(run)[end-5:end]   # the latest console output
plasimoview(run)          # watch it; use *reload* for new snapshots
wait(run); success(run)
kill(run)                 # stop it early
```

A parameter scan, with the runs going in parallel:

```julia
base = readgum("model.gum")
runs = map([200, 300, 400]) do V
    m = deepcopy(base)
    m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "$(V)*V"
    runplasimo(m; prefix="V$V", outputdir="scan", wait=false)
end
foreach(wait, runs)
@assert all(success, runs)
outs = PlasimoOutput.(runs)
```
