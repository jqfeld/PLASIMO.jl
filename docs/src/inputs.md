# Input files

PLASIMO models are trees of entries. An entry is a leaf (`Key value value ...`)
or a block (`Key { ... }`). [`readgum`](@ref) reads such a file into a tree of
[`GumNode`](@ref)s. You can look things up in the tree, change it, and write it
back with [`writegum`](@ref).

The examples on this page use an input file from the package's test data.
PLASIMO wrote it as the copy of the `plasmaneedle` example that it puts next to
its output.

```@example gum
using PLASIMO
path = joinpath(pkgdir(PLASIMO), "test", "data", "struct2d_inputfile.gum")
m = readgum(path)
```

## Looking things up

Index a node with a key, or with a path of keys separated by `/`.
[`gumvalue`](@ref) returns the values of a leaf as one string:

```@example gum
m["MainIterConfig"]
```

```@example gum
gumvalue(m, "MainIterConfig/TimeSchedule/ScheduleBlock/BlockDuration")
```

A path segment can select one of several entries with the same key:

| segment | selects |
|:--|:--|
| `Key` | the first entry `Key` |
| `Key[k]` | the `k`-th entry `Key` |
| `Key[Child=value]` | the first block `Key` whose leaf `Child` has that value |

```@example gum
m["EM/EMScheduleBlock/Potential[Type=Capacitive]"]
```

```@example gum
gumvalue(m, "EM/EMScheduleBlock/Potential[2]/ApplyAt")
```

`get(m, path, default)`, `haskey(m, path)`, `keys(node)` (the keys of the
children) and `findall(node, key)` (all children with that key) work as usual.
Entries whose key starts with `_` are disabled in PLASIMO. Lookups match keys
exactly, so `"MatrixSolver"` never finds a `_MatrixSolver`:

```@example gum
keys(m)
```

## Changing a model

Assigning to a path sets a leaf. A string or number becomes one value; a
tuple or vector becomes several values. If the leaf doesn't exist yet, it is
appended to its block:

```@example gum
m["MainIterConfig/TimeSchedule/ScheduleBlock/BlockDuration"] = "1e-6*s"
m["EM/EMScheduleBlock/Potential[Type=Capacitive]/Amplitude"] = "400*V"
m["Grid/Geometry/Stretch[2]/Point"] = (0.02, 5)
m["EM/EMScheduleBlock/Potential[Type=Capacitive]"]
```

Assigning a [`GumNode`](@ref) replaces an entry, or adds it if it is missing.
[`gumleaf`](@ref) and [`gumblock`](@ref) build new entries:

```@example gum
m["MatrixSolver"] = gumblock("MatrixSolver", gumleaf("Type", "SuperLUSolver"))
m["MatrixSolver"]
```

`push!(block, entries...)` appends entries to a block, and `delete!(m, path)`
removes one. [`disable!`](@ref) and [`enable!`](@ref) switch an entry off and
on the PLASIMO way, by adding or removing the leading `_`. To switch between
two alternatives with the same key, take both nodes out first:

```@example gum
a, b = m["MatrixSolver"], m["_MatrixSolver"]
disable!(a); enable!(b)
gumvalue(m, "MatrixSolver/Type"), gumvalue(m, "_MatrixSolver/Type")
```

For a parameter scan, copy the model with `deepcopy` before each change.

## Writing

[`writegum`](@ref) writes a tree to a file or stream, and [`gumstring`](@ref)
returns the text. The layout is the one PLASIMO uses for its own copy of the
input (`<prefix>_inputfile.gum`): tab-separated, with values quoted only where
needed. For a file that PLASIMO wrote, the result is the same byte for byte:

```@example gum
gumstring(readgum(path)) == read(path, String)
```

```@example gum
print(gumstring(m["MatrixSolver"]))
```

`#` comments are kept as entries with key `"#"`. They are written back, and
lookups skip them. Reading a written file gives the same tree again.

## Includes

`Include file [Name]` entries are not followed by default. With
`readgum(path; includes=true)`, they are replaced by the file's entries the way
PLASIMO does it:

* the entries are wrapped in a block `Name` if one is given;
* relative paths are relative to the including file;
* `$(VAR)` is expanded (see [`expandvars`](@ref));
* comments of the included file are dropped.

The result is the model that PLASIMO echoes as `<prefix>_inputfile.gum`.

## Variables

PLASIMO expands `$(NAME)` in values from the environment. [`expandvars`](@ref)
does the same, and [`plasimo_dir`](@ref) finds the PLASIMO installation:

```@example gum
expandvars("\$(PLASIMO_INPUTDATA_DIR)/input/mixture")
```
