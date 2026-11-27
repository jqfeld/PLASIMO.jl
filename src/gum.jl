# Reader, editor and writer for PLASIMO .gum/.gin input files.
#
# A gum file is a tree of entries. An entry is a line `Key value value ...`, or a
# block `Key value ... { ... }` (the `{` may also start the next line). Values
# may be double-quoted strings, which can span several lines. `#` outside a
# quoted string starts a comment that runs to the end of the line. Entries whose
# key starts with `_` are disabled by PLASIMO; they are kept in the tree, but
# lookups match keys exactly, so `node["Region"]` never returns a `_Region`.
#
# Comments are kept as entries with key `"#"` (`values[1]` is the text after
# `#`), so that a file read and written again keeps them; lookups skip them.

"""
    GumNode

One entry of a PLASIMO input file: `key`, the remaining tokens of the line as
`values`, and, for blocks, the `children` entries. The root returned by
[`readgum`](@ref) has key `""` and remembers the file in `source`.

Lookup takes a key or a `/`-separated path; a path segment is `Key` (the first
entry `Key`), `Key[k]` (the `k`-th) or `Key[Child=value]` (the first whose leaf
`Child` has that value):

```julia
m = readgum("model.gum")
m["MainIterConfig/Prefix"]                       # a GumNode
gumvalue(m, "MainIterConfig/Prefix")             # "needle"
m["EM/EMScheduleBlock/Potential[2]/V0"] = "10*V" # set a value (leaf created if missing)
m["Grid/Geometry/Region[Name=plasma]"]
get(m, "Stepper", nothing); haskey(m, "Grid/Geometry"); findall(m, "Region")
delete!(m, "InitViews"); disable!(m, "MatrixSolver"); enable!(m, "_MatrixSolver")
writegum("new.gum", m)
```
"""
mutable struct GumNode
    key::String
    values::Vector{String}
    children::Vector{GumNode}
    isblock::Bool
    source::String          # file the tree was read from (root only), or ""
end

GumNode(key, values, children, isblock) = GumNode(String(key), _tokens(values), children, isblock, "")
GumNode(key, values) = GumNode(key, values, GumNode[], false)

"""
    gumleaf(key, values...) -> GumNode
    gumblock(key, children...; values=()) -> GumNode

Build entries to insert with `setindex!`/`push!`: `gumleaf("Prefix", "run1")`,
`gumblock("MatrixSolver", gumleaf("Type", "SuperLUSolver"))`.
"""
gumleaf(key::AbstractString, values...) = GumNode(key, collect(values))

"""
    gumblock(key, children...; values=()) -> GumNode

A block entry `key values... { children... }`; see [`gumleaf`](@ref).
"""
gumblock(key::AbstractString, children::GumNode...; values=()) = GumNode(key, collect(values), collect(children), true)

_token(x::AbstractString) = String(x)
_token(x::Real) = string(x)
_token(x::Symbol) = string(x)
_token(x) = throw(ArgumentError("gum values must be strings or numbers, got $(typeof(x))"))
_tokens(v::Union{AbstractString,Real,Symbol}) = [_token(v)]
_tokens(v) = String[_token(x) for x in v]

iscomment(n::GumNode) = n.key == "#"

"""
    isdisabled(node) -> Bool

Whether the entry is disabled (key starts with `_`).
"""
isdisabled(n::GumNode) = startswith(n.key, '_')

Base.:(==)(a::GumNode, b::GumNode) =
    a.key == b.key && a.values == b.values && a.isblock == b.isblock && a.children == b.children
Base.hash(n::GumNode, h::UInt) = hash(n.children, hash(n.values, hash(n.key, hash(n.isblock, h))))

Base.show(io::IO, n::GumNode) =
    print(io, "GumNode(", repr(n.key), n.isblock ? " {$(count(!iscomment, n.children)) entries}" : " " * join(n.values, ' '), ")")

function Base.show(io::IO, ::MIME"text/plain", n::GumNode)
    if n.key == "" && n.isblock
        isempty(n.source) || println(io, "gum input ", n.source)
        foreach(c -> _printgum(io, c, 0, 3), n.children)
    else
        _printgum(io, n, 0, 3)
    end
end

function _printgum(io, n::GumNode, depth, maxdepth)
    iscomment(n) && return
    ind = "  "^depth
    if n.isblock
        println(io, ind, n.key, isempty(n.values) ? "" : " " * join(_quote.(n.values), ' '), " {")
        if depth < maxdepth
            for c in n.children
                _printgum(io, c, depth + 1, maxdepth)
            end
        else
            println(io, ind, "  ... ", count(!iscomment, n.children), " entries")
        end
        println(io, ind, "}")
    else
        println(io, ind, n.key, " ", join(_quote.(n.values), ' '))
    end
end

# Path segments: split at `/` outside brackets.
function _segments(path::AbstractString)
    segs = String[]; depth = 0; start = 1
    for (i, c) in pairs(path)
        c == '[' && (depth += 1)
        c == ']' && (depth -= 1)
        if c == '/' && depth == 0
            push!(segs, path[start:prevind(path, i)]); start = nextind(path, i)
        end
    end
    push!(segs, path[start:end])
    any(isempty, segs) && throw(ArgumentError("empty segment in gum path $(repr(path))"))
    return segs
end

# Index of the child matching one segment, or nothing.
function _findchild(n::GumNode, seg::AbstractString)
    m = match(r"^([^\[\]]+)(?:\[(.*)\])?$", seg)
    m === nothing && throw(ArgumentError("bad gum path segment $(repr(seg))"))
    key = m[1]; sel = m[2]
    if sel === nothing
        return findfirst(c -> c.key == key, n.children)
    elseif (k = tryparse(Int, sel)) !== nothing
        idx = findall(c -> c.key == key, n.children)
        return 1 <= k <= length(idx) ? idx[k] : nothing
    else
        eq = findfirst('=', sel)
        eq === nothing && throw(ArgumentError("bad selector [$sel] in $(repr(seg)): use [k] or [Child=value]"))
        ck = sel[1:prevind(sel, eq)]; cv = sel[nextind(sel, eq):end]
        return findfirst(c -> c.key == key && c.isblock && (l = get(c, ck, nothing)) !== nothing &&
                                  join(l.values, ' ') == cv, n.children)
    end
end

# (parent, index) of the entry at `path`; index is nothing if only the last segment is missing.
function _locate(n::GumNode, path::AbstractString)
    segs = _segments(path)
    p = n
    for (j, s) in enumerate(segs)
        i = _findchild(p, s)
        j == length(segs) && return p, i
        if i === nothing || !p.children[i].isblock
            throw(KeyError("$path (no block $(join(segs[1:j], '/')); entries: $(join(keys(p), ", ")))"))
        end
        p = p.children[i]
    end
end

function Base.get(n::GumNode, path::AbstractString, default)
    p, i = try
        _locate(n, path)
    catch e
        e isa KeyError ? (nothing, nothing) : rethrow()
    end
    return i === nothing ? default : p.children[i]
end

function Base.getindex(n::GumNode, path::AbstractString)
    p, i = _locate(n, path)
    i === nothing && throw(KeyError("$path (entries$(p === n ? "" : " of " * p.key): $(join(keys(p), ", ")))"))
    return p.children[i]
end

Base.haskey(n::GumNode, path::AbstractString) = get(n, path, nothing) !== nothing

"""
    findall(node, key) -> Vector{GumNode}

All direct children with key `key`.
"""
Base.findall(n::GumNode, key::AbstractString) = filter(c -> c.key == key, n.children)

"""
    keys(node) -> Vector{String}

Keys of the children (without comments), each once, in file order.
"""
Base.keys(n::GumNode) = unique(c.key for c in n.children if !iscomment(c))

"""
    node[path] = value

Set the values of the leaf at `path`: a string or number (one value), or a
tuple/vector (several values, e.g. `(0.5, 3)`). A missing leaf is appended to
its block. A `GumNode` value replaces the entry at `path` (or is appended);
its key is set to the last path segment's key.
"""
function Base.setindex!(n::GumNode, v, path::AbstractString)
    p, i = _locate(n, path)
    vals = _tokens(v)
    if i === nothing
        key = match(r"^([^\[\]]+)", _segments(path)[end])[1]
        occursin('[', _segments(path)[end]) && throw(KeyError("$path (no such entry to select)"))
        push!(p.children, GumNode(key, String[]))
        i = length(p.children)
    end
    c = p.children[i]
    c.isblock && throw(ArgumentError("$path is a block; assign a GumNode to replace it"))
    c.values = vals
    return v
end

function Base.setindex!(n::GumNode, v::GumNode, path::AbstractString)
    p, i = _locate(n, path)
    seg = _segments(path)[end]
    key = match(r"^([^\[\]]+)", seg)[1]
    new = deepcopy(v); new.key = key; new.source = ""
    i === nothing ? push!(p.children, new) : (p.children[i] = new)
    return v
end

"""
    push!(block::GumNode, entries::GumNode...)

Append entries to a block.
"""
function Base.push!(n::GumNode, cs::GumNode...)
    n.isblock || throw(ArgumentError("$(n.key) is not a block"))
    push!(n.children, cs...)
    return n
end

"""
    delete!(node, path)

Remove the entry at `path` (error if absent).
"""
function Base.delete!(n::GumNode, path::AbstractString)
    p, i = _locate(n, path)
    i === nothing && throw(KeyError(path))
    deleteat!(p.children, i)
    return n
end

"""
    disable!(node[, path]) / enable!(node[, path])

Disable an entry (prefix its key with `_`, as PLASIMO's convention) or
enable it again. With `path`, act on `node[path]`; `enable!` takes the path
of the disabled entry: `enable!(m, "_MatrixSolver")`. Take entries out
first when switching between alternatives with the same key:

```julia
a, b = m["MatrixSolver"], m["_MatrixSolver"]; disable!(a); enable!(b)
```
"""
disable!(n::GumNode) = (isdisabled(n) || (n.key = "_" * n.key); n)

"""
    enable!(node[, path])

Enable a disabled entry (remove the leading `_` of its key); see [`disable!`](@ref).
"""
enable!(n::GumNode) = (isdisabled(n) && (n.key = n.key[2:end]); n)
disable!(n::GumNode, path::AbstractString) = (disable!(n[path]); n)
enable!(n::GumNode, path::AbstractString) = (enable!(n[path]); n)

"""
    gumvalue(node, path[, default])

Value string (tokens joined by a space) of the leaf at `path` in `node`.
"""
function gumvalue(n::GumNode, path::AbstractString, default)
    c = get(n, path, nothing)
    c === nothing && return default
    return join(c.values, ' ')
end
function gumvalue(n::GumNode, path::AbstractString)
    v = gumvalue(n, path, nothing)
    v === nothing && throw(KeyError(path))
    return v
end

# Returns a vector of lines, each a vector of tokens. A quoted string is one
# token (quotes removed) and may contain newlines; the line continues after it.
# A comment is returned as a line `["#", text]` after the tokens of its line;
# `isquoted` tells for each token whether it was quoted (so `"{"` is a value).
function _gumlines(s::AbstractString)
    lines = Vector{Vector{String}}()
    quoted = Vector{BitVector}()
    cur = String[]; curq = BitVector()
    buf = IOBuffer()
    inquote = false; incomment = false
    havetok = false
    flush_tok!() = (havetok && (push!(cur, String(take!(buf))); push!(curq, false)); havetok = false)
    endline!() = (isempty(cur) || (push!(lines, cur); push!(quoted, curq)); cur = String[]; curq = BitVector())
    for c in s
        if incomment
            if c == '\n'
                incomment = false
                endline!()
                push!(lines, ["#", rstrip(String(take!(buf)), '\r')]); push!(quoted, BitVector([false, true]))
            else
                write(buf, c)
            end
        elseif inquote
            if c == '"'
                inquote = false
                push!(cur, String(take!(buf))); push!(curq, true)
                havetok = false
            else
                write(buf, c)
            end
        elseif c == '"'
            flush_tok!()
            inquote = true
        elseif c == '#'
            flush_tok!()
            incomment = true
        elseif c == '\n'
            flush_tok!()
            endline!()
        elseif isspace(c)
            flush_tok!()
        elseif c == '{' || c == '}'
            flush_tok!()
            push!(cur, string(c)); push!(curq, false)
        else
            write(buf, c)
            havetok = true
        end
    end
    inquote && error("gum: unterminated quoted string")
    if incomment
        endline!()
        push!(lines, ["#", String(take!(buf))]); push!(quoted, BitVector([false, true]))
    else
        flush_tok!()
        endline!()
    end
    return lines, quoted
end

"""
    parsegum(str) -> GumNode

Parse gum text. The result is a root block with key `""`.
"""
function parsegum(s::AbstractString)
    root = GumNode("", String[], GumNode[], true)
    stack = [root]
    lines, quoted = _gumlines(s)
    brace(toks, q, j) = !q[j] && (toks[j] == "{" || toks[j] == "}")
    for (toks, q) in zip(lines, quoted)
        if toks[1] == "#" && length(q) == 2 && q[2] && !q[1]
            push!(stack[end].children, GumNode("#", [toks[2]]))
            continue
        end
        i = 1
        while i <= length(toks)
            # split a line at braces: `Key v {`, `}`, `Key { Leaf v }` ...
            j = i
            while j <= length(toks) && !brace(toks, q, j)
                j += 1
            end
            if j > length(toks)               # plain leaf
                push!(stack[end].children, GumNode(toks[i], toks[i+1:end]))
                break
            elseif toks[j] == "{"
                if i == j                     # `{` on its own line: the previous leaf is the block key
                    ch = stack[end].children
                    k = findlast(c -> !iscomment(c), ch)
                    (k === nothing || ch[k].isblock) && error("gum: '{' without a key")
                    node = ch[k]; node.isblock = true
                else
                    node = GumNode(toks[i], toks[i+1:j-1], GumNode[], true)
                    push!(stack[end].children, node)
                end
                push!(stack, node)
            else # "}"
                if j > i
                    push!(stack[end].children, GumNode(toks[i], toks[i+1:j-1]))
                end
                length(stack) == 1 && error("gum: unbalanced '}'")
                pop!(stack)
            end
            i = j + 1
        end
    end
    length(stack) == 1 || error("gum: $(length(stack) - 1) unclosed block(s)")
    return root
end

"""
    readgum(path; includes=false, vars=Dict()) -> GumNode

Read a PLASIMO .gum or .gin file. The root stores the absolute `path` in
`node.source`; [`runplasimo`](@ref) resolves relative includes against it.

With `includes=true`, `Include file [Name]` entries are replaced by the
file's entries, wrapped in a block `Name` if given, as PLASIMO does when it
reads the model: paths relative to the including file, `\$(VAR)` expanded
(see [`expandvars`](@ref)), comments of included files dropped, and each
inclusion marked by a comment `# included from file '...':`. The result is the
model PLASIMO echoes as `<prefix>_inputfile.gum`.
"""
function readgum(path::AbstractString; includes::Bool=false, vars::AbstractDict=Dict{String,String}())
    n = parsegum(read(path, String))
    n.source = abspath(path)
    includes && _expandincludes!(n, dirname(n.source), vars, String[n.source])
    return n
end

function _expandincludes!(n::GumNode, dir, vars, stack)
    out = GumNode[]
    for c in n.children
        if c.key == "Include" && !c.isblock && 1 <= length(c.values) <= 2
            p = expandvars(c.values[1]; vars)
            isabspath(p) || (p = joinpath(dir, p))
            p = normpath(p)
            p in stack && error("gum: recursive Include of $p")
            isfile(p) || error("gum: Include file $p not found (from $(stack[end]))")
            sub = parsegum(read(p, String))
            _dropcomments!(sub)
            _expandincludes!(sub, dirname(p), vars, [stack; p])
            push!(out, GumNode("#", [" included from file '$(c.values[1])':"]))
            length(c.values) == 2 ? push!(out, GumNode(c.values[2], String[], sub.children, true)) :
                                    append!(out, sub.children)
        else
            c.isblock && _expandincludes!(c, dir, vars, stack)
            push!(out, c)
        end
    end
    n.children = out
    return n
end

function _dropcomments!(n::GumNode)
    filter!(!iscomment, n.children)
    foreach(c -> c.isblock && _dropcomments!(c), n.children)
    return n
end

# Quote a value when it would not survive as a bare token.
function _quote(s::AbstractString)
    needs = isempty(s) || any(c -> isspace(c) || c in "{}#\"", s)
    needs || return String(s)
    occursin('"', s) && throw(ArgumentError("gum value $(repr(s)) contains a double quote and cannot be written"))
    return "\"" * s * "\""
end

"""
    writegum(path_or_io, node)

Write `node` as gum text, laid out like PLASIMO's own `<prefix>_inputfile.gum`
(tab-separated, tab-indented blocks; values quoted only where needed). A root
node (key `""`) writes its children.
"""
function writegum(io::IO, n::GumNode)
    if n.key == "" && n.isblock
        foreach(c -> _writegum(io, c, 0), n.children)
    else
        _writegum(io, n, 0)
    end
    return nothing
end
writegum(path::AbstractString, n::GumNode) = (open(io -> writegum(io, n), path, "w"); path)

function _writegum(io, n::GumNode, depth)
    ind = "\t"^depth
    if iscomment(n)
        println(io, ind, "#", n.values[1])
    elseif n.isblock
        println(io, ind, join([_quote(n.key); _quote.(n.values); "{"], '\t'))
        foreach(c -> _writegum(io, c, depth + 1), n.children)
        println(io, ind, "}")
    else
        println(io, ind, join([_quote(n.key); _quote.(n.values)], '\t'))
    end
end

"""
    gumstring(node) -> String

The gum text of `node` (see [`writegum`](@ref)).
"""
gumstring(n::GumNode) = sprint(writegum, n)

"""
    plasimo_dir()

PLASIMO installation directory: `ENV["PLASIMO_DIR"]`, else the parent of the
directory holding `plasimo.sh` on the `PATH`, else `/opt/PLASIMO`.
"""
function plasimo_dir()
    d = get(ENV, "PLASIMO_DIR", "")
    isempty(d) || return d
    exe = Sys.which("plasimo.sh")
    exe === nothing || return dirname(dirname(realpath(exe)))
    return "/opt/PLASIMO"
end

"""
    expandvars(str; vars=Dict())

Expand `\$(NAME)` like PLASIMO does: from `vars`, then `ENV`;
`PLASIMO_DIR` and `PLASIMO_INPUTDATA_DIR` default to [`plasimo_dir()`](@ref)
(as `run_plasimo_app.sh` sets them). Unknown variables are left unexpanded.
"""
function expandvars(s::AbstractString; vars::AbstractDict=Dict{String,String}())
    replace(s, r"\$\(([A-Za-z_][A-Za-z0-9_]*)\)" => function (m)
        name = m[3:end-1]
        haskey(vars, name) && return vars[name]
        haskey(ENV, name) && return ENV[name]
        name in ("PLASIMO_INPUTDATA_DIR", "PLASIMO_DIR") && return plasimo_dir()
        return m
    end)
end
