# Time histories: whitespace tables (`*_history_*.dat`, `*_times.dat`) and the
# key/value blocks of `*_status_history.dat`. Both are read incrementally, so
# `refresh!` on a growing file only parses the new part. The last status block
# cannot be told from one still being written (blocks hold blank lines), so
# its row is provisional: the next `refresh!` reads that block again.

"""
    HistoryTable

A time history: column `names`, `units` and `columns` (one vector per
column). `tbl["e"]` returns a column, `timecolumn(tbl)` the name of the time
column, `nrows(tbl)` the number of rows, `Matrix(tbl)` all data. `refresh!`
appends rows written since the last read.
"""
mutable struct HistoryTable
    path::String
    kind::Symbol                     # :table or :status
    names::Vector{String}
    units::Vector{String}
    columns::Vector{Vector{Float64}}
    scanned::Int                     # bytes parsed for good
    seen::Int                        # file size at the last refresh!
    provisional::Bool                # the last row is from the last (maybe unfinished) status block
    tail::Vector{UInt8}              # the last bytes before `scanned`, to notice a rewritten file
end

HistoryTable(path, kind, names, units, columns) = HistoryTable(path, kind, names, units, columns, 0, 0, false, UInt8[])

Base.getindex(t::HistoryTable, name::AbstractString) = t.columns[_col(t, name)]
Base.keys(t::HistoryTable) = t.names
Base.haskey(t::HistoryTable, name::AbstractString) = name in t.names
Base.Matrix(t::HistoryTable) = reduce(hcat, t.columns; init=zeros(nrows(t), 0))

"""
    nrows(tbl::HistoryTable)
"""
nrows(t::HistoryTable) = isempty(t.columns) ? 0 : length(t.columns[1])

"""
    unit(tbl::HistoryTable, name) -> String
"""
unit(t::HistoryTable, name::AbstractString) = t.units[_col(t, name)]

"""
    timecolumn(tbl::HistoryTable) -> String

Name of the time column: `"t"` or `"time"` if present, else the first column
(`""` for a table that has no columns yet).
"""
function timecolumn(t::HistoryTable)
    for n in ("t", "time")
        n in t.names && return n
    end
    return isempty(t.names) ? "" : t.names[1]
end

function _col(t::HistoryTable, name)
    i = findfirst(==(name), t.names)
    i === nothing && throw(KeyError("$name (columns: $(join(t.names, ", ")))"))
    return i
end

Base.show(io::IO, t::HistoryTable) =
    print(io, "HistoryTable(", basename(t.path), ", ", nrows(t), " rows: ", join(t.names, ", "), ")")

"""
    readhistory(path) -> HistoryTable

Read a history table. Column names come from `#   - column k: 'label' [unit]
[component c]` lines, else a `#legend` line, else `col1`, `col2` and so on.
`*_status_history.dat` files (blocks of `name = value unit` lines per output
time) are read with [`readstatushistory`](@ref).
"""
function readhistory(path::AbstractString)
    endswith(path, "status_history.dat") && return readstatushistory(path)
    t = HistoryTable(String(path), :table, String[], String[], Vector{Float64}[])
    refresh!(t)
    return t
end

"""
    readstatushistory(path) -> HistoryTable

Read `*_status_history.dat`: one row per `# time = t` block, one column per
numeric `name = value unit` or `name[unit] : value` line (e.g. `V(Powered)`,
`I(Powered)`, `P`, `n e`, `dt_max e`). The first column is `t`.
"""
function readstatushistory(path::AbstractString)
    t = HistoryTable(String(path), :status, ["t"], ["s"], [Float64[]])
    refresh!(t)
    return t
end

"""
    refresh!(tbl::HistoryTable) -> Int

Append rows written since the last read; returns the number of new rows. A
file that was rewritten (the run was started again) is read anew.
"""
function refresh!(t::HistoryTable)
    bytes = _mmap(t.path)
    if !_sametail(t, bytes)                      # rewritten (run started again): read anew
        foreach(empty!, t.columns)
        t.scanned = 0; t.provisional = false; empty!(t.tail)
    elseif length(bytes) == t.seen
        return 0
    end
    t.seen = length(bytes)
    n0 = nrows(t)
    t.kind == :status ? _parse_status!(t, bytes) : _parse_table!(t, bytes)
    lo = max(t.scanned - 63, 1)
    t.tail = bytes[lo:t.scanned]
    return nrows(t) - n0
end

# Does the file still end its parsed part with the bytes seen there before?
function _sametail(t::HistoryTable, bytes)
    length(bytes) >= t.scanned || return false
    n = length(t.tail)
    return view(bytes, t.scanned-n+1:t.scanned) == t.tail
end

const HIST_COLUMN = r"^#\s*-\s*column (\d+):\s*'([^']*)'\s*(?:\[([^\]]*)\])?\s*(?:\[(?:field name|component)\s+([^\]]*)\])?"

function _parse_table!(t::HistoryTable, bytes)
    stop = findlast(==(UInt8('\n')), bytes)      # complete lines only
    (stop === nothing || stop <= t.scanned) && return
    if nrows(t) == 0                             # no row yet: the header may have been cut off, read it again
        t.scanned = 0
        t.names = String[]; t.units = String[]; t.columns = Vector{Float64}[]
    end
    names = Dict{Int,String}(); units = Dict{Int,String}()
    legend = String[]; legunits = String[]
    vals = Float64[]
    skipped = 0
    for line in eachsplit(String(bytes[t.scanned+1:stop]), '\n')
        l = strip(line)
        isempty(l) && continue
        if startswith(l, '#')
            isempty(t.names) || continue
            if (m = match(HIST_COLUMN, l)) !== nothing
                k = parse(Int, m[1])
                names[k] = something(m[4], m[2]); units[k] = something(m[3], "")
            elseif startswith(l, "#legend")
                legend = [strip(s, '"') for s in split(l)[2:end]]
            elseif startswith(l, "#units")
                legunits = split(l)[2:end]
            end
            continue
        end
        empty!(vals)
        for tok in eachsplit(l)
            push!(vals, _parsefloat(tok))
        end
        if isempty(t.names)
            nc = max(length(vals), maximum(keys(names); init=0), length(legend))
            t.names = [haskey(names, k) ? names[k] : k <= length(legend) ? legend[k] : "col$k" for k in 1:nc]
            t.units = [haskey(units, k) ? units[k] : k <= length(legunits) ? String(legunits[k]) : "" for k in 1:nc]
            t.columns = [Float64[] for _ in 1:nc]
        end
        length(vals) == length(t.columns) || (skipped += 1; continue)
        for (c, v) in zip(t.columns, vals)
            push!(c, v)
        end
    end
    if isempty(t.names) && !isempty(names)       # header only, no rows yet
        nc = maximum(keys(names))
        t.names = [get(names, k, "col$k") for k in 1:nc]
        t.units = [get(units, k, "") for k in 1:nc]
        t.columns = [Float64[] for _ in 1:nc]
    end
    skipped > 0 && @warn "$(t.path): skipped $skipped rows that do not have $(length(t.columns)) columns"
    t.scanned = stop
end

const STATUS_LINE = r"^(.+?)\s*(?:\[([^\]]+)\])?\s*[:=]\s*(\S+)\s*(.*)$"

function _parse_status!(t::HistoryTable, bytes)
    if t.provisional                             # read the last block again
        foreach(pop!, t.columns)
        t.provisional = false
    end
    offs, ts = _scan_times(bytes, t.scanned)
    isempty(offs) && return
    for (j, (o, time)) in enumerate(zip(offs, ts))
        last = j == length(offs)
        stop = last ? length(bytes) : offs[j+1]
        # the last block may be complete once it ends with a blank line
        last && !(length(bytes) >= 2 && bytes[end] == UInt8('\n') && bytes[end-1] == UInt8('\n')) && break
        n = nrows(t)
        push!(t.columns[1], time)
        for line in eachsplit(String(bytes[o+1:stop]), '\n')
            l = strip(line)
            (isempty(l) || startswith(l, '#')) && continue
            m = match(STATUS_LINE, l)
            m === nothing && continue
            v = tryparse(Float64, m[3])
            v === nothing && continue
            name = String(m[1])
            i = findfirst(==(name), t.names)
            if i === nothing
                push!(t.names, name); push!(t.units, something(m[2], String(m[4])))
                push!(t.columns, fill(NaN, n))
                i = length(t.names)
            end
            length(t.columns[i]) == n && push!(t.columns[i], v)
        end
        for c in t.columns                       # keys missing in this block
            length(c) == n && push!(c, NaN)
        end
        last ? (t.provisional = true) : (t.scanned = stop)
    end
end
