module PLASIMOMakieExt

using PLASIMO
using PLASIMO: FieldSeries, DataFile, PlasimoOutput, StructuredGrid, UnstructuredGrid, GmshMesh
using Makie
using Makie: GeometryBasics

const TriFace = GeometryBasics.TriangleFace{Int}

_obs(x::Observable) = x
_obs(x) = Observable(x)

_log10(x) = x > 0 ? log10(x) : NaN

function _range(v)
    lo, hi = Inf, -Inf
    for x in v
        isfinite(x) || continue
        lo = min(lo, x); hi = max(hi, x)
    end
    isfinite(lo) || return (0.0, 1.0)
    lo == hi && return (lo - max(abs(lo), 1.0) * 1e-3, hi + max(abs(hi), 1.0) * 1e-3)
    return (lo, hi)
end

"""
    slicepositions(grid, d) -> Vector{Float64}

Positions available for a slice normal to axis `d` of a 3D grid.
"""
slicepositions(g::StructuredGrid, d) = g.coords[d]
function slicepositions(g::UnstructuredGrid, d)
    v = view(g.points, d, :)
    lo, hi = extrema(v)
    return collect(range(lo, hi; length=101))
end

# Structured output mixes cell centres with boundary-face values: a face line
# (e.g. an electrode surface) is a grid line holding only a few points, and
# shows as a NaN stripe in a heatmap. For display, fill NaNs on such sparse
# lines from the neighbouring lines when both sides have data.
function _fillfacelines(A::AbstractMatrix)
    B = copy(A)
    for d in 1:2
        n = size(A, d)
        occ = [count(isfinite, selectdim(A, d, i)) for i in 1:n]
        for i in 2:n-1
            occ[i] < 0.5 * min(occ[i-1], occ[i+1]) || continue
            a = selectdim(B, d, i - 1); b = selectdim(B, d, i + 1); c = selectdim(B, d, i)
            for j in eachindex(c)
                if !isfinite(c[j]) && isfinite(a[j]) && isfinite(b[j])
                    c[j] = (a[j] + b[j]) / 2
                end
            end
        end
    end
    return B
end

# Corner splits of linear cells into triangles (2D cells only).
const SPLITS = Dict(3 => [(1, 2, 3)], 4 => [(1, 2, 3), (1, 3, 4)])

# Flat cells: every cell gets its own vertices, coloured by the cell value.
function _flatcells(g::UnstructuredGrid)
    m = g.mesh
    pos = Point2f[]; faces = TriFace[]; owner = Int[]
    for k in eachindex(g.location)
        g.location[k] == :cell || continue
        ns = m.elements[g.entity[k]]
        sp = get(SPLITS, length(ns), nothing)
        sp === nothing && continue
        base = length(pos)
        for n in ns
            push!(pos, Point2f(m.nodes[1, n], m.nodes[2, n])); push!(owner, k)
        end
        for (a, b, c) in sp
            push!(faces, TriFace(base + a, base + b, base + c))
        end
    end
    return pos, faces, owner
end

# Smooth: shared mesh nodes (only those used by cells), values interpolated to
# the nodes. Returns positions, faces and the mesh node index of each position.
function _nodecells(g::UnstructuredGrid)
    m = g.mesh
    used = Dict{Int,Int}(); nodes = Int[]
    faces = TriFace[]
    idx(n) = get!(() -> (push!(nodes, n); length(nodes)), used, n)
    for k in eachindex(g.location)
        g.location[k] == :cell || continue
        ns = m.elements[g.entity[k]]
        for (a, b, c) in get(SPLITS, length(ns), ())
            push!(faces, TriFace(idx(ns[a]), idx(ns[b]), idx(ns[c])))
        end
    end
    pos = [Point2f(m.nodes[1, n], m.nodes[2, n]) for n in nodes]
    return pos, faces, nodes
end

_hascells(g) = g isa UnstructuredGrid && g.mesh !== nothing && any(==(:cell), g.location)

const MESHSTYLE = (; color=(:gray25, 0.6), linewidth=0.5)

# Cell edges of a heatmap with cell centres c (as Makie draws irregular heatmaps).
function _edges(c)
    n = length(c)
    n == 1 && return [c[1] - 0.5, c[1] + 0.5]
    return [c[1] - (c[2] - c[1]) / 2; (c[1:end-1] .+ c[2:end]) ./ 2; c[end] + (c[end] - c[end-1]) / 2]
end

# Line segments outlining the occupied cells O (nx × ny) of a heatmap.
function _gridlines(x, y, O::AbstractMatrix{Bool})
    ex, ey = _edges(x), _edges(y)
    nx, ny = size(O)
    occ(i, j) = 1 <= i <= nx && 1 <= j <= ny && O[i, j]
    pts = Point2f[]
    for j in 1:ny, i in 1:nx+1          # left edge of cell (i, j)
        (occ(i - 1, j) || occ(i, j)) && push!(pts, Point2f(ex[i], ey[j]), Point2f(ex[i], ey[j+1]))
    end
    for i in 1:nx, j in 1:ny+1          # bottom edge of cell (i, j)
        (occ(i, j - 1) || occ(i, j)) && push!(pts, Point2f(ex[i], ey[j]), Point2f(ex[i+1], ey[j]))
    end
    return pts
end

# Occupancy as drawn: grid points plus the filled face lines.
_occupied(A::AbstractMatrix) = isfinite.(_fillfacelines(A))

# Line segments of the edges of the 2D mesh cells: those holding data, or all
# cells for data on faces.
function _celledges(g::UnstructuredGrid)
    m = g.mesh
    els = _hascells(g) ? g.entity[g.location .== :cell] : findall(==(2), m.eldim)
    E = Set{Tuple{Int,Int}}()
    for e in els
        ns = m.elements[e]
        for i in eachindex(ns)
            a, b = ns[i], ns[mod1(i + 1, length(ns))]
            push!(E, minmax(a, b))
        end
    end
    pts = Point2f[]
    for (a, b) in E
        push!(pts, Point2f(m.nodes[1, a], m.nodes[2, a]), Point2f(m.nodes[1, b], m.nodes[2, b]))
    end
    return pts
end

"""
    plasimoplot!(ax, fs::FieldSeries, k; log=false, smooth=false, showmesh=false, slice=nothing,
                 colorrange=automatic, colormap=:plasma, kwargs...)

`k`, `log`, `smooth`, `showmesh` may be `Observable`s. `showmesh` overlays the
mesh: cell edges (unstructured), outlines of the cells with data (structured),
grid points (1D). For 3D data, `slice = (d, i)` gives the axis `d` normal to
the slice plane and the index `i` (`Observable` allowed) into
`slicepositions(grid(fs), d)`. Extra keywords go to the Makie plot call.
"""
function PLASIMO.plasimoplot!(ax, fs::FieldSeries, k=lastindex(fs); showmesh=false, kwargs...)
    pl, overlay = _plotfield!(ax, fs, k; kwargs...)
    if showmesh isa Observable || showmesh
        overlay(_obs(showmesh))
    end
    return pl
end

# Returns the plot and a function that adds the mesh overlay with a `visible`
# observable.
function _plotfield!(ax, fs::FieldSeries, k=lastindex(fs); log=false, smooth=false, slice=nothing,
                     colorrange=Makie.automatic, colormap=:plasma, kwargs...)
    k = _obs(k); log = _obs(log)
    g = PLASIMO.grid(fs)
    vals = lift(k, log) do k, lg
        v = PLASIMO.snapshot(fs, k)
        lg ? _log10.(v) : v
    end
    N = ndims(g)
    cr = colorrange === Makie.automatic ? lift(_range, vals) : colorrange
    common = (; colormap, colorrange=cr, kwargs...)
    if N == 1
        x = g.coords[1]
        y = lift(v -> PLASIMO.toarray(g, v), vals)
        pl = lines!(ax, x, y; kwargs...)
        return pl, vis -> scatter!(ax, x, y; visible=vis, color=:gray25, markersize=5)
    elseif N == 2 && g isa StructuredGrid
        Z = lift(v -> _fillfacelines(PLASIMO.toarray(g, v)), vals)
        pl = heatmap!(ax, g.coords[1], g.coords[2], Z; nan_color=:transparent, common...)
        overlay = function (vis)
            O = _occupied(PLASIMO.toarray(g, ones(PLASIMO.npoints(g))))
            linesegments!(ax, _gridlines(g.coords[1], g.coords[2], O); visible=vis, MESHSTYLE...)
        end
        return pl, overlay
    elseif N == 2 && _hascells(g)
        if smooth isa Observable || smooth
            smooth = _obs(smooth)
            # Both variants are drawn; `smooth` toggles which is visible.
            pf, ff, owner = _flatcells(g)
            cf = lift(v -> Float32[v[o] for o in owner], vals)
            pf_plot = mesh!(ax, pf, ff; color=cf, shading=NoShading, nan_color=:transparent,
                            visible=lift(!, smooth), common...)
            pn, fn, nodes = _nodecells(g)
            cn = lift(v -> Float32.(PLASIMO.nodevalues(g, v)[nodes]), vals)
            mesh!(ax, pn, fn; color=cn, shading=NoShading, nan_color=:transparent, visible=smooth, common...)
            pl = pf_plot
        else
            pf, ff, owner = _flatcells(g)
            cf = lift(v -> Float32[v[o] for o in owner], vals)
            pl = mesh!(ax, pf, ff; color=cf, shading=NoShading, nan_color=:transparent, common...)
        end
        return pl, vis -> linesegments!(ax, _celledges(g); visible=vis, MESHSTYLE...)
    elseif N == 2
        pts = [Point2f(p[1], p[2]) for p in eachcol(PLASIMO.points(g))]
        pl = scatter!(ax, pts; color=vals, markersize=4, nan_color=:transparent, common...)
        overlay = g isa UnstructuredGrid && g.mesh !== nothing ?
                  (vis -> linesegments!(ax, _celledges(g); visible=vis, MESHSTYLE...)) : (vis -> nothing)
        return pl, overlay
    elseif N == 3
        slice === nothing && error("3D data: pass `slice = (axis, index)`")
        d, i = slice[1], _obs(slice[2])
        o = Tuple(setdiff(1:3, d))
        if g isa StructuredGrid
            Z = lift(vals, i) do v, i
                A = PLASIMO.toarray(g, v)
                _fillfacelines(collect(selectdim(A, d, clamp(i, 1, size(A, d)))))
            end
            pl = heatmap!(ax, g.coords[o[1]], g.coords[o[2]], Z; nan_color=:transparent, common...)
            overlay = function (vis)
                A = PLASIMO.toarray(g, ones(PLASIMO.npoints(g)))
                segs = lift(i) do i
                    _gridlines(g.coords[o[1]], g.coords[o[2]], _occupied(collect(selectdim(A, d, clamp(i, 1, size(A, d))))))
                end
                linesegments!(ax, segs; visible=vis, MESHSTYLE...)
            end
            return pl, overlay
        else
            sp = slicepositions(g, d)
            h = length(sp) > 1 ? (sp[2] - sp[1]) / 2 : Inf
            P = PLASIMO.points(g)
            sel = lift(i -> findall(p -> abs(p - sp[clamp(i, 1, end)]) <= h, view(P, d, :)), i)
            pts = lift(s -> [Point2f(P[o[1], j], P[o[2], j]) for j in s], sel)
            c = lift((v, s) -> v[s], vals, sel)
            return scatter!(ax, pts; color=c, markersize=4, common...), vis -> nothing
        end
    else
        error("cannot plot a $(N)D $(typeof(g))")
    end
end

# Min/max decimation for display: at most 2nmax points; each of nmax buckets
# keeps its smallest and largest value in time order, so spikes survive.
function _decimate(x::AbstractVector, y::AbstractVector, nmax::Int)
    n = length(x)
    n <= 2nmax && return (x, y)
    xs = Float64[]; ys = Float64[]
    edges = round.(Int, range(0, n; length=nmax + 1))
    for b in 1:nmax
        lo, hi = edges[b] + 1, edges[b+1]
        lo > hi && continue
        imin = imax = 0
        for i in lo:hi
            isfinite(y[i]) || continue
            (imin == 0 || y[i] < y[imin]) && (imin = i)
            (imax == 0 || y[i] > y[imax]) && (imax = i)
        end
        imin == 0 && continue
        for i in (imin <= imax ? (imin, imax) : (imax, imin))
            push!(xs, x[i]); push!(ys, y[i])
        end
    end
    return xs, ys
end

_histcols(t) = filter(!=(PLASIMO.timecolumn(t)), t.names)

# "all" for small tables; for the status table the electrode current.
function _defaultcol(t)
    cols = _histcols(t)
    length(cols) <= 10 && return "all"
    i = findfirst(c -> startswith(c, "I("), cols)
    return cols[something(i, 1)]
end

function _defaulthist(keys)
    for k in ("plasma_history_Current", "plasma_history_volume_averaged_Density", "status_history")
        k in keys && return k
    end
    return first(keys)
end

_label(df::DataFile, var, lg) = (u = PLASIMO.unit(df, var); s = isempty(u) ? var : "$var [$u]"; lg ? "log₁₀ $s" : s)
_axlabel(out, d) = (n = PLASIMO.axisnames(out)[d]; n == "φ" ? "φ [rad]" : "$n [m]")

function _tlabel(df, k)
    ts = PLASIMO.times(df)
    isempty(ts) && return "no snapshots"
    k = clamp(k, 1, length(ts))
    return "t = $(round(ts[k]; sigdigits=6)) s   ($k / $(length(ts)))"
end

PLASIMO.plasimoview(dir::AbstractString; prefix=nothing, mesh=nothing, kwargs...) =
    PLASIMO.plasimoview(PlasimoOutput(dir; prefix, mesh); kwargs...)

function PLASIMO.plasimoview(out::PlasimoOutput; file=nothing, variable=nothing, history=true,
                             size=nothing, colormap=:plasma)
    files = keys(out)
    isempty(files) && error("no field files in $(out.dir)")
    file = something(file, "plasma_densities" in files ? "plasma_densities" : first(files))
    df0 = out[file]
    variable = something(variable, first(PLASIMO.variables(df0)))
    N = out.dim
    hkeys = PLASIMO.histories(out)
    showhist = history && !isempty(hkeys)
    size = something(size, showhist ? (1100, 1000) : (1100, 750))

    fig = Figure(; size, figure_padding=(8, 8, 4, 8))
    ctrl = fig[1, 1:2] = GridLayout(; tellwidth=false, halign=:left)
    Label(ctrl[1, 1], "file")
    filemenu = Menu(ctrl[1, 2]; options=files, default=file, width=210)
    Label(ctrl[1, 3], "variable")
    varmenu = Menu(ctrl[1, 4]; options=PLASIMO.variables(df0), default=variable, width=120)
    logtog = Toggle(ctrl[1, 5]; active=false); Label(ctrl[1, 6], "log")
    locktog = Toggle(ctrl[1, 7]; active=false); Label(ctrl[1, 8], "lock range")
    smoothtog = Toggle(ctrl[1, 9]; active=false); Label(ctrl[1, 10], "smooth")
    meshtog = Toggle(ctrl[1, 11]; active=false); Label(ctrl[1, 12], "mesh")
    reload = Button(ctrl[1, 13]; label="reload")

    # 2D: equal scaling by extending the limits, so the axis fills its cell
    ax = Axis(N == 1 ? fig[2, 1:2] : fig[2, 1]; xlabel=_axlabel(out, 1), ylabel=N == 1 ? "" : _axlabel(out, 2),
              autolimitaspect=N == 1 ? nothing : 1)
    crange = Observable((0.0, 1.0))
    cblabel = Observable("")
    cb = N == 1 ? nothing : Colorbar(fig[2, 2]; limits=crange, colormap, label=cblabel)

    state = (file=Ref(file), var=Ref(variable))
    tl = fig[3, 1:2] = GridLayout()
    nt = max(PLASIMO.nsnapshots(df0), 1)
    tslider = Slider(tl[1, 1]; range=1:nt, startvalue=nt)
    k = tslider.value
    Label(tl[1, 2], lift(kk -> _tlabel(out[state.file[]], kk), k); width=260, halign=:left)

    # slice controls (3D)
    sliceaxis = Observable(N == 3 ? 3 : 0)
    sslider = nothing
    if N == 3
        sl = fig[4, 1:2] = GridLayout()
        Label(sl[1, 1], "slice normal")
        names = collect(PLASIMO.axisnames(out))
        amenu = Menu(sl[1, 2]; options=names, default=names[3], width=80)
        sslider = Slider(sl[1, 3]; range=1:2, startvalue=1)
        stext = lift(sslider.value, sliceaxis) do i, d
            pos = slicepositions(PLASIMO.grid(out[state.file[]], state.var[]), d)
            "$(names[d]) = $(round(pos[clamp(i, 1, end)]; sigdigits=4))"
        end
        Label(sl[1, 4], stext; width=200, halign=:left)
        on(amenu.selection) do s
            sliceaxis[] = findfirst(==(s), names)
        end
    end

    function update_range!()
        locktog.active[] && return
        df = out[state.file[]]
        kk = clamp(k[], 1, max(PLASIMO.nsnapshots(df), 1))
        v = PLASIMO.snapshot(df, state.var[], kk)
        if N == 3   # range of the visible slice
            g = PLASIMO.grid(df, state.var[])
            if g isa StructuredGrid
                A = PLASIMO.toarray(g, v)
                v = vec(selectdim(A, sliceaxis[], clamp(sslider.value[], 1, Base.size(A, sliceaxis[]))))
            end
        end
        crange[] = _range(logtog.active[] ? _log10.(v) : v)
    end

    # The plots of one redraw listen to copies of the controls, which are
    # disconnected at the next redraw (`empty!(ax)` does not remove listeners).
    links = Any[]
    follow(src) = (o = Observable(src[]); push!(links, on(x -> o[] = x, src)); o)
    unlink!(ls) = (foreach(off, ls); empty!(ls))

    function redraw!()
        df = out[state.file[]]
        var = state.var[]
        n = PLASIMO.nsnapshots(df)
        n == 0 && return
        k[] > n && set_close_to!(tslider, n)
        unlink!(links)
        empty!(ax)
        slice = nothing
        if N == 3
            d = sliceaxis[]
            pos = slicepositions(PLASIMO.grid(df, var), d)
            sslider.range[] = 1:length(pos)
            sslider.value[] > length(pos) && set_close_to!(sslider, length(pos))
            slice = (d, follow(sslider.value))
            o = setdiff(1:3, d)
            ax.xlabel = _axlabel(out, o[1]); ax.ylabel = _axlabel(out, o[2])
            # equal scaling only when both axes are lengths (not φ)
            ax.autolimitaspect = any(j -> PLASIMO.axisnames(out)[j] == "φ", o) ? nothing : 1
        end
        cblabel[] = _label(df, var, logtog.active[])
        update_range!()
        update_tnow!()
        fs = df[var]
        PLASIMO.plasimoplot!(ax, fs, follow(k); log=follow(logtog.active), smooth=follow(smoothtog.active), slice,
                             showmesh=follow(meshtog.active), colormap, colorrange=follow(crange))
        if N == 1
            ax.ylabel = cblabel[]
        end
        reset_limits!(ax)
    end

    if N == 3
        on(_ -> update_range!(), sslider.value)
        on(_ -> redraw!(), sliceaxis)
    end

    # history panel: a time history with a marker at the current snapshot;
    # clicking in it jumps to the nearest snapshot
    tnow = Observable(NaN)
    function update_tnow!()
        ts = PLASIMO.times(out[state.file[]])
        tnow[] = isempty(ts) ? NaN : ts[clamp(k[], 1, length(ts))]
    end
    redraw_hist! = () -> nothing
    if showhist
        hrow = N == 3 ? 5 : 4
        hc = fig[hrow, 1:2] = GridLayout(; tellwidth=false, halign=:left)
        hkey = _defaulthist(hkeys)
        Label(hc[1, 1], "history")
        histmenu = Menu(hc[1, 2]; options=hkeys, default=hkey, width=280)
        Label(hc[1, 3], "column")
        t0 = PLASIMO.history(out, hkey)
        colmenu = Menu(hc[1, 4]; options=["all"; _histcols(t0)], default=_defaultcol(t0), width=160)
        hlogtog = Toggle(hc[1, 5]; active=false); Label(hc[1, 6], "log y")
        hax = Axis(fig[hrow+1, 1:2]; xlabel="t [s]")
        rowsize!(fig.layout, hrow + 1, Relative(0.25))
        hstate = (key=Ref(hkey), col=Ref(_defaultcol(t0)), legend=Ref{Any}(nothing))

        hlinks = Any[]
        redraw_hist! = function ()
            unlink!(hlinks)
            empty!(hax)
            hstate.legend[] === nothing || (delete!(hstate.legend[]); hstate.legend[] = nothing)
            t = PLASIMO.history(out, hstate.key[])
            tc = PLASIMO.timecolumn(t)
            cols = hstate.col[] == "all" ? _histcols(t) : [hstate.col[]]
            lg = hlogtog.active[]
            anypos = false
            hax.yscale = identity
            for c in cols
                y = t[c]
                lg && (y = map(v -> v > 0 ? v : NaN, y))
                anypos |= any(isfinite, y)
                xd, yd = _decimate(t[tc], y, 4000)
                lines!(hax, xd, yd; label=c)
            end
            tmark = Observable(tnow[]); push!(hlinks, on(x -> tmark[] = x, tnow))
            vlines!(hax, tmark; color=:gray40, linestyle=:dash)
            us = unique(PLASIMO.unit(t, c) for c in cols)
            u = length(us) == 1 && !isempty(us[1]) ? " [$(us[1])]" : ""
            hax.ylabel = (length(cols) == 1 ? cols[1] : "") * u
            hax.xlabel = tc == "t" || tc == "time" ? "t [s]" : tc
            if length(cols) > 1
                hstate.legend[] = axislegend(hax; position=:rt, nbanks=cld(length(cols), 6), labelsize=11)
            end
            reset_limits!(hax)
            lg && anypos && (hax.yscale = log10)
        end

        on(histmenu.selection) do h
            (h === nothing || h == hstate.key[]) && return
            hstate.key[] = h
            t = PLASIMO.history(out, h)
            hstate.col[] = _defaultcol(t)
            colmenu.options[] = ["all"; _histcols(t)]
            colmenu.i_selected[] = findfirst(==(hstate.col[]), colmenu.options[])
            redraw_hist!()
        end
        on(colmenu.selection) do c
            (c === nothing || c == hstate.col[]) && return
            hstate.col[] = c
            redraw_hist!()
        end
        on(_ -> redraw_hist!(), hlogtog.active)
        register_interaction!(hax, :jump_to_snapshot) do event::MouseEvent, axis
            if event.type === MouseEventTypes.leftclick
                df = out[state.file[]]
                PLASIMO.nsnapshots(df) > 0 && set_close_to!(tslider, PLASIMO.timeindex(df, event.data[1]))
            end
        end
    end

    on(filemenu.selection) do f
        (f === nothing || f == state.file[]) && return
        state.file[] = f
        vs = PLASIMO.variables(out[f])
        state.var[] = state.var[] in vs ? state.var[] : first(vs)
        varmenu.options[] = vs
        varmenu.i_selected[] = findfirst(==(state.var[]), vs)
        nt = max(PLASIMO.nsnapshots(out[f]), 1)
        tslider.range[] = 1:nt
        redraw!()
    end
    on(varmenu.selection) do v
        (v === nothing || v == state.var[]) && return
        state.var[] = v
        redraw!()
    end
    on(k) do _
        update_range!()
        update_tnow!()
        N == 1 && !locktog.active[] && autolimits!(ax)
    end
    on(logtog.active) do lg
        cblabel[] = _label(out[state.file[]], state.var[], lg)
        N == 1 && (ax.ylabel = cblabel[])
        update_range!()
        N == 1 && autolimits!(ax)
    end
    on(locktog.active) do l
        l || update_range!()
    end
    # New snapshots (and files) of a running simulation. When the slider sits on
    # the last snapshot it follows the newest one.
    on(reload.clicks) do _
        try
            last = k[] == length(tslider.range[])
            PLASIMO.refresh!(out)
            fs = keys(out)
            if fs != filemenu.options[]
                filemenu.options[] = fs
                filemenu.i_selected[] = findfirst(==(state.file[]), fs)
            end
            nt = max(PLASIMO.nsnapshots(out[state.file[]]), 1)
            tslider.range[] = 1:nt
            last && set_close_to!(tslider, nt)
            notify(k)
            if showhist
                hk = PLASIMO.histories(out)
                hk != histmenu.options[] && (histmenu.options[] = hk;
                                             histmenu.i_selected[] = findfirst(==(hstate.key[]), hk))
                redraw_hist!()
            end
        catch e
            @warn "reload failed" exception = (e, catch_backtrace())
        end
    end

    redraw!()
    redraw_hist!()
    return fig
end

end
