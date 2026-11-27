# Viewer

[`plasimoview`](@ref) opens an interactive viewer for the output of a run. It
needs a Makie backend: GLMakie for a desktop window, or WGLMakie for a browser.

```julia
using PLASIMO, GLMakie        # or WGLMakie
plasimoview("run/data"; prefix="needle")
```

```@example view
using PLASIMO, CairoMakie
data = joinpath(pkgdir(PLASIMO), "test", "data")
fig = plasimoview(PlasimoOutput(data; prefix="struct2d"); variable="e")
toggles = filter(b -> b isa Toggle, fig.content)
toggles[1].active[] = true      # log scale of the field
toggles[end].active[] = true    # log y of the history
save("viewer.png", fig); nothing # hide
```

![The viewer with the electron density near the pin of the plasma-needle example](viewer.png)

(Static CairoMakie rendering. The test data cover only a small part of the
domain around the pin tip.)

## Controls

The controls are:
* menus for the file and the variable, and a time slider;
* toggles for:
  * log scale;
  * locking the colour range;
  * smooth display (unstructured only: cell values interpolated to the nodes);
  * the mesh overlay;
* the *reload* button, which picks up new output of a running simulation. The
  viewer does not poll. If the slider is on the last snapshot when you click
  *reload*, it jumps to the newest one.

The field plot depends on the grid:

| grid | plot | mesh overlay |
|:--|:--|:--|
| 1D | a line | the grid points |
| 2D structured | a heatmap | the edges of the occupied cells |
| 2D unstructured | mesh cells coloured by cell value; face data as points | the cell edges |
| 3D | a slice normal to a chosen axis, positioned with a slider | grid lines on structured slices |

2D plots keep the same scale in r and z, and extend the axis limits to fill
the panel. Slices that show φ are scaled freely.

The panel below the field shows a time history. Menus choose the table and the
column ("all" draws every column, with a legend), and a toggle switches to a
log y scale. A dashed line marks the time of the current snapshot; clicking in
the panel jumps to the nearest snapshot. Long histories are drawn
min/max-decimated, with at most 8000 points per line, so short spikes stay
visible. `history=false` hides the panel.

## In a browser

WGLMakie shows the viewer in a browser. For a simulation on a remote machine,
serve it with Bonito and forward the port:

```julia
using PLASIMO, WGLMakie, Bonito
WGLMakie.activate!(resize_to=:body)   # the figure follows the browser window
out = PlasimoOutput("run/data")
server = Bonito.Server(App(() -> plasimoview(out)), "0.0.0.0", 8080)
```

Behind a proxy that serves the page under another address, such as
`tailscale serve 8080`, pass the full external address so that the page finds
its websocket:

```julia
server = Bonito.Server(App(() -> plasimoview(out)), "127.0.0.1", 8080;
                       proxy_url="https://myhost.mytailnet.ts.net")
```

## In your own figures

[`plasimoplot!`](@ref) draws one snapshot into a Makie axis:

```@example view
out = PlasimoOutput(data; prefix="struct2d")
fig = Figure(size=(700, 300))
ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="z [m]", ylabel="r [m]")
p = plasimoplot!(ax, out["plasma_densities", "e"], 2; log=true, showmesh=true)
Colorbar(fig[1, 2], p; label="log₁₀ nₑ [m⁻³]")
save("plasimoplot.png", fig); nothing # hide
```

![Electron density with the mesh overlay](plasimoplot.png)

The snapshot `k` and the keywords `log`, `smooth` and `showmesh` also accept
`Observable`s, so the plot can be animated or tied to your own controls.
