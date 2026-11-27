# Build: julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#        julia --project=docs docs/make.jl
# The pages are written to docs/build (open docs/build/index.html).
using Documenter
using PLASIMO
using CairoMakie        # loads the Makie extension; renders the figures in the examples
CairoMakie.activate!(type="png")

DocMeta.setdocmeta!(PLASIMO, :DocTestSetup, :(using PLASIMO); recursive=true)

makedocs(;
    sitename="PLASIMO.jl",
    modules=[PLASIMO, Base.get_extension(PLASIMO, :PLASIMOMakieExt)],
    authors="Jan Kuhfeld",
    format=Documenter.HTML(; prettyurls=get(ENV, "CI", nothing) == "true", size_threshold=nothing, edit_link=nothing, repolink=nothing),
    remotes=nothing,              # no repository remote: no source links
    checkdocs=:exports,
    pages=[
        "Home" => "index.md",
        "Input files" => "inputs.md",
        "Running PLASIMO" => "running.md",
        "Reading output" => "output.md",
        "Viewer" => "viewer.md",
        "Export to ParaView" => "vtk.md",
        "Output formats" => "formats.md",
        "API reference" => "api.md",
    ],
)
