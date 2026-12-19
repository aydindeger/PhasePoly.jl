pushfirst!(LOAD_PATH, dirname(@__DIR__))

using Documenter
using PhasePoly

const IS_CI = get(ENV, "CI", nothing) == "true"

DocMeta.setdocmeta!(PhasePoly, :DocTestSetup, :(using PhasePoly); recursive = true)

makedocs(;
    modules = [PhasePoly],
    sitename = "PhasePoly.jl",
    authors = "Aydin Deger",
    repo = IS_CI ? Documenter.Remotes.GitHub("aydindeger", "PhasePoly.jl") : "",
    remotes = IS_CI ? Dict() : nothing,
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = IS_CI,
        canonical = "https://aydindeger.github.io/PhasePoly.jl",
        repolink = "https://github.com/aydindeger/PhasePoly.jl",
        edit_link = IS_CI ? "main" : nothing,
        assets = ["assets/custom.css"],
        collapselevel = 2,
    ),
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "Circuits & Gates" => "manual/circuits.md",
            "Observables & Amplitudes" => "manual/observables.md",
            "Hadamard Layers & Level-4 Phases" => "manual/hadamards.md",
            "OpenQASM 2.0" => "manual/qasm.md",
        ],
        "Mathematical Foundations" => "theory.md",
        "Examples" => "examples.md",
        "API Reference" => "api.md",
    ],
)

if IS_CI
    deploydocs(;
        repo = "github.com/aydindeger/PhasePoly.jl.git",
        devbranch = "main",
        push_preview = true,
    )
end
