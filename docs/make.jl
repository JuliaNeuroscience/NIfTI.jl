using NIfTI
using Documenter

makedocs(;
    modules=[NIfTI],
    repo=Remotes.GitHub("JuliaNeuroscience", "NIfTI.jl"),
    sitename="NIfTI.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://JuliaNeuroscience.github.io/NIfTI.jl/stable/",
    ),
    pages=[
        "Home" => "index.md",
        "Viewing" => "viewing.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/JuliaNeuroscience/NIfTI.jl",
    devbranch="master",
    push_preview=false,
)
