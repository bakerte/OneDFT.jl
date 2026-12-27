using Documenter
using OneDFT

makedocs(;
    modules=[OneDFT],
    authors="Thomas E. Baker",
    sitename="OneDFT.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "API reference" => "api.md",
    ],
    # Internal functions are not listed on the API page yet.
    checkdocs=:none,
)

deploydocs(;
    repo="github.com/bakerte/OneDFT.jl",
    devbranch="main",
)
