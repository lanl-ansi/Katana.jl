using Documenter, Katana

makedocs(
    modules = [Katana],
    format = Documenter.HTML(repolink = "https://github.com/lanl-ansi/Katana.jl"),
    sitename = "Katana",
    pages = [
        "Home" => "index.md",
        "Manual" => "manual.md",
        "Library" => "library.md"
    ],
    remotes = nothing,
)
