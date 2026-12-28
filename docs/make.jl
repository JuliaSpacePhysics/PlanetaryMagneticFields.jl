using PlanetaryMagneticFields
using Documenter

DocMeta.setdocmeta!(PlanetaryMagneticFields, :DocTestSetup, :(using PlanetaryMagneticFields); recursive = true)

function _github_slug(heading)
    s = lowercase(replace(strip(heading), r"[^A-Za-z0-9 \-]" => ""))
    return replace(s, r" +" => "-")
end

function _rewrite_readme_links(readme, src_dir)
    # Translate `](docs/src/page.md#github-slug)` to checked Documenter `@ref` links.
    readme = replace(readme, r"\]\(docs/src/([^)#]+\.md)#([^)]+)\)" => function (m)
        page, slug = match(r"\]\(docs/src/([^)#]+\.md)#([^)]+)\)", m).captures
        path = joinpath(src_dir, page)
        isfile(path) || error("README link target does not exist: docs/src/$page")
        for line in eachline(path)
            hm = match(r"^#+\s+(.+)$", line)
            if !isnothing(hm) && _github_slug(hm[1]) == slug
                return "](@ref \"$(strip(hm[1]))\")"
            end
        end
        error("README link fragment #$slug not found in docs/src/$page")
    end)
    return replace(readme, "](docs/src/" => "](")
end

# Home is README.md with its Quick Start evaluated
let src_dir = joinpath(@__DIR__, "src")
    readme = read(joinpath(@__DIR__, "..", "README.md"), String)
    quickstart = r"(?<=\n)(## Quick Start\n[^`]*)```julia\n"
    occursin(quickstart, readme) || error("README.md has no Quick Start block to evaluate")
    install = "using Pkg; Pkg.add(\"PlanetaryMagneticFields\")\n"
    occursin(install, readme) || error("README.md has no Pkg.add line to strip")
    readme = replace(readme, quickstart => s"\1```@example quickstart\n")
    readme = replace(readme, install => ""; count = 1)
    readme = _rewrite_readme_links(readme, src_dir)
    write(
        joinpath(src_dir, "index.md"),
        "```@meta\nCurrentModule = PlanetaryMagneticFields\nEditURL = \"../../README.md\"\n```\n\n",
        readme,
    )
end

makedocs(;
    modules = [PlanetaryMagneticFields],
    authors = "Beforerr <zzj956959688@gmail.com> and contributors",
    sitename = "PlanetaryMagneticFields.jl",
    format = Documenter.HTML(;
        canonical = "https://JuliaSpacePhysics.github.io/PlanetaryMagneticFields.jl",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "Models" => "models.md",
        "Examples" => "examples.md",
        "Comparison" => "comparison.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo = "github.com/JuliaSpacePhysics/PlanetaryMagneticFields.jl",
    devbranch = "main",
    push_preview = true,
)
