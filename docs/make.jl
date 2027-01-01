using PlanetaryMagneticFields
using JuliaSpacePhysicsDocs

build_docs(
    PlanetaryMagneticFields;
    pages = [
        "Home" => "index.md",
        "Models" => "models.md",
        "Examples" => "examples.md",
        "Comparison" => "comparison.md",
        "API" => "api.md",
    ],
)
