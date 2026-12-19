using GeoCotrans
using Test
using Dates
using PlanetaryMagneticFields

@testset "Earth IGRF files match GeoCotrans IGRF-14" begin
    r, θ, φ = 1.0, deg2rad(45), deg2rad(45)
    pos = SphericalPoint(GEO, r, θ, φ)
    for y in 1965:5:2025
        m = load_model("igrf$y")
        @test m(pos) ≈ IGRF()(pos, Date(y)) rtol = 1.0e-12
    end
end
