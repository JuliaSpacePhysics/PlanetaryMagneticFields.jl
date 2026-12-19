using Test
using PlanetaryMagneticFields
using LinearAlgebra

@testset "Model loading" begin
    # Test JRM09 loading
    jrm09 = PlanetaryMagneticFields.load_model("jrm09")
    @test jrm09.radius == 71492.0
    @test uppercase(jrm09.name) == "JRM09"
    @test jrm09.degree == 20
    @test jrm09.order == 20

    # Test JRM33 loading with truncation
    jrm33_13 = PlanetaryMagneticFields.load_model("jrm33", degree = 13)
    @test jrm33_13.degree == 13
    @test jrm33_13.order == 13

    # Test full JRM33
    jrm33_full = PlanetaryMagneticFields.load_model("jrm33")
    @test jrm33_full.degree == 30
end

@testset "Coefficient access" begin
    jrm09 = PlanetaryMagneticFields.load_model("jrm09")

    # https://ankitbarik.github.io/planetMagFields/examples.html
    @test jrm09.coeffs[2, 0].g == 11670.4
    @test jrm09.coeffs[4, 2].h == 27811.2
end

@testset "Available models" begin
    models = PlanetaryMagneticFields.available_models(:jupiter)
    @test "jrm09" in models
    @test "jrm33" in models
    @test length(models) >= 2
    @test all(m -> isa(m, String), models)
end


@testset "Model info" begin
    info = PlanetaryMagneticFields.model_info("jrm09")
    @test info["name"] == "JRM09"
    @test haskey(info, "description")
    @test haskey(info, "reference")
    @test haskey(info, "doi")
    @test info["degree"] == 10

    info33 = PlanetaryMagneticFields.model_info("jrm33")
    @test info33["degree"] == 30
    @test info33["recommended_degree"] == 13
end

@testset "JRM33 vs JRM09 comparison" begin
    jrm09 = PlanetaryMagneticFields.load_model("jrm09")
    jrm33 = PlanetaryMagneticFields.load_model("jrm33", degree = 10)

    # At the same truncation (degree 10), fields should be similar but not identical
    r, θ, φ = 2.0, π / 3, π / 4
    B_jrm09 = jrm09(SphericalPoint(S3RH, r, θ, φ))
    B_jrm33 = jrm33(SphericalPoint(S3RH, r, θ, φ))

    # Magnitudes should be similar (within ~20%)
    @test norm(B_jrm09) ≈ norm(B_jrm33) rtol = 0.01
end
