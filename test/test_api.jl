using Test
using PlanetaryMagneticFields: SphericalHarmonicModel, SaturnFixed
using LinearAlgebra
using Dates
import GeoCotrans

struct _UniformGSM <: GeoCotrans.MagneticFieldModel
    B::NTuple{3, Float64}
end
GeoCotrans.frame(::_UniformGSM) = GeoCotrans.GSM
GeoCotrans.evalmodel(m::_UniformGSM, x, y, z, t) = m.B

@testset "load_model" begin
    # Test loading by unique model name (Symbol)
    model_sym = load_model(:JRM09)
    @test isa(model_sym, SphericalHarmonicModel)
    @test model_sym.radius == 71492.0

    # Test with keyword arguments
    model_truncated = load_model("jrm33"; degree = 13)
    @test model_truncated.degree == 13

    # Test convenience accessor functions
    model_jrm33 = JRM33(degree = 13)
    @test model_jrm33.degree == 13
    @test frame(model_jrm33) === S3RH
    @test_throws MethodError JRM33(frame = SaturnFixed)
end

@testset "callable model" begin
    using GeoCotrans: sph2car
    model = JRM09()

    # Position at 1.5 RJ
    r_RJ = 1.5
    θ, φ = π / 4, 0.0

    # Evaluate in planetary radii
    B_RJ = model(SphericalPoint(S3RH, r_RJ, θ, φ))
    @test B_RJ == model((r_RJ, θ, φ); from = (S3RH, Spherical))
    B_sph = at(model; from = (S3RH, Spherical))
    @test B_sph(r_RJ, θ, φ) == B_RJ
    @test_throws Union{MethodError, ArgumentError} model(SphericalPoint(SaturnFixed, r_RJ, θ, φ))
    @test B_sph.([[r_RJ, θ, φ], [2.0, π / 2, 0.0]]) == [B_RJ, model(SphericalPoint(S3RH, 2.0, π / 2, 0.0))]

    𝐫 = S3RH(sph2car(r_RJ, θ, φ))
    @test Vector(model(𝐫)) ≈ sph2car(B_RJ, [r_RJ, θ, φ])
    @test model(𝐫; to = Spherical) ≈ B_RJ
end

@testset "available_models" begin
    models = available_models(:jupiter)
    @test "jrm09" in models
    @test "jrm33" in models

    @test all(name -> load_model(name).name == name, available_models())
    @test load_model("VIP4").name == "vip4"
    @test_throws ArgumentError available_models(:unknown)
    @test_throws ArgumentError load_model("unknown")
end

@testset "model_info" begin
    @test model_info(JRM33(degree = 13)) == model_info("jrm33")
    @test_throws ArgumentError model_info("vip4")
    @test_throws ArgumentError model_info("unknown")
    @test_throws ArgumentError model_info(IGRF())
end

@testset "all planets" begin
    test_models = [
        (:mercury, "anderson2012"),
        (:earth, "igrf2020"),
        (:mars, "langlais2019"),
        (:jupiter, "jrm09"),
        (:saturn, "cassini11"),
        (:uranus, "ah5"),
        (:neptune, "gsfco8"),
        (:ganymede, "kivelson2002a"),
    ]

    for (planet, model_name) in test_models
        @test model_name in available_models(planet)
        model = load_model(model_name)

        # Test that we can evaluate the field
        B = model(SphericalPoint(frame(model), 1.0, π / 4, 0.0))
        @test length(B) == 3
        @test all(isfinite, B)
    end
end

@testset "fieldmap" begin
    model = JRM09()
    field_map = fieldmap(model; r = 1.0)
    @test size(field_map.B) == (360, 180)
    @test field_map.lons == range(-180, 180, length = 360)
    @test field_map.lats == range(-90, 90, length = 180)
    Br = getindex.(field_map.B, 1)
    @test maximum(Br) < 2.0e6
    @test minimum(Br) > -2.0e6
    @test field_map.B[3, 5] == model(SphericalPoint(S3RH, 1.0, deg2rad(90 - field_map.lats[5]), deg2rad(field_map.lons[3])))

    # Time-varying models need a time, given here or bound with `at`
    @test_throws ArgumentError fieldmap(IGRF())
    t = Date(2020)
    igrf_map = fieldmap(IGRF(), t; nlat = 10, nlon = 20)
    @test size(igrf_map.B) == (20, 10)
    @test igrf_map.B[1, 2] ≈ IGRF()(SphericalPoint(GEO, 1.0, deg2rad(90 - igrf_map.lats[2]), deg2rad(igrf_map.lons[1])), t)

    # Composite models with mixed frames require an explicit `frame`
    m1, m2 = IGRF(), _UniformGSM((10.0, -5.0, 20.0))
    @test_throws ArgumentError fieldmap(m1 + m2, t; nlat = 9, nlon = 17)
    sum_map = fieldmap(m1 + m2, t; frame = GEO, nlat = 9, nlon = 17)
    p = SphericalPoint(GEO, 1.0, deg2rad(90 - sum_map.lats[4]), deg2rad(sum_map.lons[6]))
    @test sum_map.B[6, 4] ≈ m1(p, t) + m2(p, t)
end
