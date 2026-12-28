using Test
using PlanetaryMagneticFields
using PlanetaryMagneticFields: SaturnFixed
using Dates
import GeoCotrans

struct _UniformGSM <: GeoCotrans.MagneticFieldModel
    B::NTuple{3, Float64}
end
GeoCotrans.frame(::_UniformGSM) = GeoCotrans.GSM
GeoCotrans.evalmodel(m::_UniformGSM, x, y, z, t) = m.B

@testset "load_model" begin
    jrm09 = load_model(:JRM09)
    @test jrm09.radius == 71492.0
    @test frame(jrm09) === S3RH
    # https://ankitbarik.github.io/planetMagFields/examples.html
    @test jrm09.coeffs[2, 0].g == 11670.4
    @test jrm09.coeffs[4, 2].h == 27811.2

    @testset "$name $kw" for (name, kw, expected) in [
            ("jrm09", (;), (10, 10)),
            ("cassini11", (;), (11, 0)),
            ("jrm33", (;), (13, 13)),
            ("jrm33", (; order = 5), (13, 5)),
            ("jrm33", (; degree = 18), (18, 18)),
            ("jrm33", (; degree = :full), (30, 30)),
            ("langlais2019", (;), (134, 134)),  # no recommended degree
        ]
        model = load_model(name; kw...)
        @test (model.degree, model.order) == expected
    end
    @test_throws MethodError load_model("jrm33"; frame = SaturnFixed)

    for name in available_models()
        model = load_model(name)
        @test model.name == name
        @test all(isfinite, model(SphericalPoint(frame(model), 1.0, π / 4, 0.0)))
    end
    @test_throws ArgumentError load_model("unknown")
end

@testset "callable model" begin
    using GeoCotrans: sph2car
    model = load_model("jrm09")

    # Position at 1.5 RJ
    r_RJ = 1.5
    θ, φ = π / 4, 0.0

    # Evaluate in planetary radii
    B_RJ = model(SphericalPoint(S3RH, r_RJ, θ, φ))
    @test B_RJ == model((r_RJ, θ, φ); from = (S3RH, Spherical))
    B_sph = at(model; from = (S3RH, Spherical))
    @test B_sph(r_RJ, θ, φ) ≈ B_RJ
    @test_throws Union{MethodError, ArgumentError} model(SphericalPoint(SaturnFixed, r_RJ, θ, φ))
    @test B_sph.([[r_RJ, θ, φ], [2.0, π / 2, 0.0]]) ≈ [B_RJ, model(SphericalPoint(S3RH, 2.0, π / 2, 0.0))]

    𝐫 = S3RH(sph2car(r_RJ, θ, φ))
    @test Vector(model(𝐫)) ≈ sph2car(B_RJ, [r_RJ, θ, φ])
    @test model(𝐫; to = Spherical) ≈ B_RJ
end

@testset "available_models" begin
    @test "jrm09" in available_models(:Jupiter)
    @test "jrm09" ∉ available_models(:saturn)
    @test_throws ArgumentError available_models(:unknown)
end

@testset "fieldmap" begin
    model = load_model("jrm09")
    field_map = fieldmap(model; r = 1.0)
    @test size(field_map.B) == (360, 180)
    @test field_map.lons == range(-180, 180, length = 360)
    @test field_map.lats == range(-90, 90, length = 180)
    @test field_map.B[3, 5] ≈ model(SphericalPoint(S3RH, 1.0, deg2rad(90 - field_map.lats[5]), deg2rad(field_map.lons[3])))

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
