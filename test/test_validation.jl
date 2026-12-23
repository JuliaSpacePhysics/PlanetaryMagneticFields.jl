# Model output against sources outside this package.
using Test
using PlanetaryMagneticFields
using LinearAlgebra

@testset "Reference radii" begin
    # Independent spherical field vectors (nT) at r km
    # Jupiter: rjwilson-LASP/PSH cf7e712 and libinternalfield 9a6b6e5.
    # Mars: pyshtools 4.14.1 MakeMagGridPoint on Zenodo 3876714, 3876495, 5503849.
    @testset "$name at a physical distance" for (name, r, θ, φ, expected) in [
            ("vip4", 107238.0, 0.7, 1.2, [168047.684007843, 77647.0010903981, -17660.6217114327]),
            ("o6", 107238.0, 0.7, 1.2, [140815.128335117, 81649.4228519738, -17760.1088140691]),
            ("sha", 107238.0, 0.7, 1.2, [109649.165087485, 78281.6191848255, -26083.4787984955]),
            ("langlais2019", 3543.5, 2.4, 3.1, [721.718010052052, -696.7386139310956, 255.3098530102586]),
            ("mh2014", 3543.5, 2.4, 3.1, [683.2444260970858, -697.3816202849118, 246.5914270635875]),
            ("cain2003", 3543.5, 2.4, 3.1, [673.7602096891028, -699.8869082076258, 242.32527907245196]),
        ]
        model = load_model(name)
        @test Vector(model(SphericalPoint(frame(model), r / model.radius, θ, φ))) ≈ expected rtol = 1.0e-12
    end
end

# φ is right-handed (east) longitude; west longitude λ = 360° - φ.
function dipole_direction(name)
    model = load_model(name; degree = 1)
    f = frame(model)
    x, y, z = (model(f(r̂...))⋅f(r̂...) for r̂ in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    return atand(hypot(x, y), z), mod(atand(y, x), 360)
end

# Tolerances below are half the last published digit.
@testset "Frame conventions" begin
    @testset "Dipole direction" begin
        # Jupiter, S3RH: 10.31° toward 196.61°W. Connerney et al. 2018, doi:10.1002/2018GL077312
        tilt, φ = dipole_direction("jrm09")
        @test tilt ≈ 10.31 atol = 0.005
        @test 360 - φ ≈ 196.61 atol = 0.005

        # JRM33: 10.25° toward 196.38°W. Connerney et al. 2022, doi:10.1029/2021JE007055
        tilt, φ = dipole_direction("jrm33")
        @test tilt ≈ 10.25 atol = 0.005
        @test 360 - φ ≈ 196.38 atol = 0.005

        # Uranus, ULS: 58.6° from the spin axis (Connerney et al. 1987, doi:10.1029/JA092iA13p15329), measured
        # from the angular momentum vector (Ness et al. 1986, doi:10.1126/science.233.4759.85). 121.4° from the IAU pole.
        @test dipole_direction("gsfcq3")[1] ≈ 58.6 atol = 0.05

        # Neptune, NLS: 46.9° toward 72°W. Garrett & Evans 2017, https://ntrs.nasa.gov/citations/20170006886
        tilt, φ = dipole_direction("gsfco8")
        @test tilt ≈ 46.9 atol = 0.05
        @test 360 - φ ≈ 72 atol = 0.5

        # Ganymede: 176°, rotated 24° from the Jupiter-facing meridian toward the trailing hemisphere (+y).
        # Kivelson et al. 2002, doi:10.1006/icar.2002.6834
        tilt, φ = dipole_direction("kivelson2002c")
        @test tilt ≈ 176 atol = 0.5
        @test φ ≈ 24 atol = 0.5
    end

    @testset "Mars crustal field pattern" begin
        # The Hellas basin (42°S, 70°E) is demagnetized; its east-west mirror is not.
        # Acuña et al. 1999, doi:10.1126/science.284.5415.790
        mars = load_model("langlais2019"; degree = 50)
        B(lat, φ) = norm(mars(SphericalPoint(frame(mars), 1.06, deg2rad(90 - lat), deg2rad(φ))))
        hellas(φ) = sum(B(-42 + Δ, φ + δ) for Δ in -8:4:8, δ in -8:4:8)
        @test hellas(70) < hellas(-70) / 3
    end
end
