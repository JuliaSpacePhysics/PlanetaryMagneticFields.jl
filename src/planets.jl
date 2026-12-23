# φ is right-handed (east) longitude in every frame below.
# test/test_validation.jl checks the axes against published results

"Jupiter System III (1965), right-handed: φ = 360° - λ_III(west)."
const S3RH = Frame{:S3RH}()

"Mercury body-fixed axes: z along the spin axis. Prime meridian as in each model's source paper."
const MercuryFixed = Frame{:MercuryFixed}()

"Mars body-fixed axes (planetocentric, east longitude; IAU prime meridian)."
const MarsFixed = Frame{:MarsFixed}()

"Saturn body-fixed axes: z along the spin axis. All bundled models are axisymmetric, so the prime meridian is immaterial."
const SaturnFixed = Frame{:SaturnFixed}()

"""
Uranus Longitude System of the Voyager 2 investigations, right-handed: φ = 360° - λ_ULS(west).

z is along the spin angular momentum, **opposite** to the IAU north pole used by SPICE `IAU_URANUS`.
The prime meridian puts Voyager 2 at 302°W on 1986-01-24T18:00. See
[Garrett et al. (2015)](https://ntrs.nasa.gov/citations/20160009378) for the relation to SPICE.
"""
const ULS = Frame{:ULS}()

"""
Neptune Longitude System of the Voyager 2 investigations, right-handed: φ = 360° - λ_NLS(west).

z is along the spin axis (the IAU north pole). The prime meridian puts Voyager 2 at 167.7°W on
1989-08-25T03:56, which is 12° from the SPICE longitude according to
[Garrett et al. (2017)](https://ntrs.nasa.gov/citations/20170006886).
"""
const NLS = Frame{:NLS}()

"Ganymede body-fixed axes: x toward Jupiter, z along the spin axis. In terms of GPhiO: x = Y, y = -X, z = Z."
const GanymedeFixed = Frame{:GanymedeFixed}()

# Reference radius (km) and frame shared by all models of a body; Earth uses `GEO`.
const BODIES = (
    jupiter = (; radius = 71492.0, frame = S3RH),
    mercury = (; radius = 2439.7, frame = MercuryFixed),
    earth = (; radius = 6371.2, frame = GEO),
    mars = (; radius = 3393.5, frame = MarsFixed),
    ganymede = (; radius = 2634.1, frame = GanymedeFixed),
    neptune = (; radius = 24764.0, frame = NLS),
    uranus = (; radius = 25559.0, frame = ULS),
    saturn = (; radius = 60268.0, frame = SaturnFixed),
)

function _body(body)
    key = Symbol(lowercase(string(body)))
    haskey(BODIES, key) || throw(ArgumentError("Unknown body: $body. Available: $(keys(BODIES))"))
    return key
end
