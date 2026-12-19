# Body-fixed frames.
const S3RH = Frame{:S3RH}()
const MercuryFixed = Frame{:MercuryFixed}()
const MarsFixed = Frame{:MarsFixed}()
const SaturnFixed = Frame{:SaturnFixed}()
const ULS = Frame{:ULS}()
const NLS = Frame{:NLS}()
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
