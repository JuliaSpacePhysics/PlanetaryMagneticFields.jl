struct PlanetFrame <: AbstractReferenceFrame end

# Reference radius (km) shared by all models of a body.
const BODIES = (
    jupiter = (; radius = 71492.0),
    mercury = (; radius = 2439.7),
    earth = (; radius = 6371.2),
    mars = (; radius = 3393.5),
    ganymede = (; radius = 2634.1),
    neptune = (; radius = 24764.0),
    uranus = (; radius = 25559.0),
    saturn = (; radius = 60268.0),
)

function _body(body)
    key = Symbol(lowercase(string(body)))
    haskey(BODIES, key) || throw(ArgumentError("Unknown body: $body. Available: $(keys(BODIES))"))
    return key
end
