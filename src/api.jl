"""
    load_model(name; kwargs...)

Load a magnetic field model by a case-insensitive name from [`available_models`](@ref).
`max_degree` and `order` truncate the expansion.

# Notes
Input positions are assumed to be in planetary radii by default. Use Unitful for physical units.

# Returns
A callable object that can be invoked as `model(r, θ, φ; kwargs...)`

# Examples
```julia
# Load by unique model name
model = load_model(:JRM33; max_degree=13)
B = model(1.5, π/4, 0.0)  # Returns [B_r, B_θ, B_φ] in nT

# Cartesian input and output
B = model(1.0, 0.0, 0.5; from=:cartesian, to=:cartesian)  # Returns [B_x, B_y, B_z] in nT
```
"""
function load_model(model; max_degree = nothing, order = nothing, use_cache = false)
    name = lowercase(String(model))
    body = get(MODEL_BODIES, name) do
        throw(ArgumentError("Unknown model: $model. See `available_models()`."))
    end
    coeffs = load_coefficients(_coeffs_path(string(body), name * ".dat"); use_cache)
    return SphericalHarmonicModel(name, coeffs; BODIES[body].radius, frame = PlanetFrame(), degree = max_degree, order)
end

degree(m::SphericalHarmonicModel) = m.degree
order(m::SphericalHarmonicModel) = m.order

"""
    fieldmap(model, r, nlat, nlon)
    fieldmap(model, r = 1.0; nlat = 180, nlon = 360)

Lazy magnetic-field grid at radial distance `r` [planetary radii]. Returns a
[`LazyFieldMap`](@ref) of size `(nlon, nlat)` whose elements `[Bᵣ, Bθ, Bφ]` are
computed on access. Project components by broadcasting; recover axes via
`field.lons` and `field.lats`.

# Example
```julia
model = load_model("jrm09")
field = fieldmap(model; r=1.0)
Br = getindex.(field, 1)        # radial component
B  = norm.(field)               # magnitude
field.lons, field.lats          # axes in degrees
```
"""
function fieldmap end

"""
    available_models([body])

List all available models, optionally specified by a given astronomical `body`.

# Example
```julia
available_models()
available_models(:jupiter)
```
"""
function available_models end

"""
    model_info(model)

Get detailed information about a magnetic field model.

# Example
```julia
info = model_info("jrm09")
println(info["description"])
```
"""
function model_info end

function model_info(model)
    name = lowercase(String(model))
    file = pkgdir(@__MODULE__, "data/metadata/$(name).toml")
    @assert isfile(file)
    return TOML.parsefile(file)
end

for f in [:JRM09, :JRM33]
    @eval $f(; kwargs...) = load_model($(QuoteNode(f)); use_cache=true, kwargs...)
    @eval export $f
end



"""
    plot_fieldmap!(ax, model; r=1.0, nlat=180, nlon=360, kwargs...)

Plot a magnetic field map on an existing GeoAxis `ax`, with `nlat` and `nlon` determining the number of latitude and longitude points, respectively.

# Example
```julia
using CairoMakie, GeoMakie
using PlanetaryMagneticFields

fig = Figure()
ax = GeoAxis(fig[1,1]; dest="+proj=moll")
model = load_model("jrm09")
sf = plot_fieldmap!(ax, model; r=1.0)
Colorbar(fig[1,2], sf; label="Br [nT]")
fig
```
"""
function plot_fieldmap! end

"""
    plot_fieldmap(model; r=1.0, dest="+proj=moll", kwargs...)

Create a complete figure with a magnetic field map.

# Arguments
- `model`: The magnetic field model
- `r::Real=1.0`: Radial distance in planetary radii

# Example
```julia
using CairoMakie, GeoMakie
using PlanetaryMagneticFields

model = load_model("jrm09")
plot_fieldmap(model; r=1.0, title="Jupiter JRM09")
```
"""
function plot_fieldmap end

"""
    plot_models(; r=1.0, models=nothing, projection="+proj=moll", kwargs...)

Create a figure showing magnetic field maps of all available planets.
`models` are models or `planet => model` pairs (titled with the planet).

# Default Models
- Mercury: "anderson2012"
- Earth: "igrf2020"
- Mars: "langlais2019"
- Jupiter: "jrm09"
- Saturn: "cassini11"
- Uranus: "ah5"
- Neptune: "gsfco8"
- Ganymede: "kivelson2002a"
"""
function plot_models end