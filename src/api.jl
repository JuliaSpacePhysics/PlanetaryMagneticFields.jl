"""
    load_model(name; kwargs...)

Load a magnetic field model by a case-insensitive name from [`available_models`](@ref).
`degree` and `order` truncate the expansion.

Positions are in units of `model.radius` (km) and carry a frame, `frame(model)` for
positions already in the model's axes.

```julia
model = load_model("jrm33"; degree = 13)
model(SphericalPoint(S3RH, 1.5, π/4, 0.0))      # (Bᵣ, Bθ, Bφ) in nT
model(S3RH(1.0, 0.0, 0.5))                      # (Bx, By, Bz) in nT
model(S3RH(1.0, 0.0, 0.5); to = Spherical)
```
"""
function load_model(model; degree = nothing, order = nothing, use_cache = false)
    name = lowercase(String(model))
    body = get(MODEL_BODIES, name) do
        throw(ArgumentError("Unknown model: $model. See `available_models()`."))
    end
    coeffs = load_coefficients(_coeffs_path(string(body), name * ".dat"); use_cache)
    return SphericalHarmonicModel(name, coeffs; BODIES[body].radius, BODIES[body].frame, degree, order)
end

"""
    fieldmap(model[, t]; r = 1.0, nlat = 180, nlon = 360)

Lazy `(nlon, nlat)` grid of `[Bᵣ, Bθ, Bφ]` in nT at radial distance `r` [planetary radii].
Time-varying models such as `IGRF()` need `t`.

```julia
field = fieldmap(IGRF(), Date(2020))
Br = getindex.(field, 1)        # or `norm.(field)`
field.lons, field.lats          # axes in degrees
```
"""
function fieldmap end

"""
    available_models([body])

Names of all models, or of those for `body` (e.g. `:jupiter`).
"""
function available_models end

"""
    model_info(model)

Metadata of a model (description, reference, DOI, ...), e.g. `model_info("jrm09")`.
Only available for JRM09 and JRM33.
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
    plot_fieldmap!(ax, model[, t]; idx = 1, kwargs...)

Draw a [`fieldmap`](@ref) on the `GeoAxis` `ax` and return the plot. `idx` selects
`Bᵣ` (1), `Bθ` (2), `Bφ` (3) or a function of the field vector such as `norm`.
Keywords of `fieldmap` are passed to it, others to `surface!`.

Requires GeoMakie and a Makie backend.
"""
function plot_fieldmap! end

"""
    plot_fieldmap([pos,] model[, t]; dest = "+proj=moll", axis = (;), figure = (;), add_colorbar = true, kwargs...)

Draw a field map with its own `GeoAxis` (projection `dest`, attributes `axis`) and colorbar.
Other keywords are those of [`plot_fieldmap!`](@ref).

Returns a `FigureAxisPlot`, or `(AxisPlot, colorbar)` when drawn at the figure position
`pos`, where `figure` does not apply.

```julia
plot_fieldmap(JRM09(); r = 1.5, axis = (; title = "JRM09"))
plot_fieldmap(fig[1, 2], IGRF(), Date(2020); idx = norm)
```
"""
function plot_fieldmap end

"""
    plot_models(; r=1.0, models=nothing, projection="+proj=moll", kwargs...)

Plot field maps of `models` (models or `planet => model` pairs); by default
one per body except Mars and Ganymede.
"""
function plot_models end