"""
    load_model(name; degree = :recommended, order = nothing)

Load a static internal magnetic field model by name from [`available_models`](@ref).

`degree` truncates the expansion: `:recommended` uses the degree recommended for the model
(all stored degrees if there is none), `:full` all stored degrees, and an integer that degree.
`order` further limits the order.
"""
function load_model(name; degree = :recommended, order = nothing)
    name = lowercase(String(name))
    body = get(MODEL_BODIES, name) do
        throw(ArgumentError("Unknown model: $name. See `available_models()`."))
    end
    (; coeffs, default_degree) = load_coefficients(_coeffs_path(string(body), name * ".dat"))
    degree = if degree === :recommended
        default_degree
    elseif degree === :full
        nothing
    elseif degree isa Integer
        Int(degree)
    else
        throw(ArgumentError("degree must be an integer, :recommended, or :full; got $(repr(degree))"))
    end
    return SphericalHarmonicModel(name, coeffs; BODIES[body].radius, BODIES[body].frame, degree, order)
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
plot_fieldmap(load_model("jrm09"); r = 1.5, axis = (; title = "JRM09"))
plot_fieldmap(fig[1, 2], IGRF(), Date(2020); idx = norm)
```
"""
function plot_fieldmap end

"""
    plot_models(; r=1.0, models=nothing, dest="+proj=moll", kwargs...)

Plot field maps of `models` (models or `planet => model` pairs); by default
one per body except Mars and Ganymede.
"""
function plot_models end
