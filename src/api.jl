"""
    load_model(name; degree = :recommended, order = nothing)

Load a static internal magnetic field model by (case-insensitive) name from [`available_models`](@ref).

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

Draw a [`fieldmap`](@ref) on the `GeoAxis` `ax` (centred on `0°` longitude in the model's
frame, east to the right) and return the plot. Requires GeoMakie and a Makie backend.

- `idx`: `1`, `2`, `3` for `Bᵣ`, `Bθ`, `Bφ`, or a function of the field vector such as `norm`.
- `colorrange`: `(lo, hi)`, or `:full` for the whole data range. By default, values beyond
  4 rms are clipped, shown by pointed colorbar ends.
- Other keywords go to `fieldmap` (`r`, `nlat`, `nlon`, `frame`) or `surface!`.
"""
function plot_fieldmap! end

"""
    plot_fieldmap([pos,] model[, t]; dest = "+proj=moll", axis = (;), figure = (;), add_colorbar = true, kwargs...)

Draw a field map with its own `GeoAxis` (PROJ string `dest`, attributes `axis`) and colorbar.
Tick labels are hidden by default to avoid overlapping curved outlines; pass
`axis = (; xticklabelsvisible = true, yticklabelsvisible = true)` to show them.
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
    plot_models(; models = nothing, figure = (;), kwargs...)

Map several models in one figure, each with its own colour scale. `models` holds models or
`label => model` pairs; by default, one model for each planet with a field model and for Ganymede.
Other keywords are those of [`plot_fieldmap`](@ref).

```julia
plot_models(; models = load_model.(["jrm09", "cassini11"]), r = 1.5)
```
"""
function plot_models end
