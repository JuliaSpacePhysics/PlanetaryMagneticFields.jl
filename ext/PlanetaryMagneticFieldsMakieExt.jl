module PlanetaryMagneticFieldsMakieExt

using PlanetaryMagneticFields
using GeoMakie
using GeoMakie.Makie
using LinearAlgebra: norm

import PlanetaryMagneticFields: plot_fieldmap, plot_models


default_isvertical(pos) = pos isa Makie.Right || pos isa Makie.Left

_component(field, idx::Int) = getindex.(field, idx)
_component(field, f) = f.(field)

# Localized crustal anomalies can otherwise wash out the rest of the map.
function _rms_limit(field, lats)
    w = cosd.(lats)
    return 4 * sqrt(sum(abs2.(field) * w) / (sum(w) * size(field, 1)))
end

function PlanetaryMagneticFields.plot_fieldmap!(
        ax, model, t...;
        frame = nothing,
        r = 1.0, nlat = 181, nlon = 361,
        idx = 1,
        colormap = nothing,
        colorrange = nothing,
        shading = Makie.NoShading,
        kwargs...
    )

    (; lons, lats, B) = fieldmap(model, t...; frame, r, nlat, nlon)
    field = _component(B, idx)
    lo, hi = extrema(field)
    diverging = lo < 0 < hi
    colormap = @something colormap (diverging ? Reverse(:RdBu) : :viridis)
    peak = max(abs(lo), abs(hi))
    full = diverging ? (-peak, peak) : (lo, hi)
    clip = (;)
    if colorrange === :full
        colorrange = full
    elseif isnothing(colorrange)
        c = _rms_limit(field, lats)
        colorrange = clamp.(full, -c, c)
        # Clip colours make the colorbar mark the clipped ends.
        below, above = lo < first(colorrange), hi > last(colorrange)
        if below || above
            cs = Makie.to_colormap(colormap)
            clip = (; (below ? (; lowclip = first(cs)) : (;))..., (above ? (; highclip = last(cs)) : (;))...)
        end
    end
    return surface!(ax, lons, lats, field; colormap, colorrange, shading, clip..., kwargs...)
end

function PlanetaryMagneticFields.plot_fieldmap(model, t...; figure = (;), kwargs...)
    fig = Figure(; figure...)
    (ax, plot), _ = plot_fieldmap(fig[1, 1], model, t...; kwargs...)
    return Makie.FigureAxisPlot(fig, ax, plot)
end

# Tick labels of curved projections collide with the map outline and the colorbar
const MAP_AXIS = (;
    xticklabelsvisible = false, yticklabelsvisible = false,
    xgridcolor = (:black, 0.15), ygridcolor = (:black, 0.15),
)

const FigurePosition = Union{Figure, GridPosition, GridSubposition, GridLayout}

_label(idx) = if idx == 1
    "Bᵣ [nT]"
elseif idx == 2
    "Bθ [nT]"
elseif idx == 3
    "Bφ [nT]"
elseif idx == norm
    "|B| [nT]"
else
    ""
end

function PlanetaryMagneticFields.plot_fieldmap(
        fpos::FigurePosition, model, t...;
        axis = (;),
        dest = "+proj=moll",
        idx = 1,
        position = Makie.Bottom(),
        vertical = default_isvertical(position),
        flipaxis = position isa Makie.Right,
        alignmode = Outside(),
        add_colorbar = true,
        kwargs...
    )

    ax = GeoAxis(fpos[1, 1]; dest, MAP_AXIS..., axis...)
    sf = plot_fieldmap!(ax, model, t...; idx, kwargs...)
    label = _label(idx)
    cb = add_colorbar ? Colorbar(fpos[1, 1, position], sf; label, vertical, flipaxis, alignmode) : nothing
    return Makie.AxisPlot(ax, sf), cb
end

function default_models()
    default_mappings = [
        :mercury => "anderson2012",
        :earth => "igrf2020",
        :mars => "langlais2019",
        :ganymede => "weber2022dip",
        :jupiter => "jrm09",
        :saturn => "cassini11",
        :uranus => "ah5",
        :neptune => "gsfco8",
    ]

    return map(default_mappings) do (planet, model_name)
        planet => load_model(model_name)
    end
end

# `models` are models or `label => model` pairs
_model(m) = m
_model(p::Pair) = last(p)
_title(m) = hasproperty(m, :name) ? string(m.name) : string(m)
_title((label, m)::Pair) =
    label isa Symbol ? "$(titlecase(string(label))) ($(_title(m)))" : string(label)

function plot_models(; models = nothing, figure = (;), axis = (;), kwargs...)
    models = @something models default_models()
    ncols = min(length(models), 4)
    nrows = cld(length(models), 4)
    fig = Figure(; size = (300 * ncols, 230 * nrows), figure...)
    for (idx, model) in enumerate(models)
        row, col = fldmod1(idx, 4)
        panel = (; title = _title(model), axis...)
        plot_fieldmap(GridLayout(fig[row, col]), _model(model); axis = panel, kwargs...)
    end
    return fig
end

end # module
