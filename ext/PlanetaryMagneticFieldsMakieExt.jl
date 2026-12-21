module PlanetaryMagneticFieldsMakieExt

using PlanetaryMagneticFields
using GeoMakie
using GeoMakie.Makie
using LinearAlgebra: norm

import PlanetaryMagneticFields: plot_fieldmap, plot_models


default_isvertical(pos) = pos isa Makie.Right || pos isa Makie.Left

_component(field, idx::Int) = getindex.(field, idx)
_component(field, f) = f.(field)

function PlanetaryMagneticFields.plot_fieldmap!(
        ax, model, t...;
        frame = nothing,
        r = 1.0, nlat = 181, nlon = 361,
        idx = 1,
        colormap = :RdBu,
        shading = Makie.NoShading,
        kwargs...
    )

    (; lons, lats, B) = fieldmap(model, t...; frame, r, nlat, nlon)
    field = _component(B, idx)
    lo, hi = extrema(field)
    # Diverging colormap when the data straddles zero
    colorrange = (lo < 0 < hi) ? (-max(-lo, hi), max(-lo, hi)) : (lo, hi)
    return surface!(ax, lons, lats, field; colormap, colorrange, shading, kwargs...)
end

function PlanetaryMagneticFields.plot_fieldmap(model, t...; r = 1.0, figure = (;), kwargs...)
    fig = Figure(; figure...)
    (ax, plot), _ = plot_fieldmap(fig[1, 1], model, t...; r, kwargs...)
    return Makie.FigureAxisPlot(fig, ax, plot)
end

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
        fpos::FigurePosition, model, t...; r = 1.0,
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

    ax = GeoAxis(fpos[1, 1]; dest, axis...)
    sf = plot_fieldmap!(ax, model, t...; r = r, idx = idx, kwargs...)
    label = _label(idx)
    cb = add_colorbar ? Colorbar(fpos[1, 1, position], sf; label, vertical, flipaxis, alignmode) : nothing
    return Makie.AxisPlot(ax, sf), cb
end

function default_models()
    default_mappings = [
        :mercury => "anderson2012",
        :earth => "igrf2020",
        # :mars => "langlais2019", # too computationally expensive
        :jupiter => "jrm09",
        :saturn => "cassini11",
        :uranus => "ah5",
        :neptune => "gsfco8",
        # :ganymede => "kivelson2002a",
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

function plot_models(; r = 1.0, models = nothing, figure = (;), kwargs...)
    models = @something models default_models()
    fig = Figure(; figure...)
    for (idx, model) in enumerate(models)
        row = (idx - 1) ÷ 3 + 1
        col = (idx - 1) % 3 + 1
        axis = (; title = _title(model))
        plot_fieldmap(GridLayout(fig[row, col]), _model(model); r, axis, kwargs...)
    end
    return fig
end

end # module
