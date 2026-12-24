# Examples

## Visualization

```@example plotting
using CairoMakie, GeoMakie
using PlanetaryMagneticFields
```

### Every Planet

Radial field at the surface (red points outward; each panel has its own colour scale):

```@example plotting
plot_models()
```

### Comparing Models

Pass `models` to choose panels and `colorrange` to share one scale. Jupiter before Juno (VIP4) and after 9 (JRM09) and 33 (JRM33) orbits — the Great Blue Spot south of the equator is absent from VIP4:

```@example plotting
models = load_model.(["vip4", "jrm09", "jrm33"])
plot_models(; models, colorrange = (-1.9e6, 1.9e6))
```

### Change over Time

Time-varying models take a date. Passing a figure position returns `(ax, _), _`, so you can overlay coastlines or other GeoMakie plots. Earth's South Atlantic Anomaly has deepened and drifted west since 1965:

```@example plotting
using Dates
using LinearAlgebra: norm

let fig = Figure(size = (1000, 340))
    for (i, year) in enumerate((1965, 2025))
        (ax, _), _ = plot_fieldmap(
            fig[1, i], IGRF(), Date(year);
            idx = norm, colorrange = (22_000, 68_000), axis = (; title = "$year"),
        )
        lines!(ax, GeoMakie.coastlines(); color = :white, linewidth = 0.7)
    end
    fig
end
```

## Field-Line Tracing

`trace` integrates `du/ds = ±B̂(u)` along arc length with any SciML ODE solver (see [API Reference](@ref "API Reference") for keywords). Below reproduces the JRM33 panel of [JupiterMag's `PlotRhoZ` example](https://github.com/mattkjames7/JupiterMag#331-plotting): 8 surface field lines at `φ = 0` traced both ways and projected onto `ρ`–`z` (`ρ = √(x² + y²)`).

```@example plotting
using OrdinaryDiffEqTsit5

model = load_model("jrm33")

n = 8
# Surface starts at φ = 0, southern-hemisphere colatitudes 145°…157.5°
colats = deg2rad.(180 .- range(22.5, 35, length = n))
starts = [SphericalPoint(S3RH, 1.0, θ, 0.0) for θ in colats]

options = (; rmin = 0.95, rmax = 20.0, maxs = 80.0, dtmax = 0.05)

lines = map(starts) do pos
    fwd = trace(pos, Tsit5(); model, dir =  1, options...)
    bwd = trace(pos, Tsit5(); model, dir = -1, options...)
    vcat(reverse(bwd.u), fwd.u)
end

fig = Figure(size = (650, 400))
ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "ρ [RJ]", ylabel = "z [RJ]",
          title = "Jupiter (JRM33) field lines")
poly!(ax, Circle(Point2f(0, 0), 1.0f0); color = (:tan, 0.4), strokecolor = :tan)
for line in lines
    lines!(ax, [hypot(u[1], u[2]) for u in line], [u[3] for u in line];
           color = :black, linewidth = 1.2)
end
xlims!(ax, -2, 15); ylims!(ax, -6, 6)
fig
```
