# Examples

## Computing

### Working with Units

By default, positions are in planetary radii

```@example example
using PlanetaryMagneticFields
using Unitful
model = load_model("jrm09")
r_km = 107238.0u"km"  # 1.5 RJ in km
θ, φ = π/4, 0.0
r = ustrip(u"km", r_km) / model.radius
model(SphericalPoint(S3RH, r, θ, φ))
```

### Using Cartesian Coordinates

```@example example
# Cartesian input and output
model = load_model("jrm09")
x, y, z = 1.0, 0.5, 0.5  # In Jupiter radii
B = model(S3RH(x, y, z)) # by default, output format follows input format

# Cartesian input, spherical output
model(S3RH(x, y, z); to = Spherical)
```

## Visualization

```@example plotting
using CairoMakie, GeoMakie
using PlanetaryMagneticFields
```

Maps are centred on 0° longitude in the model's frame, with east to the right.

### Every Planet

The radial field at the surface, red where it points outward:

```@example plotting
plot_models()
```

- Mercury and Saturn are symmetric about the rotation axis; both models contain only zonal terms.
- Earth and Jupiter are tilted dipoles with regional structure. The Ganymede model is a pure dipole.
- Uranus and Neptune have no clear dipole pattern: the quadrupole is as strong as the dipole.
- Mars has no global dynamo. Its magnetized crust is concentrated in the southern highlands.

Each map has its own colour scale, and pointed colorbar ends mark where colours saturate.
On Mars the strongest anomalies set the scale; narrow it to bring out weaker ones, or pass
`:full` to saturate nothing:

```@example plotting
plot_fieldmap(load_model("langlais2019"); colorrange = (-1100, 1100))
```

### Comparing Models

Pass `models` to choose the panels, and `colorrange` to share one scale. Jupiter before
Juno (VIP4) and after 9 (JRM09) and 33 (JRM33) orbits:

```@example plotting
models = load_model.(["vip4", "jrm09", "jrm33"])
plot_models(; models, colorrange = (-1.9e6, 1.9e6))
```

The patch of inward field just south of the equator, the Great Blue Spot, is absent from VIP4.

### Distance from the Planet

A term of degree ``n`` falls off as ``r^{-(n+2)}``, so small scales disappear first and the
dipole remains:

```@example plotting
let fig = Figure(size = (1000, 260)), model = load_model("jrm33")
    for (i, r) in enumerate((1.0, 1.5, 4.0))
        plot_fieldmap(fig[1, i], model; r, axis = (; title = "r = $r RJ"))
    end
    fig
end
```

### Change over Time

Time-varying models take a date. Earth's weak-field region, the South Atlantic Anomaly, has
deepened and moved west since 1965:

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

### Field Components

`idx` selects ``B_r`` (1), ``B_θ`` (2), ``B_φ`` (3) or any function of the field vector:

```@example plotting
let fig = Figure(size = (1000, 260), figure_padding = 24)
    for (i, idx) in enumerate((2, 3, norm))
        plot_fieldmap(fig[1, i], load_model("jrm33"); idx)
    end
    fig
end
```

### Projections

`dest` accepts any PROJ string. Tick labels are hidden because they collide with
curved outlines; show them with `axis = (; xticklabelsvisible = true, yticklabelsvisible = true)`.

```@example plotting
let fig = Figure(size = (1000, 260)), model = load_model("igrf2020")
    for (i, (title, dest)) in enumerate([
            "Robinson" => "+proj=robin",
            "Equal Earth" => "+proj=eqearth",
            "Plate carrée" => "+proj=eqc",
        ])
        plot_fieldmap(fig[1, i], model; dest, axis = (; title))
    end
    fig
end
```

### Tracing Field Lines (Jupiter)

`trace` from [GeoCotrans](https://github.com/JuliaSpacePhysics/GeoCotrans.jl) integrates
`du/ds = ±B̂(u)` along arc length. 

This reproduces the JRM33 panel of [JupiterMag's `PlotRhoZ` example](https://github.com/mattkjames7/JupiterMag#331-plotting):
8 field lines starting on the surface in the System III prime meridian (φ=0), traced both
directions to give closed footpoint-to-footpoint loops, then projected into the
`ρ`–`z` plane where `ρ = √(x² + y²)`.

```@example plotting
using OrdinaryDiffEqTsit5                     # any SciML solver works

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

`trace` keywords used above:

- `dir = ±1` — parallel / anti-parallel to **B**
- `rmin`, `rmax` — inner / outer termination radii in planetary radii
- `maxs` — maximum arc length (cuts off lines that wander)
