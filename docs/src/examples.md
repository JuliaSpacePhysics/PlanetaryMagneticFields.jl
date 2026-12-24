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

### Computing on multiple positions

```@example example
using PlanetaryMagneticFields

model = load_model("jrm09")
B_sph = at(model; from = (S3RH, Spherical))

# Evaluate at different positions
positions = [
    (1.5, 0.0, 0.0),      # North pole, 1.5 RJ
    (2.0, π/2, 0.0),      # Equator, 2 RJ
    (1.0, π/4, π/2),      # 45° colatitude, 90° longitude
]
B = B_sph.(positions)
```

### Computing on a Grid

You can compute field values over a latitude-longitude grid:

```@example example
# Compute field vectors at 1.5 planetary radii
(; lons, lats, B) = fieldmap(model; r=1.5, nlat=90, nlon=180)
Br = getindex.(B, 1)
# Field statistics
println("Br range: $(minimum(Br)) to $(maximum(Br)) nT")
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

Maps are centred on 0° longitude in the model's frame, with east longitude increasing to the
right. Tick labels are hidden because they collide with curved map outlines; show them with
`axis = (; xticklabelsvisible = true, yticklabelsvisible = true)`.

### Different Projections

Various map projections are supported via PROJ strings:

```@example plotting
model = load_model("igrf2020")

let fig = Figure(size=(1200, 400))
    sf1 = plot_fieldmap(fig[1, 1], model; axis=(; title="Mollweide"), dest="+proj=moll")
    sf2 = plot_fieldmap(fig[1, 2], model; axis=(; title="Robinson"), dest="+proj=robin")
    sf3 = plot_fieldmap(fig[1, 3], model; axis=(; title="Equal Earth"), dest="+proj=eqearth")
fig
end
```

### Plotting All Planets

Map the radial field (Bᵣ) at the surface of every planet with a model:

```@example plotting
plot_models()
```

The strongest crustal anomalies on Mars set its colour scale. Narrow the scale to bring out
weaker ones, at the cost of saturating the strongest:

```@example plotting
plot_fieldmap(load_model("langlais2019"); colorrange = (-1100, 1100), axis = (; title = "Mars"))
```

### Custom Multi-Planet Figures

You can create custom layouts with specific planets and models:

```@example plotting
# Giant planets comparison
planets = [
    (:Jupiter, "JRM09"),
    (:Saturn, "Cassini11"),
    (:Uranus, "AH5"),
    (:Neptune, "GSFCO8"),
]
models = load_model.(last.(planets))
```

```@example plotting
plot_models(; models = models[1:2])
```

```@example plotting
let fig = Figure()
    fpos = [(1, 1), (1, 2), (2, 1), (2,2)]
    for (idx, (planet, model_name)) in enumerate(planets)
        ax = GeoAxis(fig[fpos[idx]...];  title="$(planet) => $(model_name)")
        sf = plot_fieldmap!(ax, models[idx]; r=1.0)
    end
    Label(fig[0, :], "Giant Planet Magnetic Fields")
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

model = load_model("jrm33"; degree = 13)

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

### Different Field Components

Plot different components of the magnetic field:

```@example plotting
using LinearAlgebra: norm

model = load_model("jrm09")
let fig = Figure(; size=(600, 300))
    # Radial component
    plot_fieldmap(fig[1, 1], model; idx=1)
    # Field magnitude
    plot_fieldmap(fig[1, 2], model; idx=norm, colormap=:plasma)
    fig
end
```