# PlanetaryMagneticFields.jl

[![DOI](https://zenodo.org/badge/1140943453.svg)](https://doi.org/10.5281/zenodo.18428922)

Spherical harmonic models of planetary **internal** magnetic fields (Mercury, Earth, Mars, Jupiter, Saturn, Uranus, Neptune, Ganymede).

## Quick Start

```julia
using Pkg; Pkg.add(["PlanetaryMagneticFields", "CairoMakie", "GeoMakie"])
using PlanetaryMagneticFields

available_models(:jupiter)
# Load JRM33 at its recommended default degree (13; pass `degree = :full` for stored 30)
model = load_model("jrm33")

# Evaluate at 1.5 RJ, 20°N planetocentric latitude, 120°W longitude
r, θ, φ = 1.5, deg2rad(90 - 20), mod2pi(-deg2rad(120))
B = model(SphericalPoint(S3RH, r, θ, φ))  # [Bᵣ, Bθ, Bφ] in nT (outward, southward, eastward)

# Cartesian input (output follows input format unless `to` is given)
model(S3RH(1.0, 0.5, 0.5))
model(S3RH(1.0, 0.5, 0.5); to = Spherical)

# Or bind the input convention once for repeated calls
B_sph = at(model; from = (S3RH, Spherical))
B_sph(r, θ, φ)
positions = [(r, θ, φ), (2.0, π/2, 0.0)]
B = B_sph.(positions)

# Time-varying Earth model (IGRF-14, 1965–2030)
using Dates

igrf = IGRF()
igrf(SphericalPoint(GEO, r, θ, φ), DateTime(2020))

# Field vectors on a 1° lon-lat grid (degrees)
(; lons, lats, B) = fieldmap(model; r = 1.0)
Br = getindex.(B, 1)

# Maps with a Makie backend; also `plot_fieldmap!(ax, model)` and `plot_models()`
using CairoMakie, GeoMakie
plot_fieldmap(model)
```

## Choosing a frame

Use `S3RH` for Jupiter (right-handed System III, 1965, east longitude) and `GEO`
for Earth. For other bodies, use `frame(model)` (or the qualified
constant, e.g. `PlanetaryMagneticFields.ULS` for Uranus).
Positions are measured from the planet center in units of `model.radius` (km), which is the same for all models of a body.

- [Models & catalog](docs/src/models.md#available-models): all 86 bundled models, default/stored degrees, and reference radii.
- [Coordinate conventions](docs/src/models.md#coordinate-systems): spherical/Cartesian definitions — check before using spacecraft data.
- [Examples](docs/src/examples.md): field maps, plotting, and [field-line tracing](docs/src/examples.md#field-line-tracing) (`trace`).
- [API Reference](docs/src/api.md): full reference.

## Elsewhere

- [libinternalfield](https://github.com/mattkjames7/libinternalfield) / [JupiterMag](https://github.com/mattkjames7/JupiterMag): C++/Python internal field models (primary coefficient source)
- [planetMagFields](https://github.com/AnkitBarik/planetMagFields): Python planetary magnetic field models & visualization (source for Mercury `wardinski2019` ([Wardinski et al. 2019](https://doi.org/10.1029/2018JE005835)) and Saturn `cassini11+` ([Cao et al. 2020](https://doi.org/10.1016/j.icarus.2019.113541)))
- [PSH](https://github.com/rjwilson-LASP/PSH) & [MOP community code](https://lasp.colorado.edu/mop/missions/juno/community-code/): planetary spherical harmonics & Juno community code
- [TsyganenkoModels.jl](https://github.com/JuliaSpacePhysics/TsyganenkoModels.jl): Earth magnetospheric field models (Julia)
- [Saturn-Mag-Model](https://github.com/NASA-Planetary-Science/Saturn-Mag-Model): Cassini empirical Saturn magnetospheric model (Fortran)
- [POT3D](https://github.com/predsci/POT3D): solar coronal potential field solver
- [SHTns](https://bitbucket.org/nschaeff/shtns/src/master/) / [SHTns.jl](https://github.com/fgerick/SHTns.jl): fast spherical harmonic transforms (C/Julia)
