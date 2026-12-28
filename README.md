# PlanetaryMagneticFields.jl

[![DOI](https://zenodo.org/badge/1140943453.svg)](https://doi.org/10.5281/zenodo.18428922)

Spherical harmonic models of planetary **internal** magnetic fields (Mercury, Earth, Mars, Jupiter, Saturn, Uranus, Neptune, Ganymede).

## Quick Start

```julia
using Pkg; Pkg.add("PlanetaryMagneticFields")
using PlanetaryMagneticFields

available_models(:jupiter)
# Load JRM33 at its recommended default degree (13; pass `degree = :full` for stored 30)
model = load_model("jrm33")

# Evaluate at 1.5 RJ, 20°N planetocentric latitude, 120°W longitude
r, θ, φ = 1.5, deg2rad(90 - 20), mod2pi(-deg2rad(120))
B = model(SphericalPoint(S3RH, r, θ, φ))  # [Bᵣ, Bθ, Bφ] in nT (outward, southward, eastward)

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
- [Examples](docs/src/examples.md): field maps, plotting, and [field-line tracing](docs/src/examples.md#tracing-field-lines-jupiter) (`trace`).
- [API Reference](docs/src/api.md): full reference.

## Elsewhere

- [MOP community code](https://lasp.colorado.edu/mop/missions/juno/community-code/): community code that may be useful to the wider Jovian community
- [planetMagFields](https://github.com/AnkitBarik/planetMagFields): access and analyze information about magnetic fields of planets in our solar system and visualize them in both 2D and 3D
- [JupiterMag](https://github.com/mattkjames7/JupiterMag): Python wrapper for a collection of Jovian magnetic field models written in C++ (see libjupitermag).
- [PSH](https://github.com/rjwilson-LASP/PSH): Planetary Spherical Harmonics community code
- [TsyganenkoModels.jl](https://github.com/JuliaSpacePhysics/TsyganenkoModels.jl): Tsyganenko's models for Earth's magnetosphere
- [Saturn-Mag-Model](https://github.com/NASA-Planetary-Science/Saturn-Mag-Model): FORTRAN source code for a Saturnian magnetospheric empirical magnetic field model derived from Cassini magnetometer data
- [POT3D](https://github.com/predsci/POT3D): High Performance Potential Field Solver to approximate the solar coronal magnetic field using observed photospheric magnetic fields as a boundary condition
- [SHTns](https://bitbucket.org/nschaeff/shtns/src/master/) & [SHTns.jl](https://github.com/fgerick/SHTns.jl): A high performance library for Spherical Harmonic Transform written in C

### Data sources

- [libinternalfield](https://github.com/mattkjames7/libinternalfield): a C++ library for various internal magnetic field models
- [planetMagFields](https://github.com/AnkitBarik/planetMagFields): Mercury `wardinski2019` ([Wardinski et al. 2019](https://doi.org/10.1029/2018JE005835)) and Saturn `cassini11+` ([Cao et al. 2020](https://doi.org/10.1016/j.icarus.2019.113541))
