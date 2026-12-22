# PlanetaryMagneticFields.jl

[![DOI](https://zenodo.org/badge/1140943453.svg)](https://doi.org/10.5281/zenodo.18428922)

**A unified framework for planetary magnetic field modeling in Julia.**

PlanetaryMagneticFields.jl provides easy access to spherical harmonic models of planetary magnetic fields.

## Quick Start

```julia
using Pkg; Pkg.add("PlanetaryMagneticFields")
using PlanetaryMagneticFields

models = available_models()
# Load a Jupiter magnetic field model by unique name
model = load_model(:JRM33; degree=13)
# Or use the convenience accessor
model = JRM33(degree=13)

# Evaluate the field at a position (1.5 Jupiter radii, 45° colatitude, 0° longitude)
r, θ, φ = 1.5, π/4, 0.0
B = model(SphericalPoint(S3RH, r, θ, φ))  # [B_r, B_θ, B_φ] in nT

# Or bind the input convention once for repeated calls
B_sph = at(model; from = (S3RH, Spherical))
B_sph(r, θ, φ)
positions = [(r, θ, φ), (2.0, π/2, 0.0)]
B = B_sph.(positions)

# Time-Varying Models (i.e. IGRF for Earth)
using Dates

model = IGRF()
model(SphericalPoint(GEO, r, θ, φ), DateTime(2020))

# Field vectors on a lon-lat grid (degrees)
(; lons, lats, B) = fieldmap(JRM09(); r = 1.0)
Br = getindex.(B, 1)

# Maps with a Makie backend; also `plot_fieldmap!(ax, model)` and `plot_models()`
using CairoMakie, GeoMakie
plot_fieldmap(JRM09())
```

`model_info("jrm33")` returns the description and reference (JRM09 and JRM33 only).
`trace` follows field lines; see the [example](docs/src/examples.md#tracing-field-lines-jupiter).

## Choosing a frame

Use `S3RH` for Jupiter (right-handed System III, 1965, east longitude) and `GEO`
for Earth. For other bodies, use `frame(model)` (or the qualified
constant, e.g. `PlanetaryMagneticFields.ULS` for Uranus).

`available_models(:jupiter)` lists the names accepted by `load_model`.
For coordinates already in the model's frame, use `frame(model)` and divide distances in km by `model.radius`. 
See [coordinate conventions](docs/src/index.md#coordinate-systems) before using spacecraft data.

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