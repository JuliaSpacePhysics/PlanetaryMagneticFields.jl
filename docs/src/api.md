```@meta
CurrentModule = PlanetaryMagneticFields
```

# API Reference

```@index
```

```@autodocs
Modules = [PlanetaryMagneticFields]
```

## Re-exported from [GeoCotrans.jl](https://juliaspacephysics.github.io/GeoCotrans.jl/stable/)

| Symbol | Usage |
| --- | --- |
| `IGRF(; degree = 13, order = degree)` | Time-varying Earth main field (IGRF-14, interpolated `1965-01-01`–`2030-01-01`; throws outside). |
| `at(model[, t]; from = nothing)` | Bind `t` and/or input coordinate system once (caches frame rotation and packed coefficients) for repeated calls or broadcasting `field.(positions)`. |
| `trace(pos[, t], solver; model = IGRF(), dir = 1, from = nothing, rmin = 1.0, rmax = 10.0, maxs = 100.0, kw...)` | Integrate `du/ds = dir * B̂(u)` with any SciML ODE `solver` (e.g. `OrdinaryDiffEqTsit5.Tsit5()`). Returns an `ODESolution` with Cartesian positions `sol.u` in `frame(model)` (`model.radius` units) and arc length `sol.t`. |
| `SphericalPoint(frame, r, θ, φ)` | Spherical position `(r, θ colatitude [rad], φ east longitude [rad])` tagged with `frame`. |
| `Spherical`, `Cartesian3` | Coordinate representations for `from` / `to` keywords (e.g. `model(𝐫; to = Spherical)`). `Cartesian3` is public (not exported). |
| `frame(x)` | Native frame of a model or coordinate (`frame(model)`), or look up a frame by name. |
| `GEO` | Geocentric Geographic frame (`+z` north spin axis, `+x` Greenwich equator). |
