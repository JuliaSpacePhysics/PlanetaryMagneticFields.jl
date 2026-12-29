# Changelog

## [Unreleased]

## [0.3.0] - 2026-12-29

### Breaking

- **GeoCotrans 0.4 & frames**: positions must carry a frame (`model(SphericalPoint(S3RH, r, θ, φ))`, `model(S3RH(x, y, z))`, or bind with `at(model; from = ...)`). Per-body frames replace `PlanetFrame` (`S3RH`, `GEO` exported; `MercuryFixed`, `MarsFixed`, `SaturnFixed`, `ULS`, `NLS`, `GanymedeFixed`, `Cartesian3` public). `getcsys` → `frame`. Unitful positions removed (divide by `model.radius`). Evaluations return `FrameVector`.
- **Model loading**: `load_model(body, name)` → `load_model(name)`; `max_degree` → `degree` (default `:recommended`: JRM33 = 13, JRM09 = 10, Cassini11 = 11; `:full` for all stored degrees; `nothing` throws); `use_cache` and coefficient caching removed.
- **Removed APIs**: `JRM09`, `JRM33`, `model_info`, `degree(model)`, `order(model)` — use `load_model` and model fields (`model.degree`, `model.order`, `model.radius`, `frame(model)`).
- **`fieldmap`**: returns `(; lons, lats, B)` with axes in degrees instead of `LazyFieldMap` (`LazyFieldMap`, `θs`, `φs` removed); `r` is keyword-only; default grid is `nlat = 181, nlon = 361` (1°).

### Added

- `fieldmap`, `plot_fieldmap`, and `plot_fieldmap!` accept a time argument for time-varying models (e.g. `IGRF()`) and a `frame` keyword.
- Readable field-map defaults: red-outward `Reverse(:RdBu)` / `:viridis`, 4-rms color clipping (`colorrange = :full` for full range), and hidden tick labels.

### Fixed

- Reference-radius scaling for O4, O6, SHA, U17EV, V117EV, VIP4, VIT4, and all Mars models (Mars radius 3393.5 km, was 3389.5 km). Recompute prior results from these models.

## [0.2.0] - 2026-05-16

### Changed

- **Breaking**: `fieldmap` now returns a lazy `LazyFieldMap <: AbstractMatrix{SVector{3,Float64}}` instead of an `AxisKeys.KeyedArray` and no longer accepts the `idx` kwarg. Each element is `[Br, Bθ, Bφ]`, computed on access — projecting via `getindex.(field, 1)` or `norm.(field)` materializes only the requested component. Recover axes via `field.lons` and `field.lats` (degrees).
- Removed `AxisKeys` and `StaticArrays` as hard dependencies.


[unreleased]: https://github.com/JuliaSpacePhysics/PlanetaryMagneticFields.jl/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/JuliaSpacePhysics/PlanetaryMagneticFields.jl/releases/tag/v0.3.0
[0.2.0]: https://github.com/JuliaSpacePhysics/PlanetaryMagneticFields.jl/releases/tag/v0.2.0
