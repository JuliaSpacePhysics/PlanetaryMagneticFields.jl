```@meta
CurrentModule = PlanetaryMagneticFields
```

# Models

## Available Models

| Body | `frame(model)` | `model.radius` (km) |
|------|-------|-------------|
| Mercury | `MercuryFixed` | 2,439.7 |
| Earth | `GEO` | 6,371.2 |
| Mars | `MarsFixed` | 3,393.5 |
| Jupiter | `S3RH` | 71,492.0 |
| Saturn | `SaturnFixed` | 60,268.0 |
| Uranus | `ULS` | 25,559.0 |
| Neptune | `NLS` | 24,764.0 |
| Ganymede | `GanymedeFixed` | 2,634.1 |

Numbers in parentheses give stored `(degree, order)`, preceded by the default degree of [`load_model`](@ref) where it is lower. Models marked `†` were published for a different radius and are rescaled on load (checked for Jupiter and Mars).

- **Mercury:** `anderson2012` (4, 0); `wardinski2019` (3, 3); `thebault2018m1`, `thebault2018m2`, `thebault2018m3` (5, 1); `uno2009` (8, 8); `uno2009svd` (2, 2); `anderson2010d`, `anderson2010dsha`, `anderson2010dts04`, `ness1975` (1, 1); `anderson2010q`, `anderson2010qsha`, `anderson2010qts04`, `anderson2010r` (2, 2).
- **Earth:** `igrf1900`–`igrf2025` (5-year steps; all 13, 13) are static single-epoch snapshots — passing `t` only drives frame transforms and does not update their coefficients (e.g. `load_model("igrf2020")(p, Date(2025))` still uses 2020 coefficients). Use `IGRF()` for time-varying evaluation.
- **Mars:** `langlais2019` (134, 134), `gao2021` (110, 110), `mh2014` (110, 110), `cain2003`† (90, 90). Crustal models; pass `degree` (e.g. `degree = 50`) for faster grid evaluation.
- **Jupiter:** `jrm33` (default 13, stored 30, 30; useful through 18; [Connerney et al. 2022](https://doi.org/10.1029/2021JE007055)); `jrm09` (default 10, stored 20, 20; [Connerney et al. 2018](https://doi.org/10.1002/2018GL077312)); `isaac` (10, 10); `vipal` (5, 5); `vip4`†, `vit4`† (4, 4); `p11a`, `o4`†, `o6`†, `sha`†, `u17ev`†, `v117ev`†, `gsfc13ev`, `gsfc15ev`, `gsfc15evs`, `jpl15ev`, `jpl15evs` (3, 3).
- **Saturn** (all zonal, `order = 0`): `cassini11+` (14, 0); `cassini11` (default 11, stored 12, 0); `cassini5` (5, 0); `cassini3`, `burton2009`, `p1184`, `p11as`, `soi`, `spv`, `v1`, `v2`, `z3` (3, 0).
- **Uranus:** `ah5` (4, 4); `gsfcq3` (2, 2); `gsfcq3full` (3, 3); `umoh` (16, 16).
- **Neptune:** `gsfco8` (3, 3); `gsfco8full` (8, 8); `nmoh` (16, 16).
- **Ganymede:** `weber2022dip` (1, 1); `weber2022quad` (2, 2); `kivelson2002a` (2, 2); `kivelson2002b`, `kivelson2002c` (1, 1).

## Coordinate Systems

- **Cartesian:** calling a frame on three numbers tags right-handed `(x, y, z)` in units of `model.radius`, with `+x` at `(θ = π/2, φ = 0)`.
- **Spherical:** `r = R_km / model.radius` (from planet center), planetocentric colatitude `θ = π/2 - lat` [rad] (`0` along `+z`), east longitude `φ = mod2pi(-λ_west)` [rad]; outputs `(Bᵣ, Bθ, Bφ)` [nT] point outward, southward (`-B_north`), and eastward.

For Jupiter, [`S3RH`](@ref) denotes [right-handed System III (1965)](https://github.com/rjwilson-LASP/PSH); [earlier models](https://ntrs.nasa.gov/citations/19810019490) use the same convention.

Two frames diverge from SPICE body-fixed frames (see the Garrett et al. references in each docstring before converting SPICE coordinates):

- Uranus ([`ULS`](@ref)): pole is opposite `IAU_URANUS` (latitudes change sign; longitude origin also differs).
- Neptune ([`NLS`](@ref)): prime meridian is offset 12° from `IAU_NEPTUNE`.
