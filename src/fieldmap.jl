"""
    fieldmap(model[, t]; frame = frame(model), r = 1.0, nlat = 181, nlon = 361)

Longitudes `lons` and latitudes `lats` in degrees, and the `(nlon, nlat)` matrix `B` of
field vectors `[Bᵣ, Bθ, Bφ]` in nT at radial distance `r` [planetary radii].
Time-varying models such as `IGRF()` need `t`; composite models with differing
native frames need `frame`.

```julia
(; lons, lats, B) = fieldmap(IGRF(), Date(2020))
Br = getindex.(B, 1)            # or `norm.(B)`
```
"""
fieldmap(model, t; kw...) = fieldmap(at(model, t); kw...)

function fieldmap(model; frame = nothing, r = 1.0, nlat = 181, nlon = 361)
    f = @something frame GeoCotrans.frame(model) throw(
        ArgumentError("model has no common native frame; specify `frame` for the map")
    )
    lons = range(-180, 180, length = nlon)
    lats = range(-90, 90, length = nlat)
    B = model(SphericalGrid(f, r, deg2rad.(90 .- lats), deg2rad.(lons)))
    return (; lons, lats, B = permutedims(B))
end
