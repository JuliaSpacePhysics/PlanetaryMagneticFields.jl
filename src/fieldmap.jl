fieldmap(model, t; kw...) = fieldmap(at(model, t); kw...)

function fieldmap(model; frame = nothing, r = 1.0, nlat = 181, nlon = 361)
    f = @something frame GeoCotrans.frame(model) throw(
        ArgumentError("model has no common native frame; specify `frame` for the map")
    )
    lons = range(-180, 180, length = nlon)
    lats = range(-90, 90, length = nlat)
    B = at(model; from = (f, Spherical))
    return (; lons, lats, B = B.(r, deg2rad.(90 .- lats'), deg2rad.(lons)))
end
