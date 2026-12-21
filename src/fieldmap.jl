fieldmap(model, t; kw...) = fieldmap(at(model, t); kw...)

function fieldmap(model; r = 1.0, nlat = 180, nlon = 360)
    lons = range(-180, 180, length = nlon)
    lats = range(-90, 90, length = nlat)
    B = at(model; from = (frame(model), Spherical))
    return (; lons, lats, B = B.(r, deg2rad.(90 .- lats'), deg2rad.(lons)))
end
