module PlanetaryMagneticFields

using LinearAlgebra
using TOML
import GeoCotrans
using GeoCotrans: Frame, GEO, SphericalPoint, SphericalGrid, Cartesian3, Spherical, frame
using GeoCotrans: GaussCoefficients, SphericalHarmonicModel, IGRF, at, trace

include("planets.jl")
include("data.jl")
include("coefficients.jl")
include("fieldmap.jl")
include("api.jl")

export load_model, available_models, model_info, fieldmap
export trace

export JRM09, JRM33, IGRF
export GEO, S3RH
export SphericalPoint, Spherical, frame, at

export plot_fieldmap, plot_fieldmap!, plot_models

VERSION >= v"1.11" && eval(Meta.parse(
    "public Cartesian3, MercuryFixed, MarsFixed, SaturnFixed, ULS, NLS, GanymedeFixed"
))

end
