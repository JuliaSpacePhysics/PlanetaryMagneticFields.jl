module PlanetaryMagneticFields

using LinearAlgebra
using TOML
using Dates
import GeoCotrans
using GeoCotrans: Frame, GEO, SphericalPoint, Cartesian3, Spherical, frame
using GeoCotrans: GaussCoefficients, SphericalHarmonicModel, IGRF, at, trace

include("planets.jl")
include("data.jl")
include("coefficients.jl")
include("fieldmap.jl")
include("api.jl")

export load_model, available_models, model_info, fieldmap
export trace

export JRM09, JRM33, IGRF
export GEO, S3RH, MercuryFixed, MarsFixed, SaturnFixed, ULS, NLS, GanymedeFixed
export SphericalPoint, Cartesian3, Spherical, frame, at

export plot_fieldmap, plot_fieldmap!, plot_models

end
