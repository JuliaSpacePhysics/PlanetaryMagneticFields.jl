```@meta
CurrentModule = PlanetaryMagneticFields
```

# Comparison

Comparison with [`JupiterMag`](https://github.com/mattkjames7/JupiterMag):

```@example comparison
using PythonCall
using PlanetaryMagneticFields
using Chairmarks
@py import JupiterMag as jm

r, θ, φ = 1.5, deg2rad(90 - 20), mod2pi(-deg2rad(120))
jm.Internal.Config(Model = "jrm33", CartesianIn = false, CartesianOut = false)

Br, Bt, Bp = jm.Internal.Field(r, θ, φ)
B_py = pyconvert(Vector{Float64}, [Br[0], Bt[0], Bp[0]])
model = load_model("jrm33")  # default degree 13 matches JupiterMag
p = SphericalPoint(S3RH, r, θ, φ)
B = model(p)
@assert B_py ≈ Vector(B)
@b $model($p), jm.Internal.Field($r, $θ, $φ)
```
