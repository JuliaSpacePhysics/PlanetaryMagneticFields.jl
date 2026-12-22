_coeffs_path(parts...) = pkgdir(@__MODULE__, "data", "coeffs", parts...)

# Model name => body, from the coefficient files. Names are unique across bodies.
const MODEL_BODIES = let models = Dict{String, Symbol}()
    for body in keys(BODIES)
        dir = _coeffs_path(string(body))
        include_dependency(dir)
        for file in readdir(dir)
            name, ext = splitext(file)
            ext == ".dat" || continue
            haskey(models, name) && error("Duplicate model name: $name")
            models[name] = body
        end
    end
    models
end

"""
    available_models([body])

Names of all models, or of those for `body` (e.g. `:jupiter`).
"""
function available_models(body)
    key = _body(body)
    return sort!([name for (name, b) in MODEL_BODIES if b == key])
end

available_models() = sort!(collect(keys(MODEL_BODIES)))
