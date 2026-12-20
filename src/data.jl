function _available_models(path)
    data_dir = pkgdir(@__MODULE__, "data/coeffs", string(path))
    files = readdir(data_dir)
    # Extract model names from .dat files
    models = [splitext(f)[1] for f in files if endswith(f, ".dat")]
    return sort(models)
end

available_models(body) = _available_models(_body(body))
available_models() = reduce(vcat, available_models(body) for body in keys(BODIES))
