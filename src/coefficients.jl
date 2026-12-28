# Each line is `g|h n m value`; `#Rscale` = body radius / published radius; `#DefaultDegree` = recommended default degree.
function load_coefficients(filepath)
    rscale = 1.0
    degree = order = 0
    default_degree = nothing
    entries = Tuple{Bool, Int, Int, Float64}[]
    for line in eachline(filepath)
        startswith(line, "#Rscale") && (rscale = parse(Float64, split(line)[2]))
        startswith(line, "#DefaultDegree") && (default_degree = parse(Int, split(line)[2]))
        (isempty(line) || startswith(line, '#')) && continue
        kind, n_str, m_str, value = split(line)
        kind in ("g", "h") || error("Unexpected coefficient type $kind in $filepath")
        n, m = parse(Int, n_str), parse(Int, m_str)
        degree, order = max(degree, n), max(order, m)
        push!(entries, (kind == "g", n, m, parse(Float64, value)))
    end
    isempty(entries) && error("No coefficients in $filepath")

    g, h = zeros(degree + 1, order + 1), zeros(degree + 1, order + 1)
    for (is_g, n, m, value) in entries
        # Degree n decays as r^(-n-2).
        (is_g ? g : h)[n + 1, m + 1] = value * rscale^(-n - 2)
    end
    return (; coeffs = GaussCoefficients(g, h), default_degree)
end
