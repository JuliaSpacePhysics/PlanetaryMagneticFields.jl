# Each line is `g|h n m value`; `#Rscale` = body radius / published radius.
function load_coefficients(filepath)
    rscale = 1.0
    entries = Tuple{Bool, Int, Int, Float64}[]
    for line in eachline(filepath)
        startswith(line, "#Rscale") && (rscale = parse(Float64, split(line)[2]))
        (isempty(line) || startswith(line, '#')) && continue
        kind, n, m, value = split(line)
        kind in ("g", "h") || error("Unexpected coefficient type $kind in $filepath")
        push!(entries, (kind == "g", parse(Int, n), parse(Int, m), parse(Float64, value)))
    end
    isempty(entries) && error("No coefficients in $filepath")

    dims = (maximum(e -> e[2], entries) + 1, maximum(e -> e[3], entries) + 1)
    g, h = zeros(dims), zeros(dims)
    for (is_g, n, m, value) in entries
        # Degree n decays as r^(-n-2).
        (is_g ? g : h)[n + 1, m + 1] = value * rscale^(-n - 2)
    end
    return GaussCoefficients(g, h)
end
