# A single predictor and intercept. Huber weights, MAD scale and convergence as in MASS::rlm.
function weighted_line(r, y, w)
    total = sum(w)
    centre = sum(w .* r) / total
    level = sum(w .* y) / total
    dx = r .- centre
    slope = sum(w .* dx .* (y .- level)) / sum(w .* dx .^ 2)
    level - slope * centre, slope
end

function robust_line(r, y)
    intercept, slope = weighted_line(r, y, ones(length(r)))
    residual = y .- (intercept .+ slope .* r)
    for _ in 1:20
        scale = median(abs.(residual)) / 0.6745
        iszero(scale) && return intercept, slope
        weights = min.(1.0, 1.345 .* scale ./ abs.(residual))
        intercept, slope = weighted_line(r, y, weights)
        previous = residual
        residual = y .- (intercept .+ slope .* r)
        sum(abs2, residual .- previous) <= 1e-8 * max(1e-20, sum(abs2, previous)) && return intercept, slope
    end
    @warn "Robust line did not converge in 20 iterations."
    intercept, slope
end

function robust_normalize(x, differences)
    result = intensities(x)
    reference = map(observed_median, eachrow(result))
    for (j, sample) in enumerate(eachcol(result))
        obs = findall(isfinite, sample)
        r, y = reference[obs], sample[obs]
        allequal(r) && throw(ArgumentError("Need two distinct reference values for sample column $j."))
        a, b = robust_line(r, differences ? y .- r : y)
        if differences
            sample[obs] .= y .- (a .+ b .* r)
        else
            abs(b) < sqrt(eps()) && throw(ArgumentError("Zero RLR slope for sample column $j."))
            sample[obs] .= (y .- a) ./ b
        end
    end
    result
end

"Invert each sample's robust regression against the median log2 reference."
normalize_rlr(x::AbstractMatrix) = robust_normalize(x, false)
"Subtract a robust fit of log2 differences against the median log2 reference."
normalize_rlrma(x::AbstractMatrix) = robust_normalize(x, true)
