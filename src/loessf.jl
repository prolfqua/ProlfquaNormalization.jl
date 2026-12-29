# Unweighted fast cyclic loess. For each sorted sample, the neighbourhoods and
# interpolation points stay fixed for all four robust LOWESS passes.
function local_line(x::Vector{Float64}, y::Vector{Float64}, i::Int, left::Int, right::Int,
                    robustness::Vector{Float64}, weights::Vector{Float64})
    radius = max(x[i] - x[left], x[right] - x[i])
    last = searchsortedlast(x, x[i] + 0.999 * radius)
    total = 0.0
    for j in left:last
        d = abs(x[j] - x[i])
        k = d <= 0.001 * radius ? 1.0 : d > 0.999 * radius ? 0.0 : (1 - (d / radius)^3)^3
        weights[j] = k * robustness[j]
        total += weights[j]
    end
    total > 0 || return y[i]
    centre = 0.0
    for j in left:last
        weights[j] /= total
        centre += weights[j] * x[j]
    end
    variance = sum(j -> weights[j] * (x[j] - centre)^2, left:last)
    slope = sqrt(variance) > 0.001 * (x[end] - x[1]) ? (x[i] - centre) / variance : 0.0
    sum(j -> weights[j] * (1 + slope * (x[j] - centre)) * y[j], left:last)
end

function smooth_difference(x::Vector{Float64}, y::Vector{Float64}, span::Float64)
    n = length(x)
    n == 1 && return copy(y)
    width = clamp(floor(Int, span * n + 1e-7), 2, n)
    delta = 0.01 * (x[end] - x[1])
    fitted, weights, robustness = similar(y), similar(y), ones(n)
    for pass in 1:4
        left, last, i = 1, 0, 1
        while i <= n
            while left + width <= n && x[i] - x[left] > x[left + width] - x[i]
                left += 1
            end
            fitted[i] = local_line(x, y, i, left, left + width - 1, robustness, weights)
            for j in (last + 1):(i - 1)
                t = (x[j] - x[last]) / (x[i] - x[last])
                fitted[j] = t * fitted[i] + (1 - t) * fitted[last]
            end
            last = searchsortedlast(x, x[i])
            fitted[i:last] .= fitted[i]
            i = max(last + 1, searchsortedlast(x, x[i] + delta))
        end
        pass == 4 && break
        errors = abs.(y .- fitted)
        cutoff = 6 * median(errors)
        cutoff < 1e-7 * mean(errors) && break
        for j in eachindex(errors)
            d = errors[j]
            robustness[j] = d <= 0.001 * cutoff ? 1.0 : d > 0.999 * cutoff ? 0.0 : (1 - (d / cutoff)^2)^2
        end
    end
    fitted
end

"Three fast cyclic loess passes on a log2 matrix with limma's adaptive span."
function normalize_loessf(x::AbstractMatrix)
    result = intensities(x)
    span = min(1.0, 0.3 + 0.7 * (50 / size(result, 1))^(1 / 3))
    for _ in 1:3
        reference = [sum(v -> isnan(v) ? 0.0 : v, row) / count(isfinite, row) for row in eachrow(result)]
        for sample in eachcol(result)
            obs = findall(isfinite, sample)
            ids = obs[sortperm(reference[obs])]
            r = reference[ids]
            sample[ids] .-= smooth_difference(r, sample[ids] .- r, span)
        end
    end
    result
end
