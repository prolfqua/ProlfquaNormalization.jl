"""
Matrix normalization for raw or log2 intensities. Rows are features, columns are samples.
Missing observations are NaN in the result. A measured zero participates in the calculation.
"""
module ProlfquaNormalization

using Statistics: mean, median

export normalization_factors, normalization_methods, normalize_tic, normalize_median, normalize_pqn
export normalize_rlr, normalize_rlrma, normalize_loessf

function intensities(x::AbstractMatrix)::Matrix{Float64}
    isempty(x) && throw(ArgumentError("Expected a nonempty matrix."))
    values = Float64.(coalesce.(x, NaN))
    any(isinf, values) && throw(ArgumentError("Intensities must be finite or missing."))
    any(col -> all(isnan, col), eachcol(values)) &&
        throw(ArgumentError("Every sample needs at least one observation."))
    values
end

function observed_median(x)
    v = filter(!isnan, x)
    isempty(v) ? NaN : median(v)
end

function check_divisor(values)
    bad = findall(x -> !isfinite(x) || x <= 0, values)
    isempty(bad) || throw(ArgumentError("No finite positive divisor for sample column(s) $(join(bad, ", "))."))
end

"""
    normalization_factors(x, method)

Return the raw sample divisors for "tic", "median" or "pqn". For PQN the divisor is
the product of the initial TIC divisor and the sample's median quotient.
"""
function normalization_factors(x::AbstractMatrix, method::AbstractString)
    raw = intensities(x)
    any(<(0), raw) && throw(ArgumentError("Raw intensities must be nonnegative."))
    method in ("tic", "median", "pqn") || throw(ArgumentError("Unknown factor method: $method"))
    level = method == "median" ? map(observed_median, eachcol(raw)) :
            [sum(x -> isnan(x) ? 0.0 : x, col) for col in eachcol(raw)]
    check_divisor(level)
    initial = level ./ median(level)
    check_divisor(initial)
    method == "pqn" || return (divisor = initial,)

    scaled = raw ./ initial'
    reference = map(observed_median, eachrow(scaled))
    reference[reference .== 0] .= NaN
    quotient = map(observed_median, eachcol(scaled ./ reference))
    divisor = initial .* quotient
    check_divisor(divisor)
    (; divisor, tic = initial, quotient)
end

normalize_raw(x, method) = coalesce.(x, NaN) ./ normalization_factors(x, method).divisor'

"Match the median sample total on the raw scale."
normalize_tic(x::AbstractMatrix) = normalize_raw(x, "tic")
"Match the median of sample medians on the raw scale."
normalize_median(x::AbstractMatrix) = normalize_raw(x, "median")
"Probabilistic quotient normalization of raw intensities."
normalize_pqn(x::AbstractMatrix) = normalize_raw(x, "pqn")

include("regression.jl")
include("loessf.jl")

entry(fun, scale, label) = (fun = fun, input_scale = scale, output_scale = scale, label = label)

"Matrix functions, their input and output scales and display labels, keyed by method name."
normalization_methods() = (
    tic = entry(normalize_tic, "raw", "TIC · Total ion current"),
    median = entry(normalize_median, "raw", "Median scaling"),
    pqn = entry(normalize_pqn, "raw", "PQN · Probabilistic quotient"),
    rlr = entry(normalize_rlr, "log2", "RLR · Robust linear regression"),
    rlrma = entry(normalize_rlrma, "log2", "RlrMA · Robust regression of differences"),
    loessf = entry(normalize_loessf, "log2", "LoessF · Fast cyclic loess"),
)

end
