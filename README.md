# ProlfquaNormalization.jl

Normalize feature-by-sample matrices in Julia. The package depends only on Statistics and works independently of Prolfqua.jl. Numerical tests use fixed outputs from the [R implementation](https://github.com/prolfqua/prolfquanormalization).

## Install and use

```julia
using Pkg
Pkg.add(url = "https://github.com/prolfqua/ProlfquaNormalization.jl.git")

using ProlfquaNormalization
raw = [1 2 1; 2 4 2; 3 6 15]
normalization_factors(raw, "pqn")
normalize_pqn(raw)
```

| Input and output | Functions |
|---|---|
| Raw intensities | `normalize_tic`, `normalize_median`, `normalize_pqn` |
| Log2 intensities | `normalize_rlr`, `normalize_rlrma`, `normalize_loessf` |

Rows are features and columns are samples. Use `missing` or `NaN` for absent measurements. The result uses `NaN` for missing cells. Measured zeros participate in the calculations.

Loading this package alongside [Prolfqua.jl](https://github.com/prolfqua/prolfqua-jl) adds these six names to `list_normalization_methods()`. For example, use `transform_lfqdata(lfq; method = "pqn")` with raw LFQData. The LFQData interface treats raw zeros as non-detections and returns a log2 response.

## Tests

Run `julia --project=. -e 'using Pkg; Pkg.test()'` from the repository root. R is only needed to regenerate the reference data with `Rscript --vanilla test/reference/generate_r_fixtures.R`.
