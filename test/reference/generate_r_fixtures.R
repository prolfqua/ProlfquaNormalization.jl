# Run from the repository root with the standalone R package installed.
library(prolfquanormalization)
out <- "test/reference/fixtures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_matrix <- function(x, name) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}

# Nonlinear loading bias, an outlier, incomplete pairs and an entirely missing row.
set.seed(39)
r <- sample(seq(7, 21, length.out = 96))
x <- cbind(a = r, b = 2 + 0.8 * r, c = r + sin(r), d = 1.1 * r, e = r + cos(1.7 * r))
x <- x + rnorm(length(x), sd = 0.25)
x[1, 1] <- 26
x[2, ] <- NA
x[3:5, 2] <- NA
x[8:9, 4] <- NA
raw <- 2^x
save_matrix(raw, "raw")
methods <- normalization_methods()
for (name in names(methods)) {
  method <- methods[[name]]
  result <- method$fun(if (method$input_scale == "raw") raw else x)
  save_matrix(result, name)
}
pqn <- normalization_factors(raw, "pqn")
save_matrix(data.frame(
  sample = colnames(raw),
  tic = pqn$tic,
  median = normalization_factors(raw, "median")$divisor,
  quotient = pqn$quotient,
  pqn = pqn$divisor
), "divisors")
save_matrix(x - normalize_loessf(x), "loessf_trend")
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(out, "sessionInfo.txt"))
