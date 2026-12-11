# From the repository root, run Rscript examples/quick_start.R . to install
# from the checkout first. Omit the path to use the installed package.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
  stop("Usage: Rscript examples/quick_start.R [package source directory or archive]")
}
if (length(args) == 1L) {
  install.packages(args[[1L]], repos = NULL, type = "source")
}

library(MOREMR)
data(moremr_example)
set.seed(moremr_example$fit_seed)

fit <- with(moremr_example, MORE_MR(ny, nx, nref, ldscore, Z, numCore = 1L))
results <- data.frame(
  exposure = names(moremr_example$nx),
  alpha = fit$alpha,
  se = fit$se,
  pvalue = fit$pvalue
)
print(results, row.names = FALSE, digits = 5)
