library(MOREMR)
data(moremr_example)

inputs <- with(moremr_example, list(ny = ny, nx = nx, nref = nref,
                                   ldscore = ldscore, Z = Z, numCore = 1L))
set.seed(moremr_example$fit_seed)
fit <- do.call(MORE_MR, inputs)
stopifnot(identical(names(fit), c("alpha", "sigma_beta", "sigma_gamma",
                                 "se", "z_stat", "pvalue")),
          all(is.finite(unlist(fit))), length(fit$alpha) == 2L,
          all(fit$se > 0), all(fit$pvalue >= 0 & fit$pvalue <= 1))

expect_input_error <- function(overrides, label) {
  invalid <- utils::modifyList(inputs, overrides)
  result <- tryCatch(do.call(MORE_MR, invalid), error = identity)
  stopifnot(inherits(result, "error"),
            grepl(paste0("'", label, "'"), conditionMessage(result), fixed = TRUE))
}

expect_input_error(list(ny = 2.5), "ny")
expect_input_error(list(nx = c(NA_real_, 1)), "nx")
expect_input_error(list(nref = 0), "nref")
expect_input_error(list(ldscore = inputs$ldscore[-1L]), "ldscore")
expect_input_error(list(ldscore = rep(1, nrow(inputs$Z))), "ldscore")
expect_input_error(list(Z = inputs$Z[, 1:2]), "Z")
expect_input_error(list(numCore = 0L), "numCore")
expect_input_error(list(two_study = FALSE), "two_study")
