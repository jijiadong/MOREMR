MORE_MR <- function(ny, nx, nref, ldscore, Z, numCore = 2, two_study = TRUE) {
  if (!is_positive_integer_scalar(ny)) {
    stop("'ny' must be one positive integer GWAS sample size.", call. = FALSE)
  }
  if (!is_positive_integer_scalar(nref)) {
    stop("'nref' must be one positive integer reference-panel sample size.", call. = FALSE)
  }
  if (!is.numeric(nx) || is.object(nx) || !is.null(dim(nx)) || !length(nx) ||
      any(!is.finite(nx)) || any(nx <= 0)) {
    stop("'nx' must be a numeric vector of positive, finite exposure GWAS sample sizes.",
         call. = FALSE)
  }
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z))) {
    stop("'Z' must be a finite numeric matrix.", call. = FALSE)
  }
  if (nrow(Z) < 2L || ncol(Z) != length(nx) + 1L) {
    stop("'Z' needs at least two SNP rows, one outcome column, and one column per exposure.",
         call. = FALSE)
  }
  if (!is.numeric(ldscore) || is.object(ldscore) || !is.null(dim(ldscore)) ||
      length(ldscore) != nrow(Z) || any(!is.finite(ldscore)) ||
      any(ldscore <= 0)) {
    stop("'ldscore' must contain one positive, finite score per row of 'Z', in the same order.",
         call. = FALSE)
  }
  if (min(ldscore) == max(ldscore)) {
    stop("'ldscore' must vary across SNPs for the initialization regressions.",
         call. = FALSE)
  }
  if (!is_positive_integer_scalar(numCore)) {
    stop("'numCore' must be one positive integer.", call. = FALSE)
  }
  if (!identical(two_study, TRUE)) {
    stop("'two_study' must be TRUE. This implementation uses independent GWAS sampling errors.",
         call. = FALSE)
  }

  omr_update_EM_JAB(ny, nx, nref, ldscore, Z, as.integer(numCore), two_study)
}

is_positive_integer_scalar <- function(x) {
  is.numeric(x) && !is.object(x) && is.null(dim(x)) && length(x) == 1L &&
    is.finite(x) && x >= 1 && x <= .Machine$integer.max && x == trunc(x)
}
