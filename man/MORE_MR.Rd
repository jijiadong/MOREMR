\name{MORE_MR}
\alias{MORE_MR}
\title{Estimate Direct Causal Effects with MORE-MR}
\usage{
MORE_MR(ny, nx, nref, ldscore, Z, numCore = 2, two_study = TRUE)
}
\arguments{
  \item{ny}{Positive integer sample size of the outcome GWAS.}
  \item{nx}{Numeric vector of positive, finite GWAS sample sizes for the
  exposures, in the order of the exposure columns in \code{Z}.}
  \item{nref}{Positive integer sample size of the reference panel used to
  estimate the LD scores.}
  \item{ldscore}{Numeric vector of positive, finite LD scores in exactly the
  same SNP order as the rows of \code{Z}. The scores must vary across SNPs.}
  \item{Z}{Finite numeric matrix of signed marginal GWAS Z-scores, with
  one SNP per row, the outcome in the first column, and one column per
  exposure. Harmonize alleles across the GWAS and reference panel before
  constructing the matrix.}
  \item{numCore}{Number of local workers. Use \code{1} for serial execution.}
  \item{two_study}{Must be \code{TRUE}. This implementation uses independent
  GWAS sampling errors, as in the supplied estimation code.}
}
\description{
Fits an LD-score-weighted composite likelihood for one outcome and one or
more exposures. It uses expectation-maximization, 500 bootstrap fits, and
jackknife-after-bootstrap inference.
}
\details{
Use \code{set.seed()} before calling the function to reproduce the bootstrap
resamples. Effects are conditional on the other exposures supplied in \code{Z}.
The function expects harmonized summary statistics and precomputed LD scores.
}
\value{
A list containing \code{alpha} (median bootstrap causal effect estimates),
\code{se} (jackknife-after-bootstrap standard errors), \code{z_stat}
(test statistics), and \code{pvalue} (two-sided normal-reference P-values).
It also returns \code{sigma_beta} (exposure genetic-effect variance
parameters) and \code{sigma_gamma} (the horizontal pleiotropy variance
parameter). For each variance parameter, the function averages the bootstrap
EM estimates with \code{na.rm = TRUE} and multiplies the mean by \code{nrow(Z)},
the number of SNPs in the input. Exposure-specific vectors follow the column
order of the exposure Z-scores. A zero or missing standard error produces a
missing test statistic and P-value.
}
\examples{
data(moremr_example)
set.seed(moremr_example$fit_seed)
fit <- with(moremr_example, MORE_MR(ny, nx, nref, ldscore, Z, numCore = 1))
fit$alpha
}
