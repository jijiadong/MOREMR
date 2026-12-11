\name{moremr_example}
\alias{moremr_example}
\docType{data}
\title{Synthetic MORE-MR Summary Statistics}
\description{
A synthetic summary-statistics dataset with 400 SNPs, one outcome and two
exposures for demonstrating \code{MORE_MR()}.
}
\usage{data(moremr_example)}
\format{
A list with components \code{ny} (outcome GWAS sample size), \code{nx}
(two exposure GWAS sample sizes), \code{nref} (reference sample size),
\code{ldscore} (400 synthetic LD scores), \code{Z} (400 by 3 signed
Z-score matrix with the outcome first), \code{alpha} (the two effects used
to generate the data), \code{data_seed} (data generation seed), and
\code{fit_seed} (seed for the example analysis).
}
\details{
The example draws independent SNP effects and sampling errors from Gaussian
distributions. The variance of the SNP effects varies with the synthetic LD
score. The outcome combines the two exposures' effects and a simulated
pleiotropic effect.
}
\keyword{datasets}
