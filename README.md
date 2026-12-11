# MORE-MR

## Overview

MORE-MR estimates the direct causal effects of multiple genetically related
exposures on a single outcome from GWAS summary statistics. Motivated by the
omnigenic architecture of complex traits, it uses LD scores to weight a
composite likelihood and can incorporate correlated variants. The model
accounts for horizontal pleiotropy. The `MOREMR` R package fits the model by
expectation-maximization, aggregates 500 bootstrap fits, and uses
jackknife-after-bootstrap inference.

![Figure 1. MORE-MR inputs, omnigenic model, estimation framework, and simulation design.](man/figures/moremr-overview.png)

The repository includes the R package sources, Figure 1, package tests, the
standalone script in `examples/`, and the development and validation notes
(`DEVELOPMENT.md` and `VALIDATION.md`). The R source installation archive
includes the package sources, this README, Figure 1, the license text and source attribution, help
pages, bundled synthetic data and package tests. The standalone script and
development and validation notes are repository files. The manuscript
analysis scripts and datasets are outside the scope of both distributions.

## Installation

Source installation requires a working R C++ toolchain and the BLAS, LAPACK
and Fortran runtime configured for your R installation. Install the package
dependencies from CRAN.

```r
install.packages(c("Rcpp", "RcppArmadillo"), repos = "https://cloud.r-project.org")
```

**From the source archive.** Run this command from the directory containing
the archive.

```r
install.packages("MOREMR_0.1.0.tar.gz", repos = NULL, type = "source")
```

**From the repository folder.** Run this command from the repository root.

```r
install.packages(".", repos = NULL, type = "source")
```

**From GitHub after publication.** The planned installation command is:

```r
install.packages("remotes")
remotes::install_github("jijiadong/MORE-MR")
library(MOREMR)
```

## Usage

```r
library(MOREMR)
?MORE_MR
```

```r
MORE_MR(ny, nx, nref, ldscore, Z, numCore = 2, two_study = TRUE)
```

## Arguments

| Argument | Description |
| --- | --- |
| `ny` | Positive integer sample size of the outcome GWAS. |
| `nx` | Positive, finite sample sizes of the exposure GWAS, ordered as the exposure columns in `Z`. |
| `nref` | Positive integer sample size of the reference panel used to estimate LD scores. |
| `ldscore` | One positive, finite LD score per SNP in the same order as the rows of `Z`. Scores must vary across SNPs. |
| `Z` | Numeric matrix of finite, signed marginal GWAS Z-scores, with at least two SNP rows. Put the outcome first, followed by one column per exposure. |
| `numCore` | Number of local workers. The default is 2. Use 1 for serial execution. |
| `two_study` | Set to `TRUE` for the implemented model with independent GWAS sampling errors. |

## Value

The function returns a list. Exposure-specific vectors follow the column order
of the exposures in `Z`.

| Field | Description |
| --- | --- |
| `alpha` | Direct causal-effect estimates, aggregated by the median over bootstrap estimates. |
| `se` | Jackknife-after-bootstrap standard errors. |
| `z_stat` | Test statistics, computed as `alpha / se`. |
| `pvalue` | Two-sided P values based on the standard normal distribution. |
| `sigma_beta` | SNP-count-scaled genetic-effect variance parameter for each exposure. |
| `sigma_gamma` | SNP-count-scaled horizontal pleiotropy variance parameter. |

For each variance parameter, MORE-MR averages the EM estimates from the
bootstrap fits with `na.rm = TRUE` and multiplies that mean by `nrow(Z)`,
the number of SNPs in the input.

## Example

Generate summary statistics for 450 synthetic SNPs, three exposures and one
outcome. Exposure effects and pleiotropic effects vary with the synthetic LD
scores. Set the seed again before fitting to reproduce the bootstrap samples.

```r
library(MOREMR)

set.seed(8132)
n_snp <- 450L
ny <- 110000L
nx <- c(X1 = 90000, X2 = 125000, X3 = 100000)
nref <- 300L
ldscore <- runif(n_snp, 1, 5)
alpha_true <- c(0.22, -0.15, 0.12)

ld_scale <- sqrt(ldscore + 1)
beta <- matrix(rnorm(n_snp * length(nx), sd = 0.007), nrow = n_snp) * ld_scale
pleiotropy <- rnorm(n_snp, sd = 0.004) * ld_scale
Zx <- sweep(beta, 2, sqrt(nx), "*") + matrix(rnorm(n_snp * length(nx)), nrow = n_snp)
Zy <- sqrt(ny) * (drop(beta %*% alpha_true) + pleiotropy) + rnorm(n_snp)
Z <- cbind(Y = Zy, Zx)
colnames(Z) <- c("Y", names(nx))

set.seed(8133)
fit <- MORE_MR(ny, nx, nref, ldscore, Z, numCore = 1L)
print(data.frame(exposure = names(nx), alpha = fit$alpha, se = fit$se,
                 pvalue = fit$pvalue), row.names = FALSE, digits = 5)
```

```text
 exposure     alpha       se     pvalue
       X1  0.180956 0.025851 2.5626e-12
       X2 -0.137202 0.028674 1.7114e-06
       X3  0.094956 0.026317 3.0843e-04
```

The installed package also includes a two-exposure example. Run
`example("MORE_MR", package = "MOREMR", ask = FALSE)` in R, or run
`Rscript examples/quick_start.R` from a repository checkout after installation.

## Data preparation

1. Start with per-SNP GWAS summary statistics for each exposure and the
   outcome. Harmonize effect alleles across the traits and the LD reference
   panel, and use a shared set of SNPs with unique identifiers.
2. Compute signed marginal Z-scores on the harmonized allele scale. Use
   `beta / SE` when the GWAS supplies effect estimates and standard errors.
3. Choose a fixed SNP order. Build `Z` by placing the outcome Z-scores in the
   first column and the exposure Z-scores in the remaining columns. Align LD
   scores to the same SNP order by identifier before passing the vector to
   `MORE_MR()`. Set `ny`, `nx` and `nref` from the corresponding GWAS and
   reference panel.
4. Verify the SNP identifiers and alleles before fitting. The function checks
   input dimensions and values. Allele harmonization, SNP selection, and LD
   score calculation are performed outside the package.

## Citation

Yuxin Zhao, Xueting Zhang, Zhongshang Yuan, and Jiadong Ji.
*MORE-MR: A Multivariable Mendelian Randomization Method for Robust Causal
Effect Estimation under an Omnigenic Genetic Effect Framework*. Manuscript.

## Contact

Jiadong Ji, corresponding author. [jiadong@sdu.edu.cn](mailto:jiadong@sdu.edu.cn)

## License

MORE-MR is licensed under the GNU General Public License, version 2 or any
later version. The C++ implementation includes code from OMR, which uses the
same license terms. [GPL text](inst/COPYING) · [Upstream attribution](inst/NOTICE)
