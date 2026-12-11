# MOREMR validation

Release `0.1.0` · 8 December 2026

## Independent installation

macOS Sequoia 15.2 on Apple Silicon, R 4.4.3, Apple clang 16, and R's BLAS
and LAPACK. Rcpp 1.1.2 and RcppArmadillo 15.8.0-1 were freshly installed
from CRAN sources. Each installation used a separate temporary R library.
The local R compiler configuration pointed to a missing Fortran installation.
A temporary user Makevars pointed the linker to the Fortran libraries
shipped with this R installation. The package Makevars and statistical
code were unchanged.

| Check | Result |
| --- | --- |
| `R CMD build` | Passed. |
| Source archive installation | Passed with the README command in a temporary working directory. |
| Installation from the repository root | Passed with the README command in an independent temporary library. |
| Fresh `Rscript --vanilla` | Both installations loaded. Package and dependency locations were checked. |
| Public help | `MORE_MR` is the sole exported function. Its help page and `moremr_example` rendered from both installations. |
| README three-exposure example | Both installed copies produced the same output as the README. |
| Full `R CMD check` | Status OK, including examples, tests and the PDF manual. Repository index queries were restricted during the check. CRAN dependency installation had already succeeded in the clean libraries. |
| Linux and Windows | Pending. The local verification used macOS. |
| GitHub installation | Pending publication of the repository. |

The archive and checkout installations were verified in separate paths
ending in `library-archive/MOREMR` and `library-checkout/MOREMR`. The
exact temporary installation paths, `sessionInfo()`, and console output
are retained with the development validation records.

## Synthetic equivalence

The three-exposure README dataset used 450 SNPs, seed 8133 for fitting,
500 bootstrap samples, two workers per implementation and identical
inputs. The comparison used the supplied legacy source with its three
file references redirected to local files and the independently installed
development build with the same statistical code. The paired runs ended
in the same random-number generator state.

| Result | Maximum absolute difference |
| --- | ---: |
| `alpha` | 0 |
| `se` | 0 |
| `pvalue` | 0 |
| `z_stat` | 0 |
| `sigma_beta` | 0 |
| `sigma_gamma` | 0 |

The validation covers package installation and synthetic examples.
