# Package development notes

| Original file | Package location | Role |
| --- | --- | --- |
| `OMR_update_JAB_EM_4.r` | `R/iteration.R`, `R/bootstrap.R` | Initialization, EM iteration, bootstrap aggregation, and jackknife-after-bootstrap inference. |
| `EMNR_update.cpp` | `src/EMNR_update.cpp` | The `EM_update` routine called by the R implementation. |
| Manuscript and Supplementary Note | `README.md`, `man/` | Method and input documentation. |

The package registers `EM_update` through `Rcpp::compileAttributes()`. Base R
parallel workers load the installed package. Serial execution uses the same
bootstrap and jackknife functions. The package includes synthetic
summary statistics for the quick start.

The supplied estimation code passes `two_study` through its R interface
and uses an identity matrix for the GWAS sampling-error covariance. The
public interface accepts `TRUE` for this case. The expression
`num_snp / num_per` in `EM_update` uses C++ integer division. The port
preserves that behavior. If a fractional reference-panel correction is
intended, assess a floating-point implementation against the manuscript
and rerun the relevant analyses before changing the package.

For the local comparison, the legacy R file was loaded from a temporary
copy with only its server paths redirected. Both implementations used the
same R environment, inputs, and seeds. Outputs `alpha`, `se`, `pvalue`,
`z_stat`, `sigma_beta`, and `sigma_gamma` were identical for one and two
exposures, including when the package ran in serial. The final random-number
generator state also matched.

## Third-party provenance

The supplied `EMNR_update.cpp` incorporates OMR code for the LD adjustment,
conditional moments and marginal likelihood. Compare lines 48–67 of the
pinned OMR source with lines 88–177 of `src/EMNR_update.cpp`. The MORE-MR
implementation extends the EM calculations to multiple exposures. The
package uses GPL version 2 or any later version, consistent with the
upstream license declaration. The package includes the GPL text and an
attribution notice in `inst/`.
[OMR source](https://github.com/wanglu205/OMR/blob/47bd93f695145e5c86dfb1be04d42d63199363e5/src/OMR.cpp#L48-L67) and
[OMR package metadata](https://github.com/wanglu205/OMR/blob/47bd93f695145e5c86dfb1be04d42d63199363e5/DESCRIPTION).

The installed dependencies used for verification, Rcpp 1.1.2 and
RcppArmadillo 15.8.0-1, both declare GPL (>= 2) in their package metadata.
Their packages are installed separately from CRAN.
