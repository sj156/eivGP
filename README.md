# eivGP

`eivGP` is an R package for Gaussian process regression when some continuous inputs
are observed through ordinal proxies, such as low, medium, or high. When exact
measurements are available for a subset of observations, the model uses them
to calibrate the proxies. A single fit can estimate the response surface, impute
missing continuous inputs, and predict responses for new observations.

## Install from GitHub

With R 4.1 or later and the build tools for compiling R packages, run the
following in R.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("sj156/eivGP", subdir = "eivGP")
library(eivGP)
```

## Fit, impute, and predict

In this example, every observation has a numeric predictor `X`, a response
`y`, and an ordinal proxy `C` coded 1 to 3. Only the first ten observations
have a measured value of the continuous input `U`.

```r
set.seed(1)
n <- 30L
X <- cbind(x = runif(n))
U <- cbind(u = rnorm(n))
C <- cbind(proxy = 1L + findInterval(U[, 1], c(-0.5, 0.5)))
y <- sin(2 * pi * X[, 1]) + U[, 1] + rnorm(n, sd = 0.2)

U_obs <- U
U_obs[11:n, ] <- NA_real_
fit <- fit_eivgp(
  X, y, C, U_obs = U_obs, engine = "univariate", m_vec = 3L,
  n_iter = 500L, burn = 100L, n_chains = 4L, n_cores = 4L
)

imputed <- impute_eivgp(fit, rows = 11:15)
predicted <- predict_eivgp(fit, new_X = cbind(x = 0.25),
                           new_C = cbind(proxy = 2L), target = "response", seed = 2L)
quantile(predicted, c(0.025, 0.5, 0.975))
```

`imputed` contains posterior draws for the five missing inputs. The quantiles
summarize the predictive distribution for one new response. The example uses
short chains. For an analysis, use `diagnose_eivgp(fit)` to check mixing for the
quantities you report. See `?predict_eivgp` for surface estimates and the
[package guide](eivGP/README.md) for saving and continuing fits.

## Reproduce the paper

Clone this repository and run the commands below from its root. The paper
environment uses R 4.6.0 and Pandoc for HTML reports. The setup script restores
the locked dependencies and installs the package into `.r-library/`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript tools/setup_numerical.R
Rscript tools/setup_numerical.R --check
Rscript tools/study1-eivGP.R --action=plan --cores=12
```

The last command previews the Study I workload. Each guide gives the commands
to fit EIV-GP and its competitors and to rebuild reports from saved results.

| Analysis | Inputs |
| --- | --- |
| [Study I](paper/study1-README.md) | Simulated data with a thresholded continuous input |
| [Study II](paper/study2-README.md) | Two latent continuous inputs with multiple ordinal proxies |
| [Ocean](paper/README_ocean.md) | Prepared folds for the 200- and 500-profile cohorts are included |
| [ADNI](paper/README_adni.md) | Requires authorized participant data. See the [ADNI data guide](data/adni/README.md). |
| [OAI](paper/README_oai.md) | Requires authorized participant data. See the [OAI data guide](data/oai/README.md). |
