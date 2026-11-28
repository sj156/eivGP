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

## Estimate the response function, impute inputs, and predict

Suppose the response depends on a measured predictor `X` and a continuous
input `U`. All 30 observations have an ordinal proxy for `U` (low, medium, or
high), but only the first ten have an exact measurement. We simulate from a
known response function so we can check what the fit recovers.

```r
set.seed(1)
n <- 30L
f <- function(x, u) sin(2 * pi * x) + u
X <- cbind(x = runif(n))
U <- cbind(u = rnorm(n))
C <- cbind(proxy = 1L + findInterval(U[, 1], c(-0.5, 0.5)))
y <- f(X[, 1], U[, 1]) + rnorm(n, sd = 0.2)

U_obs <- U
U_obs[11:n, ] <- NA_real_
fit <- fit_eivgp(
  X, y, C, U_obs = U_obs, engine = "univariate", m_vec = 3L,
  n_iter = 500L, burn = 100L, n_chains = 4L, n_cores = 4L
)
```

**Estimate the response function.** Fix `U = 0` and vary `X`. The plot compares
the posterior mean of this slice with the known curve `f(x, 0)`.

```r
x <- seq(0, 1, length.out = 51)
surface <- predict_eivgp(
  fit, new_X = cbind(x = x), new_U = cbind(u = rep(0, length(x))),
  target = "surface", include_process_uncertainty = FALSE
)
matplot(x, cbind(colMeans(surface), f(x, 0)), type = "l", lty = 1:2,
        col = c("steelblue", "black"), xlab = "x", ylab = "f(x, 0)")
legend("bottomleft", c("Posterior mean", "True function"), lty = 1:2,
       col = c("steelblue", "black"), bty = "n")
```

**Impute missing inputs.** Compare the posterior median and 95% credible
interval for each of five training inputs with the value hidden from the fit.

```r
intervals <- function(draws) t(apply(draws, 2, quantile, c(0.025, 0.5, 0.975)))
rows <- 11:15
imputed <- impute_eivgp(fit, rows = rows)
cbind(row = rows, truth = U[rows, 1], intervals(imputed[, , 1]))
```

**Predict a new response.** At `X = 0.25`, compare the predictive median and
95% interval across the three proxy categories. The interval includes uncertainty
about `U` within the category and noise in the new response.

```r
proxy <- 1:3
predicted <- predict_eivgp(
  fit, new_X = cbind(x = rep(0.25, 3)), new_C = cbind(proxy = proxy),
  target = "response", seed = 2L
)
cbind(proxy = proxy, intervals(predicted))
```

The example uses short chains. For an analysis, use `diagnose_eivgp(fit)` to
check mixing for the quantities you report. See the [package guide](eivGP/README.md)
for saving and continuing fits.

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
| [Ocean](paper/README_ocean.md) | The paper uses the included 500-profile folds. A 200-profile fixture supports workflow checks. |
| [ADNI](paper/README_adni.md) | Requires authorized participant data. See the [ADNI data guide](data/adni/README.md). |
| [OAI](paper/README_oai.md) | Requires authorized participant data. See the [OAI data guide](data/oai/README.md). |
