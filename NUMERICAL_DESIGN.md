# Numerical experiment design

Both studies use **100 training and 100 test observations per dataset**.
Publication uses **50 replications per setting**; development uses **3** to
exercise the workflow. Development defaults to every setting and the same
calibration grids, not a selectively smaller scientific design.

| Study | Setting | Calibration sizes |
|---|---|---|
| I | Balanced, eta=0 | 0, 20, 50 |
| I | Balanced, eta=1 | 0, 20, 50 |
| II | Primary q=2 | 50 |
| II | Primary q=4 | 0, 20, 50, 80 |
| II | Logistic misspecification q=4 | 50 |

Five settings, 12 setting–calibration combinations: **600 publication
EIV-GP fits** or **36 development EIV-GP fits**, before other methods.
This uses 250 publication datasets or 15 development datasets across settings.
The three standalone competitors require 750 publication fits or 45 development
fits before cache reuse; they do not refit for different calibration sizes.
Publication selects replication IDs 1–50 from compatible frozen collections;
any existing replications 51–100 remain stored but are not selected.
Each calibration set is nested within the same training dataset.
Study II has two latent dimensions; q counts ordinal proxies. Its primary
q=2 measurement mechanism is ordinal-probit, as assumed by the fitted model.

The paper uses four chains with 20,000 initial iterations and 5,000 warmup
iterations per chain. Study I extends fits as needed for the monitored targets.
Study II uses fixed-budget primary fits. The [Study I guide](paper/study1-README.md)
and [Study II guide](paper/study2-README.md) give the commands and diagnostic criteria.

## Additional comparisons

Categorical-only UC-GP, LVGP and EzGP use all training responses and ordinal
levels. Their complete-case versions fit the response model to the calibrated
records. Study I evaluates these comparisons in both regimes. Study II evaluates
them in the Gaussian four-proxy setting. Both use calibration sizes 20 and 50.

Study II compares FULL and CUT on 28 datasets at calibration size 20 and 14 at
size 50. The [pair manifest](paper/manifests/study2/feedback-pairs.csv) records
the included datasets. Use the [numerical workflow](paper/numerical-README.md)
for setup, fitting, scoring and saved-result diagnostics.
