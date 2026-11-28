# Numerical paper replication

The [Study I guide](study1-README.md) and [Study II guide](study2-README.md) give the EIV-GP and competitor commands, the reported targets, and the saved-result reporting options. Both studies use 50 datasets per setting. Their paper workflows include the original categorical predictors and the complete-case comparisons. Study II also compares FULL and CUT on the 28 and 14 matched datasets at calibration sizes 20 and 50, respectively.

The study commands default to `--action=plan`. Use `--action=run` for fitting and `--action=report` for saved results. The default budget is 12 cores with four chains per EIV-GP fit. Set the BLAS library to one thread as shown in the [environment setup](../README.md#reproduce-the-paper). Defaults for data and fit outputs are under `~/eivGP-results`. Use `--data-root` and `--output` to specify other locations.

Use compatible frozen data and preserve the saved fits' provenance when resuming. For failure rates and accuracy conditional on diagnostic checks, supply the saved runs to the [convergence report](convergence-report.Rmd). Keep the two Study I regimes distinct when grouping results.
