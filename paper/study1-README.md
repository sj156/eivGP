# Study I — One coarsened continuous input

When does measuring some training inputs help estimate the response within an ordinal level?
One continuous input `U` is recorded in six categories. Two response functions share the
same category means. At a fixed value of the observed predictor `X`, the response function varies within a category when
`eta=1` and is constant within it when `eta=0`. Across 50 paired simulations, the two
regimes share inputs, noise draws, and calibration sets. Each dataset has 100 training
and 100 test observations, with 0, 20, or 50 exact training inputs revealed in nested sets.

The study scores the response surface against the known function under within-category
variation, imputed inputs against withheld values, and predictions against new responses.
It also scores the mean response given `X` and the category. When there is within-category
variation, increasing calibration from 20 to 50 inputs reduces surface error by 43%.
When the category suffices, revealing 50 inputs increases predictive RMSE relative to zero calibration.

## Run the experiment

Use the [paper environment](../README.md#reproduce-the-paper) and run from the repository root.

```sh
Rscript tools/study1-eivGP.R --action=plan --cores=12
Rscript tools/study1-competitors.R --action=plan --cores=12
```

Replace `plan` with `run` to fit each group. Both commands use the same fixed-seed inputs
and can run on separate machines. Outputs default to `~/eivGP-results/study1-eivGP/` and
`~/eivGP-results/study1-competitors/`. Use `--data-root` and `--output` for other locations.

- **EIV-GP** uses all training responses and the available exact inputs. The paper workflow
  extends its four chains in blocks of 5,000 iterations until the monitored targets have
  bulk and tail effective sample sizes above 100.
- **UC-GP, LVGP and EzGP** use the observed predictors and all training responses. Their
  complete-case versions fit the response model to the 20 or 50 calibrated records and use
  a measurement model fitted without responses to integrate over missing test inputs.

## Read the results

The EIV-GP run writes `core/study1-report/study1.html` beneath its output directory, with
scores, interval coverage, and trace plots. Use the following to rebuild it from a saved run.

```sh
Rscript tools/study1-eivGP.R --action=report --run-dir=/path/to/core/study1-publication-v2-RUNID
```

If the frozen data are outside their default location, add `--data-root=/path/to/data/study1`.
The manuscript's primary summaries use all 50 datasets per reported setting, including
diagnostic flags. The [run manifest](manifests/study1/manifest.json) identifies the selected
tables under `current_primary_export`. For comparisons restricted to fits that pass diagnostic
checks, report the matched replication count and failure rates alongside accuracy.
