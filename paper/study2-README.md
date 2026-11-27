# Study II — Multiple noisy ordinal measurements

How well can several proxies recover a response surface and its two continuous inputs when
many combinations of ordinal levels are absent from training? Each setting uses 50 simulated
datasets with 100 training and 100 test observations. In the main setting, each of four
proxies records a noisy combination of the two inputs on a four-level scale. Both inputs
are measured for 50 training observations.

| Comparison | What changes |
| --- | --- |
| Calibration | With four proxies, reveal 0, 20, 50, or 80 training pairs. Score the response surface and withheld inputs when calibration identifies their scale, and predict new responses from the observed proxies. |
| Number of proxies | Compare two and four proxies with the same 50 training pairs measured. Examine predictions for combinations seen and unseen during training. |
| Measurement error | With four proxies and 50 measured pairs, replace Gaussian measurement errors with variance-matched logistic errors. This comparison evaluates response prediction. |

Revealing 50 exact pairs instead of 20 improves surface estimation. Adding two proxies
improves the continuous ranked probability score (CRPS) even as unseen combinations
become more frequent. Individual inputs remain uncertain. Predictive CRPS is similar
under Gaussian and logistic measurement errors (0.159 and 0.156, respectively).

## Run the experiment

Use the [paper environment](../README.md#reproduce-the-paper) and run from the repository root.

```sh
Rscript tools/study2-eivGP.R --action=plan --cores=12
Rscript tools/study2-competitors.R --action=plan --cores=12
```

Replace `plan` with `run` to fit each group. Both use the same fixed-seed data and can run on
separate machines. Outputs default to `~/eivGP-results/study2-eivGP/` and
`~/eivGP-results/study2-competitors/`. Use `--data-root` and `--output` for other locations.

- **EIV-GP (FULL)** fits the primary grid with four chains of 20,000 iterations, including
  5,000 warmup. With four proxies and calibration sizes 20 and 50, it reuses the fits to score all
  50 datasets on an independent test set.
- **CUT** assesses how feedback from training responses affects inference. It fits the
  measurement model without responses, then conditions the response model on its draws.
  FULL has lower surface and predictive RMSE in the appendix comparison of 28 matched
  datasets at calibration 20 and 14 at calibration 50. See the [pair list](manifests/study2/feedback-pairs.csv).
- **UC-GP, LVGP and EzGP** use all responses and ordinal proxies. Their complete-case
  versions use only calibrated records to fit the response model and integrate over missing
  test inputs. The calibrated comparisons use all 50 datasets at each of sizes 20 and 50.

## Read the results

Repeat either command with `--action=report` to summarize its saved results. The original
EIV-GP results are in `core/`, the original competitor results in `original-competitors/`,
and calibrated comparisons in `publication/full/` under the corresponding output root.
For HTML, render [study2.Rmd](study2.Rmd) with `lane` set to `eivGP` or `competitors` and
`results_root` set to that group's output directory.

The [run manifest](manifests/study2/manifest.json) identifies the primary tables under
`current_primary_export`. Keep diagnostic flags in the reported summaries. Pair scores by
dataset and calibration size within each evaluation protocol. The primary grid, independent
test scores, and matched CUT subset have separate summaries.

For existing runs, see [resuming competitors](study2-competitors-README.md),
[disk-backed continuation](study2-disk-continuation-README.md), and
[sampler comparisons](study2-sampler-pilot-README.md). The latter two use separate
sensitivity runs and preserve the fixed-budget primary results.
