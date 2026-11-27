# OAI — joint-space width and cartilage thickness

Can radiographic grades help predict knee joint-space width when MRI cartilage
thickness is available for only some patients? The Osteoarthritis Initiative
analysis uses one knee from each of 329 women. The response is baseline medial
joint-space width (mm). Eight osteophyte and sclerosis grades serve as proxies
for MRI cartilage thickness (mm), with age, BMI, and height as measured predictors.

## Design and interpretation

Within each of five folds, MRI is available for 0%, 20%, or 50% of training
knees (`O0`, `O20`, `O50`). The 20% set is nested in the 50% set.

- **Response function.** With 50% calibration, fitted mean joint-space width increased with cartilage thickness at the median age, BMI, and height in each fold.
- **Imputation.** On the same masked training knees, raising calibration from 20% to 50% lowered thickness RMSE from 0.522 to 0.494 mm. Coverage of 95% intervals rose from 66.3% to 76.1%. Prospective imputation uses the grades without the patient's joint-space width. Physical-scale errors are available only with MRI calibration.
- **Prediction.** First predict joint-space width from grades and covariates for every test knee. Compare EIV-GP and the complete-case methods on the same grade-stratified test knees with measured MRI. For EIV-GP, revealing MRI slightly increased full-fold RMSE at 20% training calibration and reduced it at 50%.

The manuscript used chains 2 and 3 for fold 5 at 20% calibration after examining
two separated posterior modes in that saved fit. It retained four chains for the other fits.

## Reproduce the analysis

From the repository root, [install the paper environment](../README.md#reproduce-the-paper).
Place the authorized 46-file bundle (metadata, train/test CSVs, and observation
protocols) in `data/oai/`, or pass `--data-root=/local/oai` throughout. The
protocols specify exactly which training and test knees have MRI. Keep participant
records, fits, and empirical reports local. [OAI data contract](../data/oai/README.md)

```sh
Rscript tools/oai-eivGP.R --action=plan --profile=paper --cores=12
Rscript tools/oai-eivGP.R --action=run --profile=paper --cores=12
Rscript tools/oai-competitors.R --action=run --profile=paper --cores=12
Rscript tools/oai-report.R --action=report --profile=paper --cores=12
```

The paper profile uses four chains with at least four available cores, 50,000
iterations per chain including 5,000 warmup, HMC at O0/O20, and elliptical slice
sampling at O50. The competitor script fits UC-GP, LVGP, and EzGP, including
complete-case fits on the calibrated training knees. Use `--run-folds=1` on a
method command to work on one fold, then omit the option to finish the design.
Use `--profile=pilot` for a shorter run in its own output directory. A
[synthetic workflow check](../tests/application/check-oai.R) uses generated data.

Run the combined report after both method groups finish. It reads saved results
and writes `results/oai/oai.html`. To rebuild one method's page, use
`--action=report` on its script and open `reports/eivGP/index.html` or
`reports/competitors/index.html` under the same output root. Use the same
`--output` throughout if you change the default. [Report source](oai.Rmd)

## Recover the October 2026 checkpoints

The interrupted runs stored EIV-GP and competitor results separately. These
commands check compatibility against each run's original inputs and settings.

```sh
Rscript tools/resume-oai-eivGP.r --action=plan --cores=12 --output=results/oai
Rscript tools/resume-oai-competitors.r --action=plan --cores=12 --output=results/oai_competitors
```

On the Linux recovery host, use `--action=run` to continue saved chains and finish missing fits, or
`--action=report` to read saved results only. Keep each `fit.rds` index with its
adjacent `fit.rds.draws/` directory when moving disk-backed fits.
