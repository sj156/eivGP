# ADNI memory scores and partially measured brain imaging

Can study partners' ratings predict memory scores, and how precisely can they
recover individual imaging measurements? The paper studies 233 women from the
Alzheimer's Disease Neuroimaging Initiative. The outcome is the ADNI-Mem
composite score. Predictors include age, education, and nine Everyday Cognition
ratings, each on a four-point scale. Calibration supplies two imaging measurements,
FDG-PET uptake and hippocampal volume adjusted for intracranial volume.

With imaging withheld throughout, EIV-GP had 5.4% lower mean prediction RMSE
than LVGP. At 50% training calibration, nominal 95% imputation intervals
covered 95.7% of masked hippocampal volumes and 61.3% of masked FDG values.

## Inputs

Authorized users supply the frozen folds, protocols, and dataset metadata in
`data/adni/`. Each participant appears in one of five test folds. The same
training participants are used at 0%, approximately 20%, and 50% calibration,
with both imaging measurements revealed together in nested subsets. Keep
participant files and empirical reports local. The [data guide](../data/adni/README.md)
lists the required files and explains how to prepare a matched cohort.

The separately prepared three-item cohort uses `data/adni_3C/`. Pass
`--dataset=3C` to all commands. The eligible participants differ between the
three- and nine-item cohorts.

## Run the paper analysis

Complete the [paper environment setup](../README.md#reproduce-the-paper) and
run from the repository root. The first command previews the design even on a
checkout without participant files. Specify `--profile=paper` explicitly
because the default is `pilot`.

```sh
Rscript tools/adni-eivGP.R --action=plan --profile=paper --cores=12
Rscript tools/adni-eivGP.R --action=run --profile=paper --cores=12
Rscript tools/adni-competitors.R --action=run --profile=paper --cores=12
Rscript tools/adni-report.R --action=report --profile=paper --cores=12
```

Each method script fits and scores its own models. The paper design uses four
chains of 50,000 iterations each, including 5,000 warmup. Use at least four
cores. For a shorter check, `pilot` uses 1,500 iterations across five folds
and `quick` uses 80 on one fold. For a custom input or result directory, use
the same `--data-root` or `--output` on every command.

## Where ADNI results are saved

Once both method groups finish, the final command assembles
`results/adni/adni.html` from saved results. Use `--action=report` on either
method script to rebuild its report from the same run. The three-item paper
run writes to `results/3C/`.

The combined report shows fitted memory functions across ratings and imaging
values, individual imaging imputations, and held-out predictions. It compares
EIV-GP with ordinal-input and complete-case UC-GP, LVGP, and EzGP.
Under the output root, `reports/paper/artifact_manifest.csv` indexes the figures
and tables. The HTML report records sampling diagnostics and optimizer status. The versioned
[ADNI HTML](adni.html) shows the analysis plan.
