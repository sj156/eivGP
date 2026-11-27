# Ocean silicate and partially measured oxygen

How much does an exact oxygen measurement add to an oxygen band when predicting
silicate? The paper uses 500 North Pacific profiles from GLODAPv2.2023, with
salinity and log pressure as covariates. Oxygen concentrations were grouped
into four bands. Exact oxygen was then revealed for 0%, 20%, or 50% of each
training fold.

At fixed salinity and pressure, the fitted surface describes how mean silicate
varies *within* a band. Revealing exact oxygen for a subset of test profiles
reduced silicate prediction RMSE in every fold. Individual oxygen imputation
was harder. At 50% training calibration, nominal 95% intervals covered only
82.4% of masked concentrations in the 50–100 µmol/kg band. Cruises span folds,
so the predictions concern new profiles within this cohort.

## Inputs

`ocean500` is the paper cohort. The repository includes five frozen folds
(400 training and 100 test profiles each), nested calibration sets, and masks
specifying which test profiles have measured oxygen. `ocean200` also has
prepared folds. For `ocean1000`, run `Rscript tools/ocean-prepare-folds.R ocean1000`
once and pass `--dataset=ocean1000` to each command. See the
[data guide](../data/ocean_silicate/README.md) for input files, masks, and provenance.

## Run the paper analysis

From the repository root, complete the [paper environment setup](../README.md#reproduce-the-paper).
The first command previews the EIV-GP tasks. The two method scripts fit and score
their own models. Run the combined report after both finish.

```sh
Rscript tools/ocean-eivGP.R --action=plan --profile=paper --cores=12
Rscript tools/ocean-eivGP.R --action=run --profile=paper --cores=12
Rscript tools/ocean-competitors.R --action=run --profile=paper --cores=12
Rscript tools/ocean-report.R --action=report --profile=paper --cores=12
```

The paper uses four chains of 50,000 iterations each, including 5,000 warmup.
Use at least four cores for this design. The `quick` profile checks one fold
and `pilot` checks five, each at 80 iterations per chain. For custom locations,
pass the same `--data-root` and `--output` to all commands.

## Read saved results

With matching frozen inputs, saved fits, and predictions, run the final command
alone to rebuild `results/ocean500/ocean.html`. To rebuild a single method
report, use `--action=report` on its script. To reproduce the paper's numerical
values, point `--output` to the original saved run.

The report shows the fitted oxygen–silicate curve, imputation errors on the
same masked profiles across calibration levels, and held-out prediction.
It compares EIV-GP with UC-GP, LVGP, and EzGP using oxygen bands alone, then
with their complete-case versions on the same test profiles with measured oxygen. Under the output root,
`reports/paper/artifact_manifest.csv` locates the tables and figures, and
`reports/paper/method_status.csv` records missing or failed comparisons.
