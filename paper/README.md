# Reproduce the paper analyses

Install the [paper environment](../README.md#reproduce-the-paper) and run the commands in the guide for the analysis you want to reproduce.

| Analysis | Reproduction guide | Report source | Saved HTML |
| --- | --- | --- | --- |
| Study I, a single coarsened input | [Study I](study1-README.md) | [study1.Rmd](study1.Rmd) | [Study I report](study1.html) |
| Study II, multiple noisy proxies | [Study II](study2-README.md) | [study2.Rmd](study2.Rmd) | [Study II report](study2.html) |
| Ocean silicate, 500 profiles | [Ocean](README_ocean.md) | [ocean.Rmd](ocean.Rmd) | [Ocean example](ocean.html) |
| OAI joint-space width | [OAI](README_oai.md) | [oai.Rmd](oai.Rmd) | [OAI analysis plan](oai.html) |
| ADNI memory scores | [ADNI](README_adni.md) | [adni.Rmd](adni.Rmd) | [ADNI analysis plan](adni.html) |

Each guide identifies the EIV-GP and competitor commands, the required inputs, and the output directory used to rebuild its report. Ocean500 has frozen folds in the repository. The clinical analyses require authorized local inputs.

For saved simulation tables, the [Study I manifest](manifests/study1/manifest.json) and [Study II manifest](manifests/study2/manifest.json) identify the selected tables under `current_primary_export`. The notebooks' `historical` option reads these exports from a supplied results root. Each study guide also describes reporting from its method-specific run directories.

For example, run this in R from the checkout root to rebuild the Study I primary summary. Supply the directory that contains the archived exports. Use `study2.Rmd` for Study II, or supply `tables_dir` in place of `results_root` to read a specific directory of CSVs.

```r
results <- "/path/to/saved/results"
rmarkdown::render("paper/study1.Rmd", output_dir = results,
                  params = list(lane = "historical", results_root = results))
```

The [cross-run diagnostic report](convergence-report.Rmd) summarizes failures, convergence, and paired accuracy for saved simulation runs. Its input is a CSV with columns `design` and `root`. Assign the same design label only to runs with matching protocols.
