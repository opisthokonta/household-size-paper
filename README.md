
This repository contains code, data, and results for the paper *The role
of household size in transmission of respiratory diseases within
households* by JC Lindstrøm.

- `household_size_analysis.R`: The main analyses of final size outbreak
  data.
- `final_size_distr.R` Functions to compute the exact final size
  outbreak probability distribution. Mostly copypasta from
  [outbreakdistr](https://github.com/opisthokonta/outbreakdistr).
- `model_hh_size_dependence.R` Function that define and and estimate the
  model used in the paper, plus functions for model diagnostics and meta
  analysis.
- `household_size_model_predictions.R` explores some prediction made by
  the model, as reported in the paper, plus exploration of additional
  model details reported in the supplementary materials.
- `contact data analysis.Rmd` Analysis of proximity sensor contact data.
- `model_fit_diagnostics.Rmd` Used by `household_size_analysis.R` to
  make a report on model fit for each data set. The output can be found
  in the `model fit diagnostics` folder.

## Data sources

The household outbreak data can be found in [this
repository](https://github.com/opisthokonta/household_outbreak_data).

Proximity sensors data can be found
[here](https://github.com/lopmanlab/GlobalMix-sensor-analysis) and
[here](https://zenodo.org/records/1255839)
