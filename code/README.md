# Code

This directory contains the code for *Costs and impacts of vaccine preparedness investments for SARS-X pandemics*.

Each model has its own README describing its assumptions, equations and parameters:

- [Costing model](costing_model/README.md): vaccine preparedness and response costs, and vaccine delivery profiles.
- [Impact model](impact_model/README.md): epidemic simulations and associated health, economic and educational losses.

`aggregation_script.R` combines country-level epidemic outcomes into global pandemic outcomes and estimates annualised losses and losses averted.

## Running the analysis

With this `code/` directory as the working directory in R, run:

```r
source("run_all_scripts.R")
```

This script runs the costing model, launches the MATLAB impact model, and processes and aggregates the results. `outputs.Rmd` was used to generate LaTeX tables for inclusion in the manuscript. Rendering it is optional and is not required to calculate the model results.

