# Shigella vaccine trial endpoint simulation

Code for a simulation study of endpoint definitions for phase III *Shigella* vaccine trials, parametrized using the Malnutrition and Enteric Disease (MAL-ED) birth cohort study.

**Authors:** Maria Garcia Quesada, Benjamin A. Lopman, Patricia B. Pavlinac, James A. Platts-Mills, Lance A. Waller, Elizabeth T. Rogawski McQuade

## Overview

The simulation follows children from 12 to 24 months of age at four MAL-ED sites (Bangladesh, Peru, Pakistan and India), with half randomized to vaccine. Each of 1,000 simulations includes 20,000 children per site.

For each endpoint we estimate sensitivity, specificity, bias in observed vaccine efficacy (VE) and relative trial size. Endpoints are evaluated for all *Shigella* diarrhea, score-based severe diarrhea (modified Vesikari score ≥6) and criteria-based severe diarrhea (GEMS moderate-to-severe definition).

## Endpoints

Some labels in the code differ from the manuscript numbering:

| Manuscript | Definition | Code variable |
|---|---|---|
| 1 | *Shigella* culture positive | `endpt.culture` |
| 2 | Any *Shigella* by qPCR (Ct<35) | `endpt1` |
| 3 (3B) | *Shigella* Ct<28.8 (Ct<30.4) | `endpt2.1` (`endpt2.2`) |
| 4 | Any *Shigella*, no other pathogen | `endpt3` |
| 5 (5B) | *Shigella* Ct<28.8 (Ct<30.4), no other pathogen with Ct<30 | `endpt4.1` (`endpt4.2`) |

The prefixes `sev1.` and `sev2.` indicate score-based and criteria-based severe diarrhea.

## Repository structure

| Path | Contents |
|---|---|
| `code/0-estimate-params.R` | Estimates simulation parameters from MAL-ED |
| `code/0b-output-parms.R` | Writes the parameter table |
| `code/1-parameters.R` | Loads parameters and sets vaccine effects |
| `code/2-functions.cpp` | Trial simulation functions |
| `code/3-simulate-and-analyze.R` | Runs all scenarios and analyzes endpoints |
| `code/4-power-calcs.R` | Estimates sample sizes |
| `code/5-viz-results.R` | Exploratory figures and tables |
| `code/5b-viz-results-manuscript.R` | Manuscript figures |
| `code/supplement.qmd` | Supplementary tables and figures |
| `code/functions/` | Helper functions |
| `code/other analyses/`, `code/archive/` | Presentation figures and earlier code |
| `sim param data/` | Parameters estimated from MAL-ED |
| `clean data/` | Simulation results |
| `figures/`, `tables/` | Outputs |

## Running the analysis

The analysis used R 4.4.1 and requires a C++ compiler. Install the packages:

```r
install.packages(c("pacman", "here", "Rcpp", "future.apply", "dplyr", "tidyr",
                   "purrr", "readr", "zoo", "stringr", "ggplot2", "scales",
                   "ggokabeito", "openxlsx", "knitr", "kableExtra"))
```

Open `shigella_vax_sim.Rproj`, then run in order:

1. `code/3-simulate-and-analyze.R`
2. `code/4-power-calcs.R`
3. `code/5b-viz-results-manuscript.R`
4. `code/supplement.qmd` (rendering to PDF requires Quarto and LaTeX)

The full simulation is computationally intensive and runs in parallel.

## Data availability

Individual-level MAL-ED data are not included, so `code/0-estimate-params.R` cannot be run from this repository alone. The simulation can be run using the parameter files in `sim param data/`.

## Scenarios

| Scenario | Change from main scenario |
|---|---|
| `Main` | VE against infection 10%, against disease 40%, against severe diarrhea 60%; 10% reduction in *Shigella* quantity |
| `VE.inf0.0`, `VE.inf0.2` | VE against infection 0%, 20% |
| `VE.dis0.3`, `VE.dis0.5` | VE against disease 30%, 50% |
| `VE.sev0.0`, `VE.sev0.3` | VE against severe diarrhea 40%, 80% |
| `VE.ct0.0`, `VE.ct0.2` | Reduction in *Shigella* quantity 0%, 20% |
