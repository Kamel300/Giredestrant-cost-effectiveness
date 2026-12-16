# Giredestrant plus everolimus for ESR1-mutated advanced breast cancer

This repository contains a US payer analysis of the maximum cost-effective acquisition price of giredestrant. It compares giredestrant plus everolimus with standard endocrine therapy plus everolimus using the ESR1-mutated population of [evERA](https://doi.org/10.1056/NEJMoa2602457). The estimates are modeled price thresholds in 2026 US dollars. They do not represent an observed market price.

## Reproduce the analysis

Download the repository and extract it before running the code. Open `Giredestrant.Rproj` or start R in the repository root. The study used R 4.6.1. In a clean project library, run the following commands to install the recorded dependencies and run the model.

```r
install.packages("renv", repos = "https://cloud.r-project.org")
renv::activate()
# After R restarts, restore packages from the included lockfile.
renv::restore(prompt = FALSE)
source("analysis.R")
```

If the required packages are already installed, run `Rscript analysis.R` from the project root. The script reconstructs survival, fits candidate distributions, checks that progression-free survival never exceeds overall survival, and runs 1,000 bootstrap samples per arm and 5,000 accepted probabilistic simulations. A full run can take considerable time.

## Files

- `analysis.R` contains the model, input assumptions, sensitivity analyses and figure code.
- `inputs/Model_inputs.xlsx` contains the digitized survival coordinates, numbers at risk and event counts. The script reads the OS, PFS, OS_risk, PFS_risk and Survival_totals sheets. Edit economic assumptions in the R script.
- `payer_extract.csv` and `payer_prices.csv` document reimbursement inputs.
- `renv.lock` records the R package versions.

The code creates `results/tables/` and `results/results/` locally. Start with `price_thresholds.csv`, `pack_price_decisions.csv` and `additional_scenarios.csv` in the tables directory. The reported 80% probability criterion is illustrative. Simulation probabilities are conditional on the selected survival families.

## Interpretation

At $150,000 per quality-adjusted life-year, the base-case maximum price was $9,052 per 28-day pack. The price equalizing expected net monetary benefits was $8,672. The estimated ceiling fell to $2,086 when both groups were assigned the same overall survival. Overall survival was immature at the trial cutoff.

Survival records are reconstructed from published aggregate evidence. The repository contains no original participant records. The analysis begins with the digitized coordinates. Added points preserve the Kaplan–Meier steps and provide no additional observations.
