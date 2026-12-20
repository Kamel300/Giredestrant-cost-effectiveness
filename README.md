# Maximum cost-effective price of giredestrant in the United States

This R project compares giredestrant plus everolimus with standard endocrine therapy plus everolimus in the ESR1-mutated subgroup of evERA. It estimates the maximum acquisition price per 28-day pack from a US payer perspective in 2026 dollars.

## Run the model

Use R 4.6.1 and the versions in renv.lock. In a fresh working copy, open Giredestrant.Rproj and restore the packages with renv::restore() after installing renv. Run the complete script from the project directory.

```sh
Rscript analysis.R
```

The script starts six workers by default. Set psa_workers to a smaller positive integer for machines with fewer cores. A full run reconstructs survival data, fits all candidate distributions, refits 1,000 bootstrap pairs per arm and generates 10,000 accepted economic simulations. The results directory is regenerated on each run.

## Reference analysis

The lifetime horizon extends from age 60 to age 120. Age-specific mortality probabilities are from US National Center for Health Statistics life tables through age 99 and the US Social Security Administration 2023 period table for ages 100–119. The integration interval is one calendar month. Both costs and QALYs are discounted at 3% per year.

Each arm uses the pair of parametric curves with the lowest summed marginal AIC subject to progression-free survival remaining at or below overall survival over the entire horizon. The independent ordering check evaluates all bootstrap pairs on an offset grid. The probabilistic results condition on the selected families and the fixed inputs. Smaller simulation counts are nested precision checks only.

## Files and interpretation

- inputs/Model_inputs.xlsx supplies the digitized OS and PFS curves, risk sets and event totals. The other sheets document assumptions. Edit economic inputs and model settings in analysis.R.
- payer_extract.csv and payer_prices.csv document the reimbursement calculations. No original patient-level trial records are distributed.
- results/tables/pack_price_decisions.csv reports prices under different decision rules. The expected net benefit price divides mean available expenditure by mean discounted packs. For simulated ceilings multiply the unrounded daily percentiles in bootstrap_price_threshold_distribution.csv by 28.
- results/tables/simulation_check.csv reports stability at the primary willingness-to-pay threshold of $150,000 per QALY. The 10,000-draw row is the primary analysis.
- results/tables/scenarios_excluded.csv and survival_landmarks.csv report shorter horizons, alternative assumptions and residual survival. The suffix excluded means giredestrant acquisition is excluded from other costs to solve for its price algebraically. A negative ceiling means no nonnegative price meets the threshold.
- results/results contains the figures and fitted model objects. Figure 1 displays the first 15 years for readability.

Trial report [Mayer et al.](https://doi.org/10.1056/NEJMoa2602457). Mortality sources [NCHS](https://www.cdc.gov/nchs/data/nvsr/nvsr75/nvsr75-05.pdf) and [SSA](https://www.ssa.gov/oact/STATS/table4c6.html).
