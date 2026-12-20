# Giredestrant plus everolimus: partitioned survival cost-effectiveness model
# evERA ESR1-mutated population | US payer | 2026 USD
#
# Run: Rscript analysis.R
# In RStudio: open Giredestrant.Rproj, then Source this file.
#
# Contents ---------------------------------------------------------------
#  1. Packages, paths and analysis settings
#  2. Economic, clinical and uncertainty inputs (edit here)
#  3. Read and validate the survival workbook
#  4. Reconstruct survival and fit candidate distributions
#  5. Select minimum-AIC noncrossing PFS/OS pairs
#  6. Calculate state occupancy, costs and QALYs
#  7. Deterministic and probabilistic sensitivity analysis
#  8. Tables, figures and reproducibility records
#  9. Run the complete analysis
#
# Only the survival observations, risk tables and event totals are read
# from Excel. Other inputs are embedded below; economic workbook tabs are corresponding
# reference copies. No local file paths or previously fitted models are needed.
# Reconstructed IPD approximate aggregate curves; they are not trial patient data.
# Solve for the maximum daily payment. No market price is assumed.

# 1. Packages, paths and analysis settings --------------------------------

required_packages <- c(
  "nloptr", "tidyverse", "readxl", "flexsurv", "IPDfromKM",
  "dampack", "gt", "ragg", "survival"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Install missing packages before running: install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "), "))"
  )
}
suppressPackageStartupMessages(library(tidyverse))

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
project_dir <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument[1])))
} else {
  normalizePath(getwd())
}
workbook_path <- file.path(project_dir, "inputs", "Model_inputs.xlsx")
if (!file.exists(workbook_path)) {
  stop("Open the project folder before sourcing analysis.R; inputs/Model_inputs.xlsx was not found.")
}
table_dir <- file.path(project_dir, "results", "tables")
result_dir <- file.path(project_dir, "results", "results")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

config <- list(
  population = "ESR1m",
  horizon = 60, # Lifetime from age 60 to 120. Check residual survival in both arms.
  cycle = 1 / 12, # Monthly trapezoidal integration.
  discount_cost = 0.03,
  discount_qaly = 0.03,
  wtp = 150000, # USD per QALY.
  wtp_grid = seq(0, 250000, by = 5000),
  price_grid = seq(0, 800, by = 20),
  price = 0, # Algebraic intercept only. Exclude giredestrant from all other costs.
  price_year = 2026,
  mouthwash_days = 56, # Eight-week prophylaxis; stop earlier with treatment.
  ae_duration_scenario = "reference",
  psa_n = 10000,
  bootstrap_n = 1000,
  psa_workers = 6, # Set to 1 for sequential execution.
  seed = 20261005,
  families = c("exp", "weibull", "gompertz", "lnorm", "llogis", "gengamma"),
  economic_cv = 0.20, # Assumed when source uncertainty is unavailable.
  utility_sd = 0.05, # Overridden by explicit source inputs below.
  os_scenario = "independent",
  exposure = "pfs_proxy"
)

# 2. Economic, clinical and uncertainty inputs -----------------------------
# Parameter names are stable identifiers used throughout the script.
# Complete source details and transfer limitations are in Model_inputs.xlsx.
# Later-line EQ-5D-5L estimates are transferred from Canadian patients.

# Population and treatment
population_and_treatment <- c(
  # Starting age. Source S006 in the workbook.
  age = 60.0,
  # Female proportion. Source S007 in the workbook.
  female_share = 0.9855072463768116,
  # Ovarian/testicular suppression: GIRE. Source S008 in the workbook.
  suppression_share_GIRE = 0.14705882352941177,
  # Ovarian/testicular suppression: SOC. Source S009 in the workbook.
  suppression_share_SOC = 0.1619047619047619,
  # Comparator share: exemestane. Source S010 in the workbook.
  share_exemestane = 0.7580645161290323,
  # Comparator share: fulvestrant. Source S010 in the workbook.
  share_fulvestrant = 0.20967741935483872,
  # Comparator share: tamoxifen. Source S010 in the workbook.
  share_tamoxifen = 0.03225806451612903,
  # Everolimus dose intensity: GIRE. Source S011 in the workbook.
  rdi_GIRE = 0.847,
  # Everolimus dose intensity: SOC. Source S011 in the workbook.
  rdi_SOC = 0.8786
)

# Health utilities
health_utilities <- c(
  # Lambert-Obry et al., Table II. Second or subsequent line, Canada.
  # https://doi.org/10.3747/co.25.3765
  u_pf = 0.74,
  u_pd = 0.65
)

# Treatment and care costs
treatment_and_care_costs <- c(
  # CMS State Drug Utilization Data, 2026 Q1-Q2. National totals only.
  # Medicaid amount reimbursed divided by units. Excludes suppressed cells.
  # Reimbursement before rebates. Do not add separate dispensing fees.
  # See payer_extract.csv for package matching and quarterly counts.
  cost_everolimus_day = 1563016.56 / 36541,  # 10 mg
  cost_exemestane_day = 751055.66 / 786462, # 25 mg
  cost_tamoxifen_day = 905061.87 / 1917518.5, # 20 mg
  # Fulvestrant acquisition cost. Source S015 in the workbook.
  cost_fulvestrant_500mg = 100.42,
  # Fulvestrant administration. Source S016 in the workbook.
  cost_fulvestrant_admin = 38.75,
  # LHRH suppression including administration. Montana Medicaid J9202 plus administration.
  cost_suppression_month = (777.50 + 38.75) * 365.25 / (12 * 28),
  # Stomatitis prophylaxis. CMS Medicaid solution 0.5 mg / 5 mL, 40 mL daily.
  cost_mouthwash_month = 192309.96 / 2234272.069 * 40 * 365.25 / 12,
  # PF monitoring and routine care. Source S019 in the workbook.
  cost_pf_month = 332.001107900186,
  # PD supportive care. Source S019 in the workbook.
  cost_pd_month = 332.001107900186,
  # Subsequent treatment: GIRE. Source S020 in the workbook.
  cost_subsequent_GIRE_month = 3806.444732151912,
  # Subsequent treatment: SOC. Source S020 in the workbook.
  cost_subsequent_SOC_month = 3806.444732151912,
  # Terminal care. Source S021 in the workbook.
  cost_terminal = 78569.440361255
)

# AE costs
ae_costs <- c(
  # Grade 3<U+2013>4 stomatitis: cost. Source S022 in the workbook.
  ae_cost_stomatitis = 24093.0,
  # Grade 3<U+2013>4 diarrhea: cost. Source S025 in the workbook.
  ae_cost_diarrhea = 21914.8,
  # Grade 3<U+2013>4 anemia: cost. Source S028 in the workbook.
  ae_cost_anemia = 26892.42,
  # Grade 3<U+2013>4 nausea: cost. Source S031 in the workbook.
  ae_cost_nausea = 25672.57,
  # Grade 3<U+2013>4 fatigue: cost. Source S034 in the workbook.
  ae_cost_fatigue = 11484.97,
  # Grade 3<U+2013>4 decreased appetite: cost. Source S036 in the workbook.
  ae_cost_decreased_appetite = 12892.29,
  # Grade 3<U+2013>4 pneumonitis: cost. Source S039 in the workbook.
  ae_cost_pneumonitis = 29107.79,
  # Grade 3<U+2013>4 rash: cost. Source S042 in the workbook.
  ae_cost_rash = 20851.58,
  # Grade 3<U+2013>4 ast increased: cost. Source S045 in the workbook.
  ae_cost_ast_increased = 10845.0,
  # Grade 3<U+2013>4 cough: cost. Source S048 in the workbook.
  ae_cost_cough = 21083.87,
  # Grade 3<U+2013>4 headache: cost. Source S051 in the workbook.
  ae_cost_headache = 9227.85,
  # Grade 3<U+2013>4 hyperglycemia: cost. Source S054 in the workbook.
  ae_cost_hyperglycemia = 10360.69,
  # Grade 3<U+2013>4 arthralgia: cost. Source S057 in the workbook.
  ae_cost_arthralgia = 12502.13,
  # Grade 3<U+2013>4 hypokalemia: cost. Source S060 in the workbook.
  ae_cost_hypokalemia = 9599.81,
  # Grade 3<U+2013>4 vomiting: cost. Source S062 in the workbook.
  ae_cost_vomiting = 22431.14,
  # Grade 3<U+2013>4 alt increased: cost. Source S064 in the workbook.
  ae_cost_alt_increased = 10845.0,
  # Grade 3<U+2013>4 platelets decreased: cost. Source S065 in the workbook.
  ae_cost_platelets_decreased = 30128.53,
  # Grade 3<U+2013>4 neutrophils decreased: cost. Source S067 in the workbook.
  ae_cost_neutrophils_decreased = 22805.46,
  # Grade 3<U+2013>4 weight decreased: cost. Source S069 in the workbook.
  ae_cost_weight_decreased = 11478.9,
  # Grade 3<U+2013>4 constipation: cost. Source S072 in the workbook.
  ae_cost_constipation = 27806.97,
  # Grade 3<U+2013>4 insomnia: cost. Source S075 in the workbook.
  ae_cost_insomnia = 1709.61106857534,
  # Grade3-4 renal dysfunction: cost. Source S077 in the workbook.
  ae_cost_renal_dysfunction = 6893.98,
  # Grade3-4 venous thromboembolism: cost. Source S079 in the workbook.
  ae_cost_venous_thromboembolism = 34617.68
)

# AE disutilities
ae_disutilities <- c(
  # Grade 3<U+2013>4 stomatitis: utility loss. Source S023 in the workbook.
  ae_loss_stomatitis = 0.151,
  # Grade 3<U+2013>4 diarrhea: utility loss. Source S026 in the workbook.
  ae_loss_diarrhea = 0.103,
  # Grade 3<U+2013>4 anemia: utility loss. Source S029 in the workbook.
  ae_loss_anemia = 0.151,
  # Grade 3<U+2013>4 nausea: utility loss. Source S032 in the workbook.
  ae_loss_nausea = 0.021,
  # Grade 3<U+2013>4 fatigue: utility loss. Source S023 in the workbook.
  ae_loss_fatigue = 0.115,
  # Grade 3<U+2013>4 decreased appetite: utility loss. Source S037 in the workbook.
  ae_loss_decreased_appetite = 0.038,
  # Grade 3<U+2013>4 pneumonitis: utility loss. Source S040 in the workbook.
  ae_loss_pneumonitis = 0.151,
  # Grade 3<U+2013>4 rash: utility loss. Source S043 in the workbook.
  ae_loss_rash = 0.03248,
  # Grade 3<U+2013>4 ast increased: utility loss. Source S046 in the workbook.
  ae_loss_ast_increased = 0.05,
  # Grade 3<U+2013>4 cough: utility loss. Source S049 in the workbook.
  ae_loss_cough = 0.05,
  # Grade 3<U+2013>4 headache: utility loss. Source S052 in the workbook.
  ae_loss_headache = 0.03,
  # Grade 3<U+2013>4 hyperglycemia: utility loss. Source S055 in the workbook.
  ae_loss_hyperglycemia = 0.151,
  # Grade 3<U+2013>4 arthralgia: utility loss. Source S058 in the workbook.
  ae_loss_arthralgia = 0.07,
  # Grade 3<U+2013>4 hypokalemia: utility loss. Source S061 in the workbook.
  ae_loss_hypokalemia = 0.03,
  # Grade 3<U+2013>4 vomiting: utility loss. Source S026 in the workbook.
  ae_loss_vomiting = 0.103,
  # Grade 3<U+2013>4 alt increased: utility loss. Source S046 in the workbook.
  ae_loss_alt_increased = 0.05,
  # Grade 3<U+2013>4 platelets decreased: utility loss. Source S066 in the workbook.
  ae_loss_platelets_decreased = 0.108,
  # Grade 3<U+2013>4 neutrophils decreased: utility loss. Source S068 in the workbook.
  ae_loss_neutrophils_decreased = 0.007,
  # Grade 3<U+2013>4 weight decreased: utility loss. Source S070 in the workbook.
  ae_loss_weight_decreased = 0.038,
  # Grade 3<U+2013>4 constipation: utility loss. Source S073 in the workbook.
  ae_loss_constipation = 0.03,
  # Grade 3<U+2013>4 insomnia: utility loss. Source S076 in the workbook.
  ae_loss_insomnia = 0.045,
  # Grade3-4 renal dysfunction: utility loss. Source S078 in the workbook.
  ae_loss_renal_dysfunction = 0.0603,
  # Grade3-4 venous thromboembolism: utility loss. Source S080 in the workbook.
  ae_loss_venous_thromboembolism = 0.038
)

# AE durations
ae_durations <- c(
  # Grade 3<U+2013>4 stomatitis: duration. Source S024 in the workbook.
  ae_days_stomatitis = 21.7,
  # Grade 3<U+2013>4 diarrhea: duration. Source S027 in the workbook.
  ae_days_diarrhea = 23.1,
  # Grade 3<U+2013>4 anemia: duration. Source S030 in the workbook.
  ae_days_anemia = 21.0,
  # Grade 3<U+2013>4 nausea: duration. Source S033 in the workbook.
  ae_days_nausea = 9.3,
  # Grade 3<U+2013>4 fatigue: duration. Source S035 in the workbook.
  ae_days_fatigue = 56.0,
  # Grade 3<U+2013>4 decreased appetite: duration. Source S038 in the workbook.
  ae_days_decreased_appetite = 160.0,
  # Grade 3<U+2013>4 pneumonitis: duration. Source S041 in the workbook.
  ae_days_pneumonitis = 26.6,
  # Grade 3<U+2013>4 rash: duration. Source S044 in the workbook.
  ae_days_rash = 21.2,
  # Grade 3<U+2013>4 ast increased: duration. Source S047 in the workbook.
  ae_days_ast_increased = 28.0,
  # Grade 3<U+2013>4 cough: duration. Source S050 in the workbook.
  ae_days_cough = 12.0,
  # Grade 3<U+2013>4 headache: duration. Source S053 in the workbook.
  ae_days_headache = 55.8,
  # Grade 3<U+2013>4 hyperglycemia: duration. Source S056 in the workbook.
  ae_days_hyperglycemia = 203.7,
  # Grade 3<U+2013>4 arthralgia: duration. Source S059 in the workbook.
  ae_days_arthralgia = 33.8,
  # Grade 3<U+2013>4 hypokalemia: duration. Source S047 in the workbook.
  ae_days_hypokalemia = 28.0,
  # Grade 3<U+2013>4 vomiting: duration. Source S063 in the workbook.
  ae_days_vomiting = 5.9,
  # Grade 3<U+2013>4 alt increased: duration. Source S047 in the workbook.
  ae_days_alt_increased = 28.0,
  # Grade 3<U+2013>4 platelets decreased: duration. Source S047 in the workbook.
  ae_days_platelets_decreased = 28.0,
  # Grade 3<U+2013>4 neutrophils decreased: duration. Source S047 in the workbook.
  ae_days_neutrophils_decreased = 28.0,
  # Grade 3<U+2013>4 weight decreased: duration. Source S071 in the workbook.
  ae_days_weight_decreased = 28.0,
  # Grade 3<U+2013>4 constipation: duration. Source S074 in the workbook.
  ae_days_constipation = 5.0,
  # Grade 3<U+2013>4 insomnia: duration. Source S071 in the workbook.
  ae_days_insomnia = 28.0,
  # Grade3-4 renal dysfunction: duration. Source S071 in the workbook.
  ae_days_renal_dysfunction = 28.0,
  # Grade3-4 venous thromboembolism: duration. Source S071 in the workbook.
  ae_days_venous_thromboembolism = 28.0
)

parameters <- c(
  population_and_treatment, health_utilities,
  treatment_and_care_costs, ae_costs, ae_disutilities, ae_durations
)

input_labels <- tibble::tribble(
  ~id, ~input,
  "u_pf", "Progression-free utility",
  "u_pd", "Progressed-disease utility",
  "age", "Starting age",
  "female_share", "Female proportion",
  "suppression_share_GIRE", "Ovarian/testicular suppression: GIRE",
  "suppression_share_SOC", "Ovarian/testicular suppression: SOC",
  "share_exemestane", "Comparator share: exemestane",
  "share_fulvestrant", "Comparator share: fulvestrant",
  "share_tamoxifen", "Comparator share: tamoxifen",
  "rdi_GIRE", "Everolimus dose intensity: GIRE",
  "rdi_SOC", "Everolimus dose intensity: SOC",
  "cost_everolimus_day", "Everolimus acquisition cost",
  "cost_exemestane_day", "Exemestane acquisition cost",
  "cost_tamoxifen_day", "Tamoxifen acquisition cost",
  "cost_fulvestrant_500mg", "Fulvestrant acquisition cost",
  "cost_fulvestrant_admin", "Fulvestrant administration",
  "cost_suppression_month", "LHRH suppression including administration",
  "cost_mouthwash_month", "Stomatitis prophylaxis",
  "cost_pf_month", "PF monitoring and routine care",
  "cost_pd_month", "PD supportive care",
  "cost_subsequent_GIRE_month", "Subsequent treatment: GIRE",
  "cost_subsequent_SOC_month", "Subsequent treatment: SOC",
  "cost_terminal", "Terminal care",
  "ae_cost_stomatitis", "Grade 3<U+2013>4 stomatitis: cost",
  "ae_loss_stomatitis", "Grade 3<U+2013>4 stomatitis: utility loss",
  "ae_days_stomatitis", "Grade 3<U+2013>4 stomatitis: duration",
  "ae_cost_diarrhea", "Grade 3<U+2013>4 diarrhea: cost",
  "ae_loss_diarrhea", "Grade 3<U+2013>4 diarrhea: utility loss",
  "ae_days_diarrhea", "Grade 3<U+2013>4 diarrhea: duration",
  "ae_cost_anemia", "Grade 3<U+2013>4 anemia: cost",
  "ae_loss_anemia", "Grade 3<U+2013>4 anemia: utility loss",
  "ae_days_anemia", "Grade 3<U+2013>4 anemia: duration",
  "ae_cost_nausea", "Grade 3<U+2013>4 nausea: cost",
  "ae_loss_nausea", "Grade 3<U+2013>4 nausea: utility loss",
  "ae_days_nausea", "Grade 3<U+2013>4 nausea: duration",
  "ae_cost_fatigue", "Grade 3<U+2013>4 fatigue: cost",
  "ae_loss_fatigue", "Grade 3<U+2013>4 fatigue: utility loss",
  "ae_days_fatigue", "Grade 3<U+2013>4 fatigue: duration",
  "ae_cost_decreased_appetite", "Grade 3<U+2013>4 decreased appetite: cost",
  "ae_loss_decreased_appetite", "Grade 3<U+2013>4 decreased appetite: utility loss",
  "ae_days_decreased_appetite", "Grade 3<U+2013>4 decreased appetite: duration",
  "ae_cost_pneumonitis", "Grade 3<U+2013>4 pneumonitis: cost",
  "ae_loss_pneumonitis", "Grade 3<U+2013>4 pneumonitis: utility loss",
  "ae_days_pneumonitis", "Grade 3<U+2013>4 pneumonitis: duration",
  "ae_cost_rash", "Grade 3<U+2013>4 rash: cost",
  "ae_loss_rash", "Grade 3<U+2013>4 rash: utility loss",
  "ae_days_rash", "Grade 3<U+2013>4 rash: duration",
  "ae_cost_ast_increased", "Grade 3<U+2013>4 ast increased: cost",
  "ae_loss_ast_increased", "Grade 3<U+2013>4 ast increased: utility loss",
  "ae_days_ast_increased", "Grade 3<U+2013>4 ast increased: duration",
  "ae_cost_cough", "Grade 3<U+2013>4 cough: cost",
  "ae_loss_cough", "Grade 3<U+2013>4 cough: utility loss",
  "ae_days_cough", "Grade 3<U+2013>4 cough: duration",
  "ae_cost_headache", "Grade 3<U+2013>4 headache: cost",
  "ae_loss_headache", "Grade 3<U+2013>4 headache: utility loss",
  "ae_days_headache", "Grade 3<U+2013>4 headache: duration",
  "ae_cost_hyperglycemia", "Grade 3<U+2013>4 hyperglycemia: cost",
  "ae_loss_hyperglycemia", "Grade 3<U+2013>4 hyperglycemia: utility loss",
  "ae_days_hyperglycemia", "Grade 3<U+2013>4 hyperglycemia: duration",
  "ae_cost_arthralgia", "Grade 3<U+2013>4 arthralgia: cost",
  "ae_loss_arthralgia", "Grade 3<U+2013>4 arthralgia: utility loss",
  "ae_days_arthralgia", "Grade 3<U+2013>4 arthralgia: duration",
  "ae_cost_hypokalemia", "Grade 3<U+2013>4 hypokalemia: cost",
  "ae_loss_hypokalemia", "Grade 3<U+2013>4 hypokalemia: utility loss",
  "ae_days_hypokalemia", "Grade 3<U+2013>4 hypokalemia: duration",
  "ae_cost_vomiting", "Grade 3<U+2013>4 vomiting: cost",
  "ae_loss_vomiting", "Grade 3<U+2013>4 vomiting: utility loss",
  "ae_days_vomiting", "Grade 3<U+2013>4 vomiting: duration",
  "ae_cost_alt_increased", "Grade 3<U+2013>4 alt increased: cost",
  "ae_loss_alt_increased", "Grade 3<U+2013>4 alt increased: utility loss",
  "ae_days_alt_increased", "Grade 3<U+2013>4 alt increased: duration",
  "ae_cost_platelets_decreased", "Grade 3<U+2013>4 platelets decreased: cost",
  "ae_loss_platelets_decreased", "Grade 3<U+2013>4 platelets decreased: utility loss",
  "ae_days_platelets_decreased", "Grade 3<U+2013>4 platelets decreased: duration",
  "ae_cost_neutrophils_decreased", "Grade 3<U+2013>4 neutrophils decreased: cost",
  "ae_loss_neutrophils_decreased", "Grade 3<U+2013>4 neutrophils decreased: utility loss",
  "ae_days_neutrophils_decreased", "Grade 3<U+2013>4 neutrophils decreased: duration",
  "ae_cost_weight_decreased", "Grade 3<U+2013>4 weight decreased: cost",
  "ae_loss_weight_decreased", "Grade 3<U+2013>4 weight decreased: utility loss",
  "ae_days_weight_decreased", "Grade 3<U+2013>4 weight decreased: duration",
  "ae_cost_constipation", "Grade 3<U+2013>4 constipation: cost",
  "ae_loss_constipation", "Grade 3<U+2013>4 constipation: utility loss",
  "ae_days_constipation", "Grade 3<U+2013>4 constipation: duration",
  "ae_cost_insomnia", "Grade 3<U+2013>4 insomnia: cost",
  "ae_loss_insomnia", "Grade 3<U+2013>4 insomnia: utility loss",
  "ae_days_insomnia", "Grade 3<U+2013>4 insomnia: duration",
  "ae_cost_renal_dysfunction", "Grade3-4 renal dysfunction: cost",
  "ae_loss_renal_dysfunction", "Grade3-4 renal dysfunction: utility loss",
  "ae_days_renal_dysfunction", "Grade3-4 renal dysfunction: duration",
  "ae_cost_venous_thromboembolism", "Grade3-4 venous thromboembolism: cost",
  "ae_loss_venous_thromboembolism", "Grade3-4 venous thromboembolism: utility loss",
  "ae_days_venous_thromboembolism", "Grade3-4 venous thromboembolism: duration"
)
# Keep the established parameter order so seeded PSA draws are reproducible.
parameters <- parameters[input_labels$id]

# Severe AE counts are from the all-treated population; subgroup transfer is explicit.
ae_incidence <- tibble::tribble(
  ~event, ~arm, ~events, ~n, ~probability,
  "stomatitis", "GIRE", 5.0, 182.0, 0.027472527472527472,
  "stomatitis", "SOC", 6.0, 186.0, 0.03225806451612903,
  "diarrhea", "GIRE", 0.0, 182.0, 0.0,
  "diarrhea", "SOC", 2.0, 186.0, 0.010752688172043012,
  "anemia", "GIRE", 11.0, 182.0, 0.06043956043956044,
  "anemia", "SOC", 16.0, 186.0, 0.08602150537634409,
  "nausea", "GIRE", 1.0, 182.0, 0.005494505494505495,
  "nausea", "SOC", 2.0, 186.0, 0.010752688172043012,
  "fatigue", "GIRE", 2.0, 182.0, 0.01098901098901099,
  "fatigue", "SOC", 2.0, 186.0, 0.010752688172043012,
  "decreased_appetite", "GIRE", 0.0, 182.0, 0.0,
  "decreased_appetite", "SOC", 3.0, 186.0, 0.016129032258064516,
  "pneumonitis", "GIRE", 5.0, 182.0, 0.027472527472527472,
  "pneumonitis", "SOC", 5.0, 186.0, 0.026881720430107527,
  "rash", "GIRE", 1.0, 182.0, 0.005494505494505495,
  "rash", "SOC", 1.0, 186.0, 0.005376344086021506,
  "ast_increased", "GIRE", 3.0, 182.0, 0.016483516483516484,
  "ast_increased", "SOC", 1.0, 186.0, 0.005376344086021506,
  "cough", "GIRE", 1.0, 182.0, 0.005494505494505495,
  "cough", "SOC", 0.0, 186.0, 0.0,
  "headache", "GIRE", 2.0, 182.0, 0.01098901098901099,
  "headache", "SOC", 0.0, 186.0, 0.0,
  "hyperglycemia", "GIRE", 6.0, 182.0, 0.03296703296703297,
  "hyperglycemia", "SOC", 4.0, 186.0, 0.021505376344086023,
  "arthralgia", "GIRE", 2.0, 182.0, 0.01098901098901099,
  "arthralgia", "SOC", 0.0, 186.0, 0.0,
  "hypokalemia", "GIRE", 7.0, 182.0, 0.038461538461538464,
  "hypokalemia", "SOC", 5.0, 186.0, 0.026881720430107527,
  "vomiting", "GIRE", 0.0, 182.0, 0.0,
  "vomiting", "SOC", 1.0, 186.0, 0.005376344086021506,
  "alt_increased", "GIRE", 2.0, 182.0, 0.01098901098901099,
  "alt_increased", "SOC", 2.0, 186.0, 0.010752688172043012,
  "platelets_decreased", "GIRE", 1.0, 182.0, 0.005494505494505495,
  "platelets_decreased", "SOC", 2.0, 186.0, 0.010752688172043012,
  "neutrophils_decreased", "GIRE", 4.0, 182.0, 0.02197802197802198,
  "neutrophils_decreased", "SOC", 6.0, 186.0, 0.03225806451612903,
  "weight_decreased", "GIRE", 4.0, 182.0, 0.02197802197802198,
  "weight_decreased", "SOC", 6.0, 186.0, 0.03225806451612903,
  "constipation", "GIRE", 0.0, 182.0, 0.0,
  "constipation", "SOC", 2.0, 186.0, 0.010752688172043012,
  "insomnia", "GIRE", 0.0, 182.0, 0.0,
  "insomnia", "SOC", 1.0, 186.0, 0.005376344086021506,
  "renal_dysfunction", "GIRE", 5.0, 182.0, 0.027472527472527472,
  "renal_dysfunction", "SOC", 1.0, 186.0, 0.005376344086021506,
  "venous_thromboembolism", "GIRE", 2.0, 182.0, 0.01098901098901099,
  "venous_thromboembolism", "SOC", 2.0, 186.0, 0.010752688172043012
)
ae_duration_policy <- tibble::tribble(
  ~event, ~duration_basis,
  "stomatitis", "same_drug_recovery_proxy",
  "diarrhea", "external_mean_proxy",
  "anemia", "external_expert_proxy",
  "nausea", "external_mean_proxy",
  "fatigue", "same_drug_recovery_proxy",
  "decreased_appetite", "external_mean_proxy",
  "pneumonitis", "same_drug_recovery_proxy",
  "rash", "external_mean_proxy",
  "ast_increased", "assumed_acute",
  "cough", "external_mean_proxy",
  "headache", "external_mean_proxy",
  "hyperglycemia", "same_drug_recovery_proxy",
  "arthralgia", "external_mean_proxy",
  "hypokalemia", "assumed_acute",
  "vomiting", "external_mean_proxy",
  "alt_increased", "assumed_acute",
  "platelets_decreased", "assumed_acute",
  "neutrophils_decreased", "assumed_acute",
  "weight_decreased", "assumed_persistent_component",
  "constipation", "external_mean_proxy",
  "insomnia", "assumed_persistent_component",
  "renal_dysfunction", "assumed_persistent_component",
  "venous_thromboembolism", "assumed_persistent_component"
)
# US life-table annual death probabilities, by attained age and sex.
mortality <- tibble::tribble(
  ~age, ~qx_female, ~qx_male,
  60.0, 0.006751, 0.010888,
  61.0, 0.007328, 0.011794,
  62.0, 0.007922, 0.012706,
  63.0, 0.008548, 0.013641,
  64.0, 0.009222, 0.014627,
  65.0, 0.009963, 0.015689,
  66.0, 0.010839, 0.016983,
  67.0, 0.011666, 0.018174,
  68.0, 0.012552, 0.019493,
  69.0, 0.013498, 0.02085,
  70.0, 0.01447, 0.022217,
  71.0, 0.015649, 0.02387,
  72.0, 0.017112, 0.025771,
  73.0, 0.018741, 0.027815,
  74.0, 0.020826, 0.030162,
  75.0, 0.02308, 0.032905,
  76.0, 0.025764, 0.035853,
  77.0, 0.028037, 0.038564,
  78.0, 0.032269, 0.043719,
  79.0, 0.035463, 0.048014,
  80.0, 0.040007, 0.053909,
  81.0, 0.044761, 0.059306,
  82.0, 0.050473, 0.066965,
  83.0, 0.056333, 0.073424,
  84.0, 0.062861, 0.082267,
  85.0, 0.070216, 0.090583,
  86.0, 0.079436, 0.100272,
  87.0, 0.089684, 0.112582,
  88.0, 0.101026, 0.126066,
  89.0, 0.113521, 0.140756,
  90.0, 0.127213, 0.156662,
  91.0, 0.142133, 0.17377,
  92.0, 0.158288, 0.192044,
  93.0, 0.175666, 0.211415,
  94.0, 0.194222, 0.231786,
  95.0, 0.213884, 0.253029,
  96.0, 0.234549, 0.274988,
  97.0, 0.256081, 0.297481,
  98.0, 0.278317, 0.32031,
  99.0, 0.301068, 0.343262,
  # Ages 100-119: US Social Security Administration, 2023 period table (2026 Trustees Report).
  # https://www.ssa.gov/oact/STATS/table4c6.html
  100, 0.329680, 0.366568,
  101, 0.353333, 0.384960,
  102, 0.377300, 0.404252,
  103, 0.401416, 0.424488,
  104, 0.425501, 0.445712,
  105, 0.451031, 0.467998,
  106, 0.478092, 0.491398,
  107, 0.506778, 0.515968,
  108, 0.537185, 0.541766,
  109, 0.568854, 0.568854,
  110, 0.597297, 0.597297,
  111, 0.627162, 0.627162,
  112, 0.658520, 0.658520,
  113, 0.691446, 0.691446,
  114, 0.726018, 0.726018,
  115, 0.762319, 0.762319,
  116, 0.800435, 0.800435,
  117, 0.840457, 0.840457,
  118, 0.882480, 0.882480,
  119, 0.926604, 0.926604
)
# Explicit uncertainty overrides. Bounds are not automatically confidence limits.
cost_interval_basis <- paste(
  "Wong Fig4 bootstrap 95% CI inflated with CUUR0000SAM; SD approximated",
  "as CI width/3.92; gamma is a modelling approximation, not source",
  "distribution"
)

thromboembolism_interval_basis <- paste(
  "WongFig4 thromboembolic events; CI width/3.92 approximateSE;",
  "inpatient-severe broader-category proxy"
)

structural_range_basis <- paste(
  "Transfer or structural assumption; fixed in PSA, OWSA and joint",
  "scenarios. Bounds are not confidence limits; source sampling error",
  "does not cover applicability."
)

uncertainty_overrides <- tibble::tribble(
  ~id, ~distribution, ~sd, ~low, ~high, ~basis,
  "ae_cost_stomatitis", "gamma", 2516.2372038990907, 20057.81, 29921.46, cost_interval_basis,
  "ae_cost_diarrhea", "gamma", 1591.8222440492027, 18702.57, 24942.52, cost_interval_basis,
  "ae_cost_anemia", "gamma", 705.3320005008486, 25611.51, 28376.41, cost_interval_basis,
  "ae_cost_nausea", "gamma", 2508.4490925157397, 21486.06, 31319.18, cost_interval_basis,
  "ae_cost_pneumonitis", "gamma", 923.7377327730749, 27472.47, 31093.53, cost_interval_basis,
  "ae_cost_rash", "gamma", 3405.774969293104, 15019.14, 28369.77, cost_interval_basis,
  "ae_cost_cough", "gamma", 1209.8661727266117, 18924.24, 23666.92, cost_interval_basis,
  "ae_cost_vomiting", "gamma", 1250.499797335398, 20193.2, 25095.16, cost_interval_basis,
  "ae_cost_platelets_decreased", "gamma", 1722.8656834125384, 26930.91, 33684.54, cost_interval_basis,
  "ae_cost_neutrophils_decreased", "gamma", 785.2447955647949, 21383.85, 24462.01, cost_interval_basis,
  "ae_cost_constipation", "gamma", 2023.2158919791505, 24095.66, 32026.66, cost_interval_basis,
  "ae_cost_venous_thromboembolism", "gamma", 983.333715532628, 32832.38, 36687.04, thromboembolism_interval_basis,
  "cost_subsequent_GIRE_month", "fixed", 0.0, 0.0, 5709.667098227868, structural_range_basis,
  "cost_subsequent_SOC_month", "fixed", 0.0, 0.0, 5709.667098227868, structural_range_basis,
  "cost_terminal", "fixed", 0.0, 0.0, 157138.88072251, structural_range_basis,
  "ae_loss_ast_increased", "fixed", 0.0, 0.0, 0.1, structural_range_basis,
  "ae_loss_alt_increased", "fixed", 0.0, 0.0, 0.1, structural_range_basis,
  "ae_loss_hypokalemia", "fixed", 0.0, 0.0, 0.07, structural_range_basis,
  "ae_loss_weight_decreased", "fixed", 0.0, 0.0, 0.076, structural_range_basis,
  "ae_cost_insomnia", "fixed", 0.0, 0.0, 3419.22213715068, structural_range_basis,
  "ae_loss_insomnia", "fixed", 0.0, 0.0, 0.095, structural_range_basis,
  "ae_loss_renal_dysfunction", "fixed", 0.0, 0.0, 0.1206, structural_range_basis,
  "ae_loss_venous_thromboembolism", "fixed", 0.0, 0.0, 0.076, structural_range_basis
)

# 3. Read and validate the survival workbook -------------------------------

read_survival_sheet <- function(sheet, endpoint) {
  readxl::read_excel(workbook_path, sheet = sheet) |>
    mutate(endpoint = endpoint)
}

read_coordinates <- function(path = workbook_path) {
  x <- bind_rows(
    read_survival_sheet("PFS", "PFS"),
    read_survival_sheet("OS", "OS")
  )
  required <- c("population", "arm", "endpoint", "time_months", "survival")
  if (anyNA(x[required]) || any(x$survival < 0 | x$survival > 1) ||
    any(x$time_months < 0) || !all(x$arm %in% c("GIRE", "SOC"))) {
    stop("Invalid OS/PFS coordinates; use months and survival proportions.")
  }
  x |> arrange(population, arm, endpoint, time_months)
}

validate_inputs <- function() {
  stopifnot(
    !anyDuplicated(names(parameters)), all(is.finite(parameters)),
    all(parameters >= 0), parameters["u_pd"] <= parameters["u_pf"]
  )
  shares <- parameters[c("share_exemestane", "share_fulvestrant", "share_tamoxifen")]
  stopifnot(abs(sum(shares) - 1) < 1e-8)
  stopifnot(
    all(ae_incidence$events <= ae_incidence$n), all(ae_incidence$n > 0),
    all(abs(ae_incidence$probability - ae_incidence$events / ae_incidence$n) < 1e-8)
  )
  points <- read_coordinates()
  points |>
    group_by(population, arm, endpoint) |>
    group_walk(function(data, key) {
      if (data$time_months[1] != 0 || abs(data$survival[1] - 1) > 1e-6 ||
        any(diff(data$time_months) < 0) || any(diff(data$survival) > 0.002)) {
        stop("Check curve origin/order in ", paste(key, collapse = "/"))
      }
    })
  invisible(TRUE)
}

inputs <- list(
  p = parameters, table = input_labels,
  ae = ae_incidence, mortality = mortality,
  ae_duration_policy = ae_duration_policy, exposure = tibble()
)

# 4. Reconstruct survival and fit candidate distributions ------------------
# Reconstructed records approximate published KM evidence, not original IPD.
reconstruct_survival <- function(cfg) {
  points <- read_coordinates()
  risks <- bind_rows(read_survival_sheet("PFS_risk", "PFS"), read_survival_sheet("OS_risk", "OS"))
  events <- readxl::read_excel(workbook_path, sheet = "Survival_totals")
  out <- table_dir
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  bank <- list()
  diag <- risk_audit <- fits <- records <- overlays <- grids <- landmarks <- list()
  for (pop in unique(points$population)) {
    for (arm in c("GIRE", "SOC")) {
      for (end in c("PFS", "OS")) {
        key <- paste(pop, arm, end, sep = "_")
        d <- points |> filter(population == pop, .data$arm == .env$arm, endpoint == end)
        r <- risks |> filter(population == pop, .data$arm == .env$arm, endpoint == end)
        e <- events |> filter(population == pop, .data$arm == .env$arm, endpoint == end)
        # Sample the SAME extracted step function on a fine grid. Sparse vector
        # vertices otherwise make preprocessing lose long plateaus/large late drops.
        # These are computational points, not additional observations or patients.
        grid_time <- sort(unique(c(d$time_months, seq(0, max(d$time_months), by = .05))))
        grid <- tibble(time_months = grid_time, survival = approx(d$time_months, d$survival,
          xout = grid_time, method = "constant", f = 0, rule = 2
        )$y)
        # Label source coordinates separately from points on the same horizontal step.
        # Require at least 300 distinct times and retain every original coordinate.
        stopifnot(length(grid_time) >= 300L, all(d$time_months %in% grid_time))
        grids[[key]] <- mutate(grid, population = pop, arm, endpoint = end,
          origin = if_else(time_months %in% d$time_months, "Source", "Step interpolation")
        )
        prep <- IPDfromKM::preprocess(as.data.frame(grid),
          trisk = r$time_months, nrisk = r$n_at_risk, maxy = 1
        )
        invisible(capture.output(rebuilt <- IPDfromKM::getIPD(prep,
          armID = match(arm, c("GIRE", "SOC")),
          tot.events = e$events
        )))
        ipd <- as_tibble(rebuilt$IPD) |> transmute(time = time / 12, status, population = pop, arm, endpoint = end)
        km <- survival::survfit(survival::Surv(time, status) ~ 1, data = ipd)
        estimated <- summary(km, times = d$time_months / 12, extend = TRUE)$surv
        diag[[key]] <- tibble(key,
          n = nrow(ipd), reported_n = e$n,
          events = sum(ipd$status), reported_events = e$events,
          rmse = sqrt(mean((estimated - d$survival)^2)), max_error = max(abs(estimated - d$survival))
        )
        risk_audit[[key]] <- r |> mutate(
          reconstructed = map_int(time_months, ~ sum(ipd$time >= .x / 12)),
          difference = reconstructed - n_at_risk
        )
        records[[key]] <- ipd
        overlays[[key]] <- d |> mutate(reconstructed = estimated)
        landmarks[[key]] <- tibble(key,
          month = c(6, 12, 18),
          extracted = approx(d$time_months, d$survival, xout = c(6, 12, 18), method = "constant", f = 0, rule = 1)$y,
          reconstructed = summary(km, times = c(6, 12, 18) / 12, extend = TRUE)$surv,
          reconstructed_median_months = as.numeric(summary(km)$table["median"]) * 12
        )
        for (family in cfg$families) {
          warning_text <- character()
          fit <- tryCatch(withCallingHandlers(flexsurv::flexsurvreg(survival::Surv(time, status) ~ 1,
            data = ipd, dist = family
          ), warning = function(w) {
            warning_text <<- c(warning_text, conditionMessage(w))
            invokeRestart("muffleWarning")
          }), error = identity)
          ok <- inherits(fit, "flexsurvreg") && isTRUE(fit$opt$convergence == 0) && !is.null(fit$cov) && all(is.finite(fit$cov)) &&
            min(eigen(fit$cov, symmetric = TRUE)$values) > 0
          fits[[paste(key, family)]] <- tibble(key, family,
            valid = ok,
            aic = if (ok) AIC(fit) else NA_real_, bic = if (ok) BIC(fit) else NA_real_,
            note = if (inherits(fit, "error")) conditionMessage(fit) else paste(warning_text, collapse = "; ")
          )
          if (ok) bank[[paste(key, family, sep = "_")]] <- fit
        }
      }
    }
  }
  objects <- list(
    reconstruction_diagnostics = bind_rows(diag), risk_table_checks = bind_rows(risk_audit),
    candidate_fits = bind_rows(fits), reconstructed_records = bind_rows(records), curve_overlay = bind_rows(overlays),
    preprocessing_grid = bind_rows(grids), landmark_checks = bind_rows(landmarks)
  )
  iwalk(objects, ~ write_csv(.x, file.path(out, paste0(.y, ".csv"))))
  # Export the exact points used in reconstruction, separately for each endpoint.
  for (outcome in c("OS", "PFS")) {
    objects$preprocessing_grid |>
      filter(endpoint == outcome) |>
      write_csv(file.path(out, paste0(outcome, "_coordinates.csv")))
  }
  saveRDS(bank, file.path(result_dir, "candidate_fits.rds"))
  p <- objects$curve_overlay |>
    pivot_longer(c(survival, reconstructed), names_to = "series", values_to = "probability") |>
    ggplot(aes(time_months, probability, color = arm, linetype = series)) +
    geom_step(linewidth = .55) +
    facet_grid(population ~ endpoint) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_color_manual(values = c(GIRE = "#0072B2", SOC = "#D55E00")) +
    labs(
      x = "Months", y = "Survival", title = "Published curves and reconstructed survival",
      subtitle = "evERA | vector extraction and reconstruction require review"
    ) +
    publication_theme()
  save_plot(p, result_dir, "reconstruction", 9, 6)
  # Save every candidate before joint, noncrossing AIC selection below.
  projected <- imap_dfr(bank, function(fit, key) {
    family <- sub(".*_", "", key)
    pieces <- strsplit(key, "_")[[1]]
    tt <- seq(0, cfg$horizon, by = cfg$cycle)
    tibble(
      time = tt, survival = curve_survival(tt, list(fit = fit, family = family, theta = fit$res.t[, "est"])),
      population = pieces[1], arm = pieces[2], endpoint = pieces[3], family
    )
  })
  write_csv(projected, file.path(out, "candidate_projections.csv"))
  for (pop in c("ESR1m", "ITT")) {
    g <- projected |>
      filter(population == pop) |>
      ggplot(aes(time, survival, color = family)) +
      geom_line(linewidth = .5) +
      facet_grid(arm ~ endpoint) +
      coord_cartesian(xlim = c(0, 10), ylim = c(0, 1)) +
      labs(
        x = "Years", y = "Survival", title = paste(pop, "candidate extrapolations"),
        subtitle = "Unconstrained candidates; inspect full lifetime CSV before selection"
      ) +
      publication_theme()
    save_plot(g, result_dir, paste0(pop, "_candidates"), 9, 6)
  }
  invisible(objects)
}

curve_survival <- function(time, model) {
  args <- Map(function(b, f) f(b), as.list(model$theta), model$fit$dlist$inv.transforms)
  names(args) <- model$fit$dlist$pars
  args$q <- time
  args$lower.tail <- FALSE
  f <- switch(model$family,
    exp = stats::pexp,
    weibull = stats::pweibull,
    gompertz = flexsurv::pgompertz,
    lnorm = stats::plnorm,
    llogis = flexsurv::pllogis,
    gengamma = flexsurv::pgengamma
  )
  do.call(f, args)
}

background_hazard <- function(time, p, mortality) {
  ages <- floor(p["age"] + head(time, -1))
  j <- match(ages, mortality$age)
  if (anyNA(j)) stop("US mortality table does not cover attained ages")
  # Sex-specific survivors are mixed, rather than repeatedly mixing annual qx.
  qf <- mortality$qx_female[j]
  qm <- mortality$qx_male[j]
  if (any(!is.finite(c(qf, qm))) || any(c(qf, qm) < 0 | c(qf, qm) >= 1)) stop("Invalid life-table qx")
  sf <- exp(-c(0, cumsum(-log1p(-qf) * diff(time))))
  sm <- exp(-c(0, cumsum(-log1p(-qm) * diff(time))))
  -log(p["female_share"] * sf + (1 - p["female_share"]) * sm)
}

make_curves <- function(models, p, inputs, cfg) {
  t <- sort(unique(c(seq(0, cfg$horizon, by = cfg$cycle), cfg$horizon)))
  bg <- background_hazard(t, p, inputs$mortality)
  out <- map_dfr(c("GIRE", "SOC"), function(arm) {
    os_arm <- if (cfg$os_scenario == "equal_os") "SOC" else arm
    os <- curve_survival(t, models[[paste0(os_arm, "_OS")]])
    pf <- curve_survival(t, models[[paste0(arm, "_PFS")]])
    # Equal comparator hazard after 3 years preserves the survival accumulated
    # before that point; it is not the same as forcing identical OS curves.
    if (cfg$os_scenario == "equal_hazard_3y" && arm == "GIRE") {
      h <- -log(pmax(os, .Machine$double.xmin))
      hc <- -log(pmax(curve_survival(t, models$SOC_OS), .Machine$double.xmin))
      inc <- ifelse(head(t, -1) >= 3, diff(hc), diff(h))
      os <- exp(-c(0, cumsum(inc)))
    }
    if (cfg$os_scenario == "wane" && arm == "GIRE") {
      h <- -log(pmax(os, .Machine$double.xmin))
      hc <- -log(pmax(curve_survival(t, models$SOC_OS), .Machine$double.xmin))
      mid <- (head(t, -1) + tail(t, -1)) / 2
      weight <- if (cfg$fade_end == 2) as.numeric(mid < 2) else
        pmax(0, pmin(1, (cfg$fade_end - mid) / (cfg$fade_end - 2)))
      os <- exp(-c(0, cumsum(weight * diff(h) + (1 - weight) * diff(hc))))
    }
    h <- -log(pmax(os, .Machine$double.xmin))
    extra <- c(0, cumsum(pmax(diff(bg) - diff(h), 0)))
    # Floor all-cause mortality; the same additional hazard applies to PF.
    os <- os * exp(-extra)
    pf <- pf * exp(-extra)
    if (any(!is.finite(c(os, pf))) || any(pf > os + 1e-9) || any(diff(os) > 1e-8) || any(diff(pf) > 1e-8)) {
      stop("Incoherent survival curves: refit/review, do not clip PFS to OS")
    }
    tibble(arm, time = t, pf, os, pd = os - pf, dead = 1 - os)
  })
  out
}

# 5. Select minimum-AIC noncrossing PFS/OS pairs ----------------------------

# Select PFS and OS jointly within each arm/population. Summed marginal AIC is
# a pragmatic ranking criterion, not a joint likelihood (the endpoints correlate).
check_survival_pair <- function(pfs_model, os_model, horizon, step = 1 / 365.25) {
  times <- sort(unique(c(
    0, 10^seq(-8, log10(horizon), length.out = 150),
    seq(0, horizon, by = step), horizon
  )))
  log_survival <- function(t, model) {
    args <- Map(function(b, f) f(b), as.list(model$theta), model$fit$dlist$inv.transforms)
    names(args) <- model$fit$dlist$pars
    args$q <- t
    args$lower.tail <- FALSE
    args$log.p <- TRUE
    fun <- switch(model$family,
      exp = stats::pexp,
      weibull = stats::pweibull,
      gompertz = flexsurv::pgompertz,
      lnorm = stats::plnorm,
      llogis = flexsurv::pllogis,
      gengamma = flexsurv::pgengamma
    )
    do.call(fun, args)
  }
  lp <- log_survival(times, pfs_model)
  lo <- log_survival(times, os_model)
  # Infinite log survival means numerical underflow or an unusable tail.
  # Reject it rather than treating two zero probabilities as proof of ordering.
  valid <- all(is.finite(c(lp, lo))) && all(c(lp, lo) <= 1e-10) &&
    all(diff(lp) <= 1e-10) && all(diff(lo) <= 1e-10)
  if (!valid) {
    return(tibble(
      eligible = FALSE, maximum_log_ratio = NA_real_,
      maximum_excess = NA_real_, first_crossing_year = NA_real_,
      reason = "Invalid, increasing or numerically unresolved survival tail"
    ))
  }
  difference <- function(t) log_survival(t, pfs_model) - log_survival(t, os_model)
  delta <- lp - lo
  # Refine local maxima so a narrow crossing between grid points is less likely
  # to be missed. This is a numerical check over the stated horizon, not infinity.
  n <- length(times)
  peaks <- which(delta[2:(n - 1)] >= delta[1:(n - 2)] &
    delta[2:(n - 1)] >= delta[3:n] &
    (delta[2:(n - 1)] > delta[1:(n - 2)] | delta[2:(n - 1)] > delta[3:n])) + 1L
  peaks <- unique(c(2L, peaks, n - 1L))
  refined <- vapply(peaks, function(j) {
    optimize(difference, c(times[j - 1], times[j + 1]), maximum = TRUE, tol = 1e-10)$maximum
  }, numeric(1))
  points <- sort(unique(c(times, refined)))
  ratios <- difference(points)
  crossing <- ratios > 1e-10 # Log-scale roundoff tolerance, not probability clipping.
  tibble(
    peak_time = points[which.max(ratios)], eligible = !any(crossing), maximum_log_ratio = max(ratios),
    maximum_excess = max(exp(log_survival(points, pfs_model)) - exp(log_survival(points, os_model))),
    first_crossing_year = if (any(crossing)) min(points[crossing]) else NA_real_,
    reason = if (any(crossing)) "PFS exceeds OS" else "Passed daily grid and local peak refinement"
  )
}

# Marginal censored log likelihood on flexsurv's transformed scale.
# The two reconstructed endpoint samples have no patient linkage.
log_component <- function(f, b, t, event = FALSE) {
  a <- exp(b[1])
  s <- exp(b[2])
  if (any(!is.finite(b))) return(rep(-Inf, length(t)))
  if (f == "gengamma") {
    z <- (log(t) - b[1]) / s
    q <- b[3]
    if (abs(q) < 1e-5) return(log_component("lnorm", b, t, event))
    k <- q^-2
    y <- k * exp(q * z)
    if (event) return(dgamma(y, k, log = TRUE) + log(y * abs(q) / (s * t)))
    return(pgamma(y, k, lower.tail = q < 0, log.p = TRUE))
  }
  if (f == "gompertz") {
    h <- if (abs(b[1]) < 1e-9) s * t else s * expm1(b[1] * t) / b[1]
    return(if (event) b[2] + b[1] * t - h else -h)
  }
  if (event) {
    return(switch(f,
      exp = dexp(t, a, log = TRUE),
      weibull = dweibull(t, a, s, log = TRUE),
      lnorm = dlnorm(t, b[1], s, log = TRUE),
      llogis = dlogis(log(t), b[2], 1/a, log = TRUE) - log(t)
    ))
  }
  switch(f,
    exp = -a * t,
    weibull = -(t/s)^a,
    lnorm = plnorm(t, b[1], s, lower.tail = FALSE, log.p = TRUE),
    llogis = plogis(log(t), b[2], 1/a, lower.tail = FALSE, log.p = TRUE)
  )
}

loss_function <- function(f, data) {
  deaths <- data$time[data$status == 1]
  censored <- data$time[data$status == 0 & data$time > 0]
  function(b) {
    value <- -sum(log_component(f, b, deaths, TRUE), log_component(f, b, censored))
    if (is.finite(value)) value else 1e15
  }
}

# Start at separate marginal estimates. Add violating times to the constraint
# set until an independent dense check passes. Never trim fitted curves.
ordered_fit <- function(pair, samples, horizon, bootstrap = FALSE) {
  fp <- pair[[1]]$family
  fo <- pair[[2]]$family
  p <- loss_function(fp, samples[[1]])
  o <- loss_function(fo, samples[[2]])
  initial <- lapply(pair, function(x) unname(x$theta))
  if (bootstrap) {
    initial <- Map(function(fun, b) {
      fit <- nlminb(b, fun, control = list(rel.tol = 1e-9))
      if (fit$convergence != 0) {
        fit <- optim(b, fun, method = "BFGS", control = list(maxit = 1000))
        if (fit$convergence != 0) stop("Marginal optimization failed")
      }
      fit$par
    }, list(p, o), initial)
  }
  idx <- seq_along(initial[[1]])
  start <- unlist(initial, use.names = FALSE)
  loss <- function(x) p(x[idx]) + o(x[-idx])
  gap <- function(x, t) {
    hp <- -log_component(fp, x[idx], t)
    ho <- -log_component(fo, x[-idx], t)
    # Log scaling improves resolution near zero. Allow less than the
    # independent audit tolerance of 1e-10 on the log survival scale.
    log(ho + 1e-12) - log(hp + 2e-11) + 1e-8
  }
  grid <- exp(seq(log(1e-8), log(horizon), length.out = 100))
  x <- start
  active <- FALSE
  for (iteration in 0:10) {
    pair[[1]]$theta <- x[idx]
    pair[[2]]$theta <- x[-idx]
    audit <- check_survival_pair(pair[[1]], pair[[2]], horizon)
    if (audit$eligible) {
      return(list(pair = pair, score = 2 * (loss(x) + length(x)),
                  active = active, excess = audit$maximum_log_ratio))
    }
    if (!is.finite(audit$maximum_log_ratio)) stop("Unresolved tail")
    active <- TRUE
    grid <- sort(unique(c(grid, audit$peak_time)))
    constraints <- function(b) gap(b, grid)
    fit <- tryCatch(nloptr::slsqp(x, fn = loss, hin = constraints,
                         deprecatedBehavior = FALSE,
                         control = list(xtol_rel = 1e-9, maxeval = 400)),
      error = function(e) list(convergence = -1))
    if (!fit$convergence %in% 1:4) {
      fit <- nloptr::cobyla(start, fn = loss, hin = constraints,
        deprecatedBehavior = FALSE, control = list(xtol_rel = 1e-7, maxeval = 5000))
    }
    if (!fit$convergence %in% 1:4) {
      fit <- nloptr::slsqp(unlist(lapply(pair, function(m) unname(m$fit$res.t[, "est"]))),
        fn = loss, hin = constraints, deprecatedBehavior = FALSE,
        control = list(xtol_rel = 1e-8, maxeval = 1000))
      if (!fit$convergence %in% 1:4) {
        # A difficult resample may exhaust the first evaluation budget.
        # Retry the same sample under the same constraints, never replace it.
        fit <- nloptr::cobyla(start, fn = loss, hin = constraints,
          deprecatedBehavior = FALSE, control = list(xtol_rel = 1e-7, maxeval = 50000))
        if (!fit$convergence %in% 1:4) stop("Restart status ", fit$convergence)
      }
    }
    x <- fit$par
  }
  stop("Ordering failed after refinement")
}

# The separate maximum likelihood fits give a lower bound on each pair's
# constrained score. A bound above the best feasible score cannot win.
select_pairs <- function(bank, records, cfg) {
  winners <- alternatives <- list()
  rows <- list()
  for (pop in c("ESR1m", "ITT")) for (arm in c("GIRE", "SOC")) {
    key <- paste(pop, arm, sep = "_")
    samples <- endpoint_samples(records, pop, arm)
    model <- function(endpoint, family) {
      fit <- bank[[paste(key, endpoint, family, sep = "_")]]
      list(fit = fit, family = family, theta = fit$res.t[, "est"])
    }
    candidates <- expand_grid(pfs = cfg$families, os = cfg$families) |>
      mutate(lower_bound = map_dbl(pfs, ~ model("PFS", .x)$fit$AIC) +
               map_dbl(os, ~ model("OS", .x)$fit$AIC)) |>
      arrange(lower_bound)
    best <- Inf
    for (i in seq_len(nrow(candidates))) {
      row <- candidates[i, ]
      same <- row$pfs == row$os
      pair <- list(model("PFS", row$pfs), model("OS", row$os))
      names(pair) <- paste(arm, c("PFS", "OS"), sep = "_")
      audit <- check_survival_pair(pair[[1]], pair[[2]], cfg$horizon)
      ans <- NULL
      status <- "Excluded by lower bound"
      if (audit$eligible || same || row$lower_bound <= best + 1e-5) {
        ans <- tryCatch(ordered_fit(pair, samples, cfg$horizon), error = identity)
        if (inherits(ans, "error")) {
          status <- conditionMessage(ans)
          ans <- NULL
        } else {
          status <- if (ans$active) "Constrained refit" else "Already ordered"
          if (ans$score < best) {
            best <- ans$score
            winners[[key]] <- ans$pair
          }
          if (same) alternatives[[paste(key, row$pfs)]] <- ans$pair
        }
      }
      rows[[length(rows) + 1]] <- mutate(row, population = pop, strategy = arm,
        status = status, score = if (is.null(ans)) NA_real_ else ans$score,
        initial_excess = audit$maximum_log_ratio,
        final_excess = if (is.null(ans)) NA_real_ else ans$excess)
    }
    message(key, " best score ", best)
  }
  ranking <- bind_rows(rows) |>
    group_by(population, strategy) |>
    mutate(delta = score - min(score, na.rm = TRUE), selected = !is.na(delta) & delta == 0) |>
    arrange(score, .by_group = TRUE) |> ungroup()
  write_csv(ranking, file.path(table_dir, "aic_pair_ranking.csv"))
  write_csv(filter(ranking, selected), file.path(table_dir, "aic_selected.csv"))
  stopifnot(sum(ranking$selected) == 4,
            !any(is.na(ranking$score) & ranking$lower_bound <=
                   ave(ranking$score, ranking$population, ranking$strategy,
                       FUN = function(v) min(v, na.rm = TRUE))))
  list(winners = winners, alternatives = alternatives)
}

endpoint_samples <- function(records, pop, strategy) {
  lapply(c("PFS", "OS"), function(ep) {
    records[records$population == pop & records$arm == strategy & records$endpoint == ep, ]
  })
}

# Independent endpoint resampling preserves marginal information only.
# The two refitted parameter vectors stay together in every PSA draw.
refit_one <- function(job) {
  arm <- job$arm
  samples <- Map(function(d, i) d[i, ], strata[[arm]], job$indices)
  pair <- selected_pairs[[arm]]
  tryCatch({
    fit <- ordered_fit(pair, samples, horizon, TRUE)
    list(theta = lapply(fit$pair, function(m) m$theta),
         active = fit$active, excess = fit$excess)
  }, error = function(e) list(error = conditionMessage(e)))
}

bootstrap_pairs <- function(selection, records, cfg) {
  arms <- c("GIRE", "SOC")
  horizon <- cfg$horizon
  selected_pairs <- setNames(selection$winners[paste(cfg$population, arms, sep = "_")], arms)
  strata <- setNames(lapply(arms, function(a) endpoint_samples(records, cfg$population, a)), arms)
  set.seed(cfg$seed + 1L)
  jobs <- lapply(rep(arms, each = cfg$bootstrap_n), function(arm) {
    list(arm = arm, indices = lapply(strata[[arm]], function(d) {
      sample.int(nrow(d), replace = TRUE)
    }))
  })
  cluster <- parallel::makeCluster(cfg$psa_workers)
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterCall(cluster, function(paths) {
    .libPaths(paths)
    suppressPackageStartupMessages(library(tidyverse))
    NULL
  }, .libPaths())
  parallel::clusterExport(cluster, c("strata", "selected_pairs", "horizon",
    "ordered_fit", "check_survival_pair", "loss_function", "log_component"),
    envir = environment())
  fits <- parallel::parLapplyLB(cluster, jobs, refit_one, chunk.size = 10)
  saveRDS(fits, file.path(result_dir, "bootstrap_refits.rds"))
  audit <- tibble(arm = rep(arms, each = cfg$bootstrap_n),
    id = rep(seq_len(cfg$bootstrap_n), 2),
    error = map_chr(fits, "error", .default = ""),
    constrained = map_lgl(fits, "active", .default = NA),
    maximum_log_ratio = map_dbl(fits, "excess", .default = NA_real_))
  write_csv(audit, file.path(table_dir, "bootstrap_audit.csv"))
  if (any(nzchar(audit$error))) stop("Bootstrap fit failure. Inspect bootstrap_audit.csv")
  draws <- split(map(fits, "theta"), audit$arm)
  coefs <- imap_dfr(draws, function(bank, arm) {
    mat <- do.call(rbind, lapply(bank, unlist))
    colnames(mat) <- unlist(imap(selected_pairs[[arm]], function(m, key) {
      paste(key, m$family, m$fit$dlist$pars, sep = "_")
    }))
    colnames(mat) <- make.unique(colnames(mat))
    as_tibble(mat) |> mutate(strategy = arm, id = row_number())
  })
  write_csv(coefs, file.path(table_dir, "bootstrap_parameters.csv"))
  draws
}


# 6. Calculate state occupancy, costs and QALYs -----------------------------

# Three-state partitioned survival model. All time variables are years here.
trapz <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)

# Include the precise stopping time, even when it falls between cycle boundaries.
integrate_until <- function(t, y, stop_time) {
  end <- min(stop_time, max(t))
  if (end <= min(t)) {
    return(0)
  }
  times <- sort(unique(c(t[t < end], end)))
  trapz(times, approx(t, y, xout = times, rule = 1)$y)
}

# Clinical days 1,15,29 correspond to elapsed days 0,14,28.
# Final protocol v4 Table2, printedp61 / combined PDFp227: 28-day cycles.
fulvestrant_visits <- function(horizon_years) {
  end <- horizon_years * 365.25
  days <- sort(unique(c(0, 14, 28 * seq_len(floor(end / 28)))))
  days[days <= end] / 365.25
}

on_treatment <- function(t, curve, inputs, pop, arm, component, cfg) {
  # Reference simplification of protocol stopping rules: all PF patients remain
  # treated. Early permanent discontinuation and permitted CNS-only continuation
  # are not identified by PFS. Never truncate this curve at trial follow-up.
  if (cfg$exposure %in% c("everolimus", "both")) {
    if (cfg$exposure == "everolimus" && component == "endocrine") return(curve$pf)
    med <- if (arm == "GIRE") c(endocrine = 7.1, everolimus = 6.0) else
      c(endocrine = 4.6, everolimus = 4.1)
    ratio <- unname(med[component]) / ifelse(arm == "GIRE", 8.8, 5.5)
    # Continue the fitted exposure curve beyond the model grid using a
    # constant final hazard when evaluating the accelerated time scale.
    shifted <- t / ratio
    log_pf <- log(pmax(curve$pf, .Machine$double.xmin))
    last_rate <- -tail(diff(log_pf) / diff(t), 1)
    value <- exp(approx(t, log_pf, xout = shifted, rule = 2)$y -
      last_rate * pmax(shifted - max(t), 0))
    stopifnot(all(value <= curve$pf + 1e-9), all(diff(value) <= 1e-9))
    return(value)
  }
  if (cfg$exposure == "pfs_proxy") {
    return(curve$pf)
  }
  x <- inputs$exposure |>
    filter(population == pop, .data$arm == .env$arm, .data$component == .env$component) |>
    arrange(time_months)
  if (nrow(x) < 2 || x$time_months[1] != 0 || tail(x$time_months, 1) < max(t) * 12) {
    stop("Treatment exposure must cover the full horizon: ", pop, "/", arm, "/", component)
  }
  s <- x$probability_on_treatment
  if (anyNA(s) || any(s < 0 | s > 1) || any(diff(s) > 1e-8)) stop("Invalid treatment-exposure curve")
  value <- approx(x$time_months / 12, s, xout = t, rule = 1)$y
  if (any(value > curve$os + 1e-8)) stop("Treatment exposure exceeds survival")
  value
}

# Duration assumptions are expressed in days, independently of the integration step.
# Only the named evidence group changes in each structural scenario.
ae_duration_days <- function(p, events, inputs, cfg) {
  days <- unname(p[paste0("ae_days_", events)])
  scenario <- cfg$ae_duration_scenario
  if (is.null(scenario)) scenario <- "reference"
  if (scenario != "reference") {
    policy <- inputs$ae_duration_policy
    if (is.null(policy) || anyDuplicated(policy$event)) {
      stop("AE duration scenarios require a unique event policy")
    }
    basis <- policy$duration_basis[match(events, policy$event)]
    if (anyNA(basis)) stop("AE duration policy does not cover all events")
    if (scenario %in% c("acute_7", "acute_14", "acute_56")) {
      days[basis == "assumed_acute"] <- as.numeric(sub("acute_", "", scenario))
    } else if (scenario %in% c("persistent_90", "persistent_180", "persistent_365")) {
      days[basis == "assumed_persistent_component"] <-
        as.numeric(sub("persistent_", "", scenario))
    } else if (scenario == "external_proxies_28") {
      days[basis %in% c("external_mean_proxy", "external_expert_proxy")] <- 28
    } else if (scenario == "recovery_proxies_28") {
      days[basis == "same_drug_recovery_proxy"] <- 28
    } else {
      stop("Unknown AE duration scenario: ", scenario)
    }
  }
  if (length(days) != length(events) || anyNA(days) ||
    any(!is.finite(days) | days < 0)) {
    stop("Missing or invalid AE duration")
  }
  days
}

evaluate_model <- function(p, models, inputs, cfg, curves = NULL) {
  if (is.null(curves)) curves <- make_curves(models, p, inputs, cfg)
  result <- map_dfr(c("GIRE", "SOC"), function(arm) {
    d <- curves |> filter(.data$arm == .env$arm)
    t <- d$time
    dc <- (1 + cfg$discount_cost)^(-t)
    dq <- (1 + cfg$discount_qaly)^(-t)
    et <- on_treatment(t, d, inputs, cfg$population, arm, "endocrine", cfg)
    evero <- on_treatment(t, d, inputs, cfg$population, arm, "everolimus", cfg)
    rdi <- p[paste0("rdi_", arm)]
    # Scheduled dispensing assumption: do not reduce acquisition for unused tablets.
    # Observed mean GIRE dose intensity was 95.98% (ESMO2025 slide16); this is
    # distinct from the prohibition on dose reductions. Explore consumption pricing separately.
    gire_days <- if (arm == "GIRE") trapz(t, et * dc) * 365.25 else 0
    cost_gire <- cfg$price * gire_days
    cost_evero <- trapz(t, evero * dc) * 365.25 * p["cost_everolimus_day"] * rdi
    cost_et <- cost_admin <- 0
    if (arm == "SOC") {
      oral_daily <- p["share_exemestane"] * p["cost_exemestane_day"] +
        p["share_tamoxifen"] * p["cost_tamoxifen_day"]
      cost_et <- trapz(t, et * dc) * 365.25 * oral_daily
      # Fulvestrant 500 mg on days 0,14,28, then every 28 days.
      visits <- fulvestrant_visits(cfg$horizon)
      dose_prob <- approx(t, et, xout = visits, rule = 1)$y
      weighted_visits <- sum(dose_prob * (1 + cfg$discount_cost)^(-visits)) * p["share_fulvestrant"]
      cost_et <- cost_et + weighted_visits * p["cost_fulvestrant_500mg"]
      cost_admin <- weighted_visits * p["cost_fulvestrant_admin"]
    }
    cost_suppression <- trapz(t, et * dc) * 12 * p[paste0("suppression_share_", arm)] * p["cost_suppression_month"]
    # Scheduled mouthwash ends at 8 weeks, or earlier if everolimus stops.
    # Later reactive mouthwash is included in AE management, not counted twice here.
    cost_prophylaxis <- integrate_until(t, evero * dc, cfg$mouthwash_days / 365.25) *
      12 * p["cost_mouthwash_month"]
    cost_monitor <- trapz(t, d$pf * dc) * 12 * p["cost_pf_month"]
    cost_pd <- trapz(t, d$pd * dc) * 12 * p["cost_pd_month"]
    cost_subseq <- trapz(t, d$pd * dc) * 12 * p[paste0("cost_subsequent_", arm, "_month")]
    # Death is already included in OS. Terminal expenditure adds no extra deaths.
    midpoint <- (head(t, -1) + tail(t, -1)) / 2
    cost_terminal <- sum(diff(d$dead) * (1 + cfg$discount_cost)^(-midpoint)) * p["cost_terminal"]
    ae <- inputs$ae |> filter(.data$arm == .env$arm)
    # One cumulative cost per affected patient. Wong claims costs already include
    # downstream episode spending; do not multiply them by AE days or admissions.
    ae_cost <- sum(ae$probability * p[paste0("ae_cost_", ae$event)])
    # One expected episode per affected patient, accounted for at time zero.
    # Converting days to years happens once; do not multiply by cycle length.
    duration_days <- ae_duration_days(p, ae$event, inputs, cfg)
    ae_loss <- sum(ae$probability * p[paste0("ae_loss_", ae$event)] * duration_days / 365.25)
    qalys <- trapz(t, (d$pf * p["u_pf"] + d$pd * p["u_pd"]) * dq) - ae_loss
    tibble(arm,
      life_years = trapz(t, d$os), discounted_ly = trapz(t, d$os * dq),
      pf_years = trapz(t, d$pf), pd_years = trapz(t, d$pd), qaly = qalys,
      cost_gire, cost_evero, cost_et, cost_admin, cost_suppression, cost_prophylaxis,
      cost_monitor, cost_pd, cost_subseq, cost_terminal, ae_cost, ae_loss,
      cost = cost_gire + cost_evero + cost_et + cost_admin + cost_suppression + cost_prophylaxis +
        cost_monitor + cost_pd + cost_subseq + cost_terminal + ae_cost,
      discounted_gire_days = gire_days, residual_os = tail(d$os, 1)
    )
  })
  if (any(!is.finite(result$cost)) || any(!is.finite(result$qaly))) stop("Nonfinite outcomes")
  result
}

incremental <- function(results, wtp) {
  g <- results |> filter(arm == "GIRE")
  s <- results |> filter(arm == "SOC")
  dc <- g$cost - s$cost
  dq <- g$qaly - s$qaly
  tibble(
    ceiling_daily = (wtp * dq - dc) / g$discounted_gire_days,
    delta_cost = dc, delta_qaly = dq, delta_ly = g$life_years - s$life_years,
    inmb = wtp * dq - dc,
    icer = ifelse(dq > 0 & dc >= 0, dc / dq, NA_real_),
    interpretation = case_when(
      dq > 0 & dc < 0 ~ "Dominant", dq < 0 & dc > 0 ~ "Dominated",
      dq > 0 ~ "More effective; higher/equal cost", dq < 0 ~ "Less effective; lower/equal cost", TRUE ~ "Equal QALYs"
    )
  )
}

price_thresholds <- function(base, cfg) {
  # Subtract any scenario price first: compute the intercept independently.
  b <- base |> mutate(cost = cost - cost_gire)
  inc <- incremental(b, cfg$wtp)
  exposure <- b$discounted_gire_days[b$arm == "GIRE"]
  tibble(
    wtp = c(50000, 100000, 150000, 200000),
    max_daily_price = (wtp * inc$delta_qaly - inc$delta_cost) / exposure
  ) |>
    mutate(
      max_28day_price = 28 * max_daily_price,
      interpretation = if_else(max_daily_price < 0, "Not cost-effective even at zero acquisition price",
        "Maximum cost-effective payment"
      )
    )
}

# 7. Deterministic and probabilistic sensitivity analysis -------------------

# Source-derived bounds replace explicit provisional uncertainty assumptions.
uncertainty_table <- function(p, cfg, use_source_overrides = TRUE) {
  x <- tibble(id = names(p), value = as.numeric(p)) |>
    mutate(
      distribution = case_when(
        startsWith(id, "cost_") | startsWith(id, "ae_cost_") | startsWith(id, "ae_days_") ~ "gamma",
        id %in% c("u_pf", "u_pd") | startsWith(id, "ae_loss_") ~ "beta", TRUE ~ "fixed"
      ),
      sd = case_when(
        # Approximate SE of each group mean from reported SD and group size.
        id == "u_pf" ~ 0.18 / sqrt(89), id == "u_pd" ~ 0.25 / sqrt(29),
        distribution == "gamma" ~ value * cfg$economic_cv,
        distribution == "beta" ~ pmin(cfg$utility_sd, sqrt(pmax(0, value * (1 - value))) * .5), TRUE ~ 0
      ),
      low = if_else(distribution == "fixed", value, pmax(0, value - 1.96 * sd)),
      high = if_else(distribution == "beta", pmin(1, value + 1.96 * sd), value + 1.96 * sd),
      basis = case_when(
        id %in% c("u_pf", "u_pd") ~ "Lambert-Obry 2018 Table II, approximate SE from SD / sqrt(n)",
        distribution == "fixed" ~ "Held constant",
        TRUE ~ "Assumed dispersion for sensitivity analysis"
      )
    )
  if (use_source_overrides) {
    over <- uncertainty_overrides
    if (nrow(over)) {
      for (i in seq_len(nrow(over))) {
        j <- match(over$id[i], x$id)
        if (is.na(j)) stop("Unknown uncertainty ID")
        for (k in c("distribution", "sd", "low", "high", "basis")) x[j, k] <- over[i, k]
      }
    }
  }
  # Assumed durations have structural ranges rather than sampling SEs.
  # Keep them fixed in PSA; OWSA and explicit joint scenarios explore uncertainty.
  if (use_source_overrides) {
    policy <- ae_duration_policy |>
      filter(duration_basis %in% c("assumed_acute", "assumed_persistent_component"))
    for (j in seq_len(nrow(policy))) {
      k <- match(paste0("ae_days_", policy$event[j]), x$id)
      if (is.na(k)) stop("Duration policy ID missing from inputs")
      acute <- policy$duration_basis[j] == "assumed_acute"
      x$distribution[k] <- "fixed"
      x$sd[k] <- 0
      x$low[k] <- if (acute) min(7, x$value[k]) else min(28, x$value[k])
      x$high[k] <- max(if (acute) 56 else 365, x$value[k])
      x$basis[k] <- "Analyst duration assumption; fixed in PSA, structural scenarios and OWSA; bounds are not confidence limits"
    }
  }
  if (any(x$low > x$value | x$high < x$value | x$sd < 0) || anyNA(x)) stop("Invalid uncertainty inputs")
  x
}

draw_economic <- function(u) {
  v <- pmap_dbl(u[c("value", "distribution", "sd")], function(value, distribution, sd) {
    if (sd == 0 || distribution == "fixed") {
      return(value)
    }
    switch(distribution,
      gamma = rgamma(1, shape = (value / sd)^2, scale = sd^2 / value),
      beta = {
        k <- value * (1 - value) / sd^2 - 1
        if (k <= 0) stop("Invalid beta SE")
        rbeta(1, value * k, (1 - value) * k)
      },
      stop("Unsupported distribution")
    )
  })
  setNames(v, u$id)
}



analyse_psa <- function(psa, cfg) {
  wide <- function(col) {
    psa$results |>
      select(draw, arm, all_of(col)) |>
      pivot_wider(names_from = arm, values_from = all_of(col)) |>
      arrange(draw) |>
      select(GIRE, SOC) |>
      as.data.frame()
  }
  cost <- wide("cost")
  qaly <- wide("qaly")
  obj <- dampack::make_psa_obj(
    cost = cost, effectiveness = qaly, parameters = as.data.frame(psa$parameters),
    strategies = c("GIRE", "SOC"), currency = "$"
  )
  pair <- psa$results |>
    group_by(draw) |>
    group_modify(~ incremental(.x, cfg$wtp)) |>
    ungroup()
  ce <- map_dfr(cfg$wtp_grid, function(w) {
    nmb <- w * as.matrix(qaly) - as.matrix(cost)
    # Split exact ties equally rather than favoring an arm by column position.
    mx <- apply(nmb, 1, max)
    wins <- nmb == mx
    wins <- wins / rowSums(wins)
    tibble(
      wtp = w, arm = c("GIRE", "SOC"), probability = colMeans(wins),
      mcse = apply(wins, 2, sd) / sqrt(nrow(wins))
    )
  })
  checkpoints <- unique(c(100, 500, 1000, 2000, 5000, 7500, nrow(cost)))
  checkpoints <- checkpoints[checkpoints <= nrow(cost)]
  convergence <- map_dfr(checkpoints, function(n) {
    tibble(
      draws = n,
      mean_inmb = mean(head(pair$inmb, n)), mcse_inmb = sd(head(pair$inmb, n)) / sqrt(n),
      probability = mean(head(pair$inmb, n) > 0)
    )
  })
  list(
    object = obj, pairwise = pair, ceac = ce, convergence = convergence,
    darth_ceac = dampack::ceac(cfg$wtp_grid, obj), evpi = dampack::calc_evpi(psa = obj, wtp = cfg$wtp_grid)
  )
}

run_owsa <- function(p, models, inputs, cfg, u) {
  ranges <- u |>
    filter(low < high) |>
    pivot_longer(c(low, high), names_to = "bound", values_to = "input_value")
  rows <- map_dfr(seq_len(nrow(ranges)), function(i) {
    pp <- p
    pp[ranges$id[i]] <- ranges$input_value[i]
    tryCatch(
      evaluate_model(pp, models, inputs, cfg) |> incremental(cfg$wtp) |>
        mutate(id = ranges$id[i], bound = ranges$bound[i], input_value = ranges$input_value[i], status = "Evaluated", reason = ""),
      error = function(e) {
        tibble(
          id = ranges$id[i], bound = ranges$bound[i], input_value = ranges$input_value[i],
          status = "Not evaluable", reason = conditionMessage(e)
        )
      }
    )
  })
  # Transformed survival coefficients are also varied one at a time.
  surv <- imap_dfr(models, function(m, key) {
    map_dfr(seq_along(m$theta), function(j) {
      map_dfr(c(-1, 1), function(sign) {
        mm <- models
        mm[[key]]$theta[j] <- m$theta[j] + sign * 1.96 *
          sd(map_dbl(draws[[sub("_.*", "", key)]], ~ .x[[key]][j]))
        tryCatch(
          evaluate_model(p, mm, inputs, cfg) |> incremental(cfg$wtp) |>
            mutate(id = paste(key, m$fit$dlist$pars[j]), bound = ifelse(sign < 0, "low", "high"), status = "Evaluated", reason = ""),
          error = function(e) {
            tibble(
              id = paste(key, m$fit$dlist$pars[j]), bound = ifelse(sign < 0, "low", "high"),
              status = "Not evaluable", reason = conditionMessage(e)
            )
          }
        )
      })
    })
  })
  bind_rows(rows, surv)
}

# Structural transfer uncertainty is explored jointly; no invented sampling SEs.
# These alternatives do not overwrite the workbook's reference assumptions.
economic_proxy_scenarios <- function(p) {
  losses <- paste0("ae_loss_", c(
    "ast_increased", "alt_increased", "hypokalemia",
    "weight_decreased", "insomnia", "renal_dysfunction", "venous_thromboembolism"
  ))
  required <- c(
    losses, "ae_cost_insomnia", "ae_cost_ast_increased",
    "ae_cost_weight_decreased", "cost_terminal",
    "cost_subsequent_GIRE_month", "cost_subsequent_SOC_month"
  )
  if (!all(required %in% names(p))) stop("Missing economic proxy scenario input")
  change <- function(ids, values) {
    out <- p
    out[ids] <- values
    out
  }
  sub <- c("cost_subsequent_GIRE_month", "cost_subsequent_SOC_month")
  overlap <- c(
    "ae_loss_ast_increased", "ae_cost_ast_increased",
    "ae_loss_weight_decreased", "ae_cost_weight_decreased"
  )
  list(
    # US utilities by treatment line are proxies only. Line and progression differ.
    "US line proxies (Ndirangu 2024)" = change(c("u_pf", "u_pd"), c(.77, .71)),
    "US-weighted first line (Tarantino 2025)" = change(c("u_pf", "u_pd"), c(.7894, .7342)),
    "UK standard gamble (Lloyd 2006)" = change(c("u_pf", "u_pd"), c(.715, .443)),
    "No additional AE disutility" = change(grep("^ae_loss_", names(p), value = TRUE), 0),
    "Medicaid fee for service" = change("cost_everolimus_day", 26.92),
    "Medicaid managed care" = change("cost_everolimus_day", 52.09),
    "New AE utility proxies: zero" = change(losses, 0),
    "New AE utility proxies: doubled" = change(losses, pmin(1, 2 * p[losses])),
    "Insomnia excess cost excluded" = change("ae_cost_insomnia", 0),
    "Subsequent costs halved in both arms" = change(sub, p[sub] * .5),
    "Subsequent costs increased 50% in both arms" = change(sub, p[sub] * 1.5),
    "Terminal excess excluded" = change("cost_terminal", 0),
    "Terminal excess doubled" = change("cost_terminal", p["cost_terminal"] * 2),
    "Full AST-ALT and weight-appetite overlap bound" = change(overlap, 0)
  )
}

run_scenarios <- function(p, models, inputs, cfg, bank = NULL) {
  settings <- list(
    "20-year horizon" = list(horizon = 20), "30-year horizon" = list(horizon = 30),
    "40-year horizon" = list(horizon = 40), "50-year horizon" = list(horizon = 50),
    "52 intervals per year" = list(cycle = 1/52),
    "No discounting" = list(discount_cost = 0, discount_qaly = 0), "5% discounting" = list(discount_cost = .05, discount_qaly = .05),
    "Common OS" = list(os_scenario = "equal_os"), "Equal OS hazard after 3 years" = list(os_scenario = "equal_hazard_3y"),
    "Observed component exposure (requires data)" = list(exposure = "observed"), "Half-cycle integration" = list(cycle = cfg$cycle / 2)
  )
  duration_settings <- list(
    "Assumed acute AE durations: 7 days" = "acute_7",
    "Assumed acute AE durations: 14 days" = "acute_14",
    "Assumed acute AE durations: 56 days" = "acute_56",
    "Potentially persistent AE burden: 90 days" = "persistent_90",
    "Potentially persistent AE burden: 180 days" = "persistent_180",
    "Potentially persistent AE burden: 365 days" = "persistent_365",
    "External AE duration proxies replaced by 28 days" = "external_proxies_28",
    "BOLERO recovery proxies replaced by 28 days" = "recovery_proxies_28"
  )
  settings <- c(settings, map(duration_settings, ~ list(ae_duration_scenario = .x)))
  standard <- imap_dfr(settings, function(setting, name) {
    tryCatch(
      evaluate_model(p, models, inputs, modifyList(cfg, setting)) |>
        incremental(cfg$wtp) |> mutate(scenario = name, status = "Evaluated", reason = ""),
      error = function(e) tibble(scenario = name, status = "Not evaluable", reason = conditionMessage(e))
    )
  })
  proxy <- imap_dfr(economic_proxy_scenarios(p), function(pp, name) {
    tryCatch(
      evaluate_model(pp, models, inputs, cfg) |> incremental(cfg$wtp) |>
        mutate(scenario = name, status = "Evaluated", reason = ""),
      error = function(e) tibble(scenario = name, status = "Not evaluable", reason = conditionMessage(e))
    )
  })
  standard <- bind_rows(standard, proxy)
  if (is.null(bank)) {
    return(standard)
  }
  alternative <- map_dfr(cfg$families, function(family) {
    name <- paste("All four curves:", family)
    tryCatch(
      {
        mm <- c(selection$alternatives[[paste(paste0(cfg$population, "_GIRE"), family) ]],
                selection$alternatives[[paste(paste0(cfg$population, "_SOC"), family) ]])

        for (arm in c("GIRE", "SOC")) {
          pair <- check_survival_pair(mm[[paste0(arm, "_PFS")]], mm[[paste0(arm, "_OS")]], cfg$horizon)
          if (!pair$eligible) stop(arm, ": ", pair$reason)
        }
        evaluate_model(p, mm, inputs, cfg) |>
          incremental(cfg$wtp) |>
          mutate(scenario = name, status = "Evaluated", reason = "")
      },
      error = function(e) tibble(scenario = name, status = "Not evaluable", reason = conditionMessage(e))
    )
  })
  bind_rows(standard, alternative)
}
# All bootstrap pairs have already passed the dense survival audit.
run_bootstrap_psa <- function(p, models, inputs, cfg, u, directory, draws) {

  set.seed(cfg$seed)
  results <- parameters <- vector("list", cfg$psa_n)
  attempts <- accepted <- 0L
  reasons <- character()
  workers <- min(cfg$psa_workers, parallel::detectCores(logical = FALSE))
  if (!is.finite(workers)) workers <- 1L

  evaluate_proposal <- function(proposal) {
    pp <- proposal$parameters
    mm <- map2(models, proposal$theta[names(models)], function(model, theta) {
      model$theta <- theta
      model
    })
    ii <- inputs
    ii$ae$probability <- proposal$ae_probability
    tryCatch(
      {
        if (pp["u_pd"] > pp["u_pf"]) stop("Utility ordering")


        list(result = evaluate_model(pp, mm, ii, cfg), reason = NULL)
      },
      error = function(e) list(result = NULL, reason = conditionMessage(e))
    )
  }

  cluster <- NULL
  if (workers > 1) {
    cluster <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(paths) {
      .libPaths(paths)
      suppressPackageStartupMessages(library(tidyverse))
      NULL
    }, .libPaths())
    parallel::clusterExport(cluster, c(
      "models", "inputs", "cfg", "curve_survival", "background_hazard",
      "make_curves", "check_survival_pair", "evaluate_model", "on_treatment",
      "fulvestrant_visits", "integrate_until", "trapz", "ae_duration_days"
    ), envir = environment())
    # Resolve large model objects once on each worker, not in every proposal.
    environment(evaluate_proposal) <- .GlobalEnv
  }

  while (accepted < cfg$psa_n && attempts < cfg$psa_n * 20L) {
    batch_n <- min(100L, cfg$psa_n * 20L - attempts)
    proposals <- map(seq_len(batch_n), function(i) {
      pp <- draw_economic(u)
      theta <- c(draws$GIRE[[sample.int(cfg$bootstrap_n, 1)]],
                 draws$SOC[[sample.int(cfg$bootstrap_n, 1)]])
      ae_probability <- rbeta(
        nrow(inputs$ae), inputs$ae$events + 0.5,
        inputs$ae$n - inputs$ae$events + 0.5
      )
      list(parameters = pp, theta = theta, ae_probability = ae_probability)
    })
    outcomes <- if (is.null(cluster)) {
      lapply(proposals, evaluate_proposal)
    } else {
      parallel::parLapply(cluster, proposals, evaluate_proposal)
    }
    # Preserve proposal order and stop at exactly the requested accepted draw.
    for (i in seq_along(outcomes)) {
      attempts <- attempts + 1L
      outcome <- outcomes[[i]]
      if (is.null(outcome$result)) {
        reasons <- c(reasons, outcome$reason)
      } else {
        accepted <- accepted + 1L
        results[[accepted]] <- mutate(outcome$result, draw = accepted)
        parameters[[accepted]] <- as_tibble_row(as.list(proposals[[i]]$parameters))
      }
      if (accepted == cfg$psa_n) break
    }
    audit <- tibble(
      attempted = attempts, accepted, rejected = attempts - accepted,
      rejection_fraction = (attempts - accepted) / attempts
    )
    write_csv(audit, file.path(directory, "psa_progress.csv"))
    message("Bootstrap PSA: ", accepted, " accepted / ", attempts, " proposals")
  }
  audit <- audit |>
    mutate(distribution = "Paired constrained bootstrap with utility ordering")
  write_csv(audit, file.path(directory, "psa_audit.csv"))
  rejection_table <- tibble(reason = reasons) |> count(reason)
  write_csv(rejection_table, file.path(directory, "psa_rejections.csv"))
  if (accepted < cfg$psa_n) stop("Bootstrap PSA proposal budget exhausted; see saved audit")
  list(
    results = bind_rows(results), parameters = bind_rows(parameters),
    audit = audit, reasons = rejection_table
  )
}

# 8. Tables, figures and reproducibility records ----------------------------

publication_theme <- function() {
  theme_minimal(base_size = 11, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
      legend.position = "bottom", strip.text = element_text(face = "bold"), plot.margin = margin(12, 16, 12, 12)
    )
}

save_plot <- function(plot, directory, name, width = 7.2, height = 5) {
  ggsave(file.path(directory, paste0(name, ".pdf")), plot, width = width, height = height, device = grDevices::cairo_pdf)
  ggsave(file.path(directory, paste0(name, ".png")), plot, width = width, height = height, dpi = 600, device = ragg::agg_png, bg = "white")
}

# Save a named table in both machine-readable CSV and a readable HTML format.
# Full-precision CSV values are used for verification; HTML rounds for display.
save_table <- function(data, name, title = name) {
  readr::write_csv(data, file.path(table_dir, paste0(name, ".csv")))
  display <- data |>
    gt::gt() |>
    gt::tab_header(title = title) |>
    gt::fmt_number(columns = where(is.numeric), decimals = 3) |>
    gt::tab_options(
      table.font.names = "Arial", table.font.size = 12,
      data_row.padding = gt::px(5)
    )
  gt::gtsave(display, file.path(table_dir, paste0(name, ".html")))
}

export_parameters <- function(bank, uncertainty, inputs) {
  fitted <- imap_dfr(bank, function(fit, key) {
    as_tibble(fit$res, rownames = "parameter") |>
      mutate(
        model = key, transformed_mean = fit$res.t[, "est"],
        transformed_se = sqrt(diag(fit$cov)),
        transform = map_chr(fit$dlist$transforms, function(fun) {
          if (abs(fun(2) - log(2)) < 1e-8) "log" else "identity"
        })
      )
  })
  covariance <- imap_dfr(bank, function(fit, key) {
    expand_grid(row = seq_len(nrow(fit$cov)), column = seq_len(ncol(fit$cov))) |>
      mutate(
        model = key, parameter1 = fit$dlist$pars[row],
        parameter2 = fit$dlist$pars[column],
        covariance = fit$cov[cbind(row, column)]
      )
  })
  distributions <- uncertainty |>
    mutate(
      shape = if_else(distribution == "gamma" & sd > 0, (value / sd)^2, NA_real_),
      scale = if_else(distribution == "gamma" & sd > 0, sd^2 / value, NA_real_),
      alpha = if_else(distribution == "beta" & sd > 0,
        value * (value * (1 - value) / sd^2 - 1), NA_real_
      ),
      beta = if_else(distribution == "beta" & sd > 0,
        (1 - value) * (value * (1 - value) / sd^2 - 1), NA_real_
      )
    )
  save_table(fitted, "unconstrained_survival_parameters", "Unconstrained marginal estimates")
  write_csv(covariance, file.path(table_dir, "unconstrained_survival_covariances.csv"))
  save_table(distributions, "economic_distribution_parameters", "Economic uncertainty distributions")
  save_table(
    inputs$ae |> mutate(alpha = events + 0.5, beta = n - events + 0.5),
    "ae_distribution_parameters", "Severe AE probabilities and Jeffreys beta parameters"
  )
  save_table(tibble(id = names(parameters), value = unname(parameters)) |>
    left_join(input_labels, by = "id"), "all_inputs", "Embedded model input values")
}

write_analysis_outputs <- function(base, psa, analysis, owsa, scenarios, curves,
                                   models, inputs, cfg, bank) {
  save_table(base, "deterministic_excluded", "Outcomes excluding giredestrant acquisition")
  compact <- base |>
    select(arm, cost, qaly, life_years, pf_years, pd_years) |>
    gt::gt() |>
    gt::tab_header(
      title = "Deterministic cost-effectiveness outcomes",
      subtitle = "US payer costs excluding giredestrant acquisition"
    ) |>
    gt::cols_label(
      arm = "Strategy", cost = "Cost (USD)", qaly = "QALYs",
      life_years = "Life-years", pf_years = "PF years", pd_years = "PD years"
    ) |>
    gt::fmt_currency(columns = cost, currency = "USD", decimals = 0) |>
    gt::fmt_number(columns = c(qaly, life_years, pf_years, pd_years), decimals = 3) |>
    gt::tab_source_note("US payer; 2026 USD. Costs and QALYs discounted at 3%; life-years undiscounted.")
  gt::gtsave(compact, file.path(table_dir, "deterministic_excluded.html"))
  save_table(incremental(base, cfg$wtp), "incremental_excluded", "Incremental outcomes")
  save_table(price_thresholds(base, cfg), "price_thresholds", "Maximum cost-effective daily prices")
  save_table(scenarios, "scenarios_excluded", "Structural analyses excluding giredestrant acquisition")
  write_csv(owsa, file.path(table_dir, "owsa_excluded.csv"))
  write_csv(curves, file.path(table_dir, "state_occupancy.csv"))
  write_csv(psa$results, file.path(table_dir, "psa_draws_excluded.csv"))
  write_csv(analysis$pairwise, file.path(table_dir, "psa_incremental_excluded.csv"))
  write_csv(analysis$ceac, file.path(table_dir, "ceac_excluded.csv"))
  write_csv(analysis$convergence, file.path(table_dir, "psa_convergence.csv"))
  save_table(psa$audit, "psa_audit", "Bootstrap PSA acceptance audit")
  if (nrow(psa$reasons)) save_table(psa$reasons, "psa_rejections", "Reasons for excluding PSA proposals")
  saveRDS(analysis$object, file.path(result_dir, "dampack_psa.rds"))
  saveRDS(
    list(ceac = analysis$darth_ceac, evpi = analysis$evpi),
    file.path(result_dir, "dampack_ceac_evpi.rds")
  )
  capture.output(
    dampack::calculate_icers(
      cost = base$cost, effect = base$qaly,
      strategies = base$arm
    ),
    file = file.path(result_dir, "dampack_deterministic.txt")
  )

  statistics <- analysis$pairwise |>
    summarise(across(
      c(delta_cost, delta_qaly, inmb),
      list(
        mean = mean, sd = sd, q025 = ~ quantile(.x, 0.025),
        q975 = ~ quantile(.x, 0.975)
      )
    ))
  save_table(statistics, "psa_statistics_excluded", "Bootstrap PSA outcome summaries")
  save_table(
    psa$results |> group_by(arm) |> summarise(across(c(cost, qaly), mean)),
    "psa_mean_arm_excluded", "Mean PSA outcomes by strategy"
  )
  write_csv(
    analysis$pairwise |>
      summarise(
        n = n(), positive_qaly = sum(delta_qaly > 0),
        positive_cost = sum(delta_cost > 0), probability = mean(inmb > 0)
      ),
    file.path(table_dir, "psa_quadrants_excluded.csv")
  )

  # Prices are applied to the same discounted exposure, without rerunning PSA.
  intercept <- base |> mutate(cost = cost - cost_gire, cost_gire = 0)
  prices <- cfg$price_grid

  draws <- psa$results |>
    mutate(cost = cost - cost_gire) |>
    select(draw, arm, cost, qaly, discounted_gire_days) |>
    pivot_wider(names_from = arm, values_from = c(cost, qaly, discounted_gire_days)) |>
    mutate(delta_cost = cost_GIRE - cost_SOC, delta_qaly = qaly_GIRE - qaly_SOC)
  # A negative ceiling denotes no feasible nonnegative payment in that draw.
  stopifnot(all(draws$discounted_gire_days_GIRE > 0))
  draws <- draws |> mutate(ceiling = (cfg$wtp * delta_qaly - delta_cost) / discounted_gire_days_GIRE)
  write_csv(draws, file.path(table_dir, "psa_threshold_draws.csv"))
  thresholds <- map_dfr(c(50000, 100000, 150000, 200000), function(w) {
    value <- (w * draws$delta_qaly - draws$delta_cost) / draws$discounted_gire_days_GIRE
    tibble(
      wtp = w, expected_nmb_ceiling = (w * mean(draws$delta_qaly) - mean(draws$delta_cost)) /
        mean(draws$discounted_gire_days_GIRE),
      mean_daily = mean(value), median_daily = median(value),
      q025_daily = quantile(value, 0.025), q975_daily = quantile(value, 0.975),
      probability_nonnegative = mean(value >= 0),
      status = "Bootstrap PSA percentile range; not a confidence interval"
    )
  })
  save_table(thresholds, "bootstrap_price_threshold_distribution", "Bootstrap price-threshold distributions")
  probability <- map_dfr(prices, function(price) {
    map_dfr(c(50000, 100000, 150000, 200000), function(w) {
      inmb <- w * draws$delta_qaly - draws$delta_cost - price * draws$discounted_gire_days_GIRE
      wins <- ifelse(inmb == 0, 0.5, as.numeric(inmb > 0))
      tibble(price, wtp = w, probability = mean(wins), mcse = sd(wins) / sqrt(length(wins)))
    })
  })
  save_table(probability, "bootstrap_price_probabilities_by_wtp", "Bootstrap cost-effectiveness probabilities")

  scenario_bases <- list(Reference = base)
  for (name in names(economic_proxy_scenarios(parameters))) {
    pp <- economic_proxy_scenarios(parameters)[[name]]
    scenario_bases[[name]] <- evaluate_model(pp, models, inputs, cfg)
  }
  for (name in c("equal_os", "equal_hazard_3y")) {
    scenario_bases[[name]] <- tryCatch(evaluate_model(
      parameters, models, inputs,
      modifyList(cfg, list(os_scenario = name))
    ), error = function(e) NULL)
  }
  scenario_prices <- imap_dfr(scenario_bases, function(result, name) {
    price_thresholds(result, cfg) |> mutate(scenario = name, status = "Evaluated")
  })
  save_table(scenario_prices, "scenario_price_thresholds", "Price ceilings under structural scenarios")

  # Figures 2 and 3 use pack prices. Figure S3 shows the cost-effectiveness plane.
  observed <- read_coordinates() |>
    filter(population == cfg$population) |>
    mutate(time = time_months / 12)
  projected <- curves |>
    select(arm, time, pf, os) |>
    pivot_longer(c(pf, os), names_to = "endpoint", values_to = "survival") |>
    mutate(endpoint = if_else(endpoint == "pf", "PFS", "OS"))
  p <- ggplot(projected, aes(time, survival, color = arm)) +
    geom_line(linewidth = 0.8) +
    geom_step(data = observed, linewidth = 0.5, linetype = 2) +
    facet_wrap(~endpoint) +
    coord_cartesian(xlim = c(0, 15), ylim = c(0, 1)) +
    scale_y_continuous(labels = scales::percent) +
    scale_color_manual(values = c(GIRE = "#0072B2", SOC = "#D55E00")) +
    labs(
      x = "Years", y = "Survival probability", color = "Strategy",
      caption = "Dashed: extracted trial KM. Solid: selected extrapolation with background mortality."
    ) +
    publication_theme()
  save_plot(p, result_dir, "Figure_1_survival", 10, 5.5)

  zero_inc <- incremental(intercept, cfg$wtp)
  exposure <- intercept$discounted_gire_days[intercept$arm == "GIRE"]
  price_curve <- map_dfr(c(50000, 100000, 150000, 200000), function(w) {
    tibble(
      price = cfg$price_grid, wtp = w,
      inmb = w * zero_inc$delta_qaly - zero_inc$delta_cost - price * exposure
    )
  })
  write_csv(price_curve, file.path(table_dir, "threshold_curve.csv"))
  # Figure 2. Show the full price range for each survival assumption.
  # End curves at zero if medical costs already exhaust the value of the gain.
  display <- scenario_prices |>
    filter(scenario %in% c("Reference", "equal_hazard_3y", "equal_os")) |>
    mutate(model = factor(scenario,
      levels = c("Reference", "equal_hazard_3y", "equal_os"),
      labels = c("Base case", "Equal hazards after year 3", "Identical overall survival")))
  stopifnot(nrow(display) == 12)
  p <- ggplot(display, aes(wtp, max_28day_price, colour = model, linetype = model)) +
    geom_line(linewidth = 1.05) +
    geom_point(data = filter(display, max_28day_price >= 0), size = 2.4) +
    geom_text(data = filter(display, scenario == "Reference", max_28day_price >= 0),
              aes(label = scales::dollar(max_28day_price, accuracy = 1)),
              vjust = -1, show.legend = FALSE, size = 3.6) +
    scale_colour_manual(values = c("#006D68", "#BB5514", "#5552A1")) +
    scale_linetype_manual(values = c("solid", "longdash", "dotdash")) +
    scale_x_continuous(breaks = c(50000, 100000, 150000, 200000),
                       labels = scales::dollar, expand = expansion(mult = .07)) +
    scale_y_continuous(labels = scales::dollar, breaks = seq(0, 15000, 3000)) +
    coord_cartesian(ylim = c(0, 15500), expand = FALSE, xlim = c(39000, 211000)) +
    labs(x = "Willingness to pay per QALY (2026 US dollars)",
         y = "Maximum price per 28-day pack (2026 US dollars)",
         colour = NULL, linetype = NULL) +
    publication_theme() + theme(legend.position = "top", legend.key.width = grid::unit(1.15, "cm"))
  save_plot(p, result_dir, "Figure_2_price_threshold", 8, 5)
  p <- ggplot(analysis$pairwise, aes(delta_qaly, delta_cost)) +
    geom_hline(yintercept = 0, color = "grey60") +
    geom_vline(xintercept = 0, color = "grey60") +
    geom_abline(slope = cfg$wtp, intercept = 0, linetype = 2, color = "#D55E00") +
    geom_point(alpha = 0.16, size = 0.8, color = "#0072B2") +
    scale_y_continuous(labels = scales::label_dollar(scale = 0.001, suffix = "k")) +
    labs(
      x = "Incremental QALYs", y = "Incremental cost (USD)",
      caption = "Excludes giredestrant acquisition. Dashed line at $150,000 per QALY."
    ) +
    publication_theme()
  save_plot(p, result_dir, "Figure_S3_psa", 8, 5.5)

  tornado <- owsa |>
    filter(status == "Evaluated") |>
    group_by(id) |>
    summarise(low = min(ceiling_daily), high = max(ceiling_daily), .groups = "drop") |>
    mutate(span = high - low) |>
    slice_max(span, n = 15, with_ties = FALSE) |>
    left_join(input_labels, by = "id") |>
    mutate(
      label = str_wrap(coalesce(input, str_replace_all(id, "_", " ")), 36),
      label = fct_reorder(label, span)
    )
  p <- ggplot(tornado, aes(y = label)) +
    geom_segment(aes(x = low, xend = high, yend = label), linewidth = 6, color = "#6CA7CB") +
    geom_vline(xintercept = incremental(base, cfg$wtp)$ceiling_daily, linetype = 2) +
    scale_x_continuous(labels = scales::label_dollar()) +
    labs(
      x = "Maximum cost-effective daily payment (USD)", y = NULL,
      caption = "Dashed line indicates the reference ceiling at $150,000 per QALY."
    ) +
    publication_theme()
  save_plot(p, result_dir, "Figure_S1_tornado", 10, 7)

  p <- ggplot(analysis$ceac, aes(wtp, probability, color = arm)) +
    geom_line(linewidth = 0.85) +
    scale_color_manual(values = c(GIRE = "#0072B2", SOC = "#D55E00")) +
    scale_x_continuous(labels = scales::label_dollar(scale = 0.001, suffix = "k")) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(
      x = "Willingness to pay per QALY", y = "Probability cost-effective", color = "Strategy",
      caption = "Excludes giredestrant acquisition. Paired bootstrap."
    ) +
    publication_theme()
  save_plot(p, result_dir, "Figure_S2_ceac", 8, 5.5)


}

# Compare close competitors one arm at a time with the opposite arm fixed.
# Include the prior submission's pair for a direct replication check.
compare_pairs <- function(models, bank, records, cfg, p, inputs) {
  ranks <- read_csv(file.path(table_dir, "aic_pair_ranking.csv"), show_col_types = FALSE) |>
    filter(population == cfg$population)
  rows <- list()
  for (arm in c("GIRE", "SOC")) {
    options <- filter(ranks, strategy == arm, lower_bound <= min(score[strategy == arm], na.rm = TRUE) + 2)
    for (i in seq_len(nrow(options))) {
      row <- options[i, ]
      pair <- models[paste(arm, c("PFS", "OS"), sep = "_")]
      for (j in 1:2) {
        family <- c(row$pfs, row$os)[j]
        fit <- bank[[paste(cfg$population, names(pair)[j], family, sep = "_")]]
        pair[[j]] <- list(fit = fit, family = family, theta = fit$res.t[, "est"])
      }
      ans <- ordered_fit(pair, endpoint_samples(records, cfg$population, arm), cfg$horizon)
      mm <- models
      mm[names(pair)] <- ans$pair
      result <- evaluate_model(p, mm, inputs, cfg)
      rows[[length(rows) + 1]] <- incremental(result, cfg$wtp) |>
        mutate(strategy = arm, pfs = row$pfs, os = row$os, selected = row$selected,
               pair_score = ans$score, max_daily_price = inmb / result$discounted_gire_days[1] + cfg$price)
    }
  }
  comparison <- bind_rows(rows) |> arrange(strategy, pair_score)
  write_csv(comparison, file.path(table_dir, "close_alternatives.csv"))
}

# 8a. Price uncertainty and additional scenarios ---------------------------
# All prices in this section are for 28 days. Use paired, unrounded draws.
pricing_evidence <- function(base, psa, models, p, inputs, cfg, curves) {
  x <- psa$results |> filter(arm == "GIRE") |> arrange(draw)
  y <- psa$results |> filter(arm == "SOC") |> arrange(draw)
  stopifnot(identical(x$draw, y$draw), !anyDuplicated(x$draw),
            all(x$discounted_gire_days > 0), nrow(x) == cfg$psa_n)
  dq <- x$qaly - y$qaly
  dc <- (x$cost - x$cost_gire) - (y$cost - y$cost_gire)
  packs <- x$discounted_gire_days / 28
  # Monitor the actual price decision across nested draws at the primary threshold.
  stability <- map_dfr(c(1000, 2500, 5000, 7500, cfg$psa_n), function(n) {
    k <- seq_len(n)
    budget <- cfg$wtp * dq[k] - dc[k]
    cutoff <- budget / packs[k]
    target <- floor(sort(cutoff, decreasing = TRUE)[ceiling(.8 * n)])
    tibble(draws = n, median = median(cutoff), low = quantile(cutoff, .025),
           high = quantile(cutoff, .975), expected = mean(budget) / mean(packs[k]),
           price80 = target, probability = mean(cutoff >= target),
           mcse_expected = sd(budget - expected * packs[k]) / (sqrt(n) * mean(packs[k])))
  })
  write_csv(stability, file.path(table_dir, "simulation_check.csv"))
  reference <- price_thresholds(base, cfg)
  prices <- map_dfr(reference$wtp, function(w) {
    available <- w * dq - dc
    limit <- available / packs
    # Largest whole dollar with >=80% nonnegative incremental net benefit.
    target <- floor(sort(limit, decreasing = TRUE)[ceiling(.80 * length(limit))])
    expected <- mean(available) / mean(packs)
    point <- reference$max_28day_price[reference$wtp == w]
    tibble(wtp = w, deterministic = point, expected_nmb = expected,
           probability_at_base = if (point >= 0) mean(limit >= point) else NA_real_,
           probability_at_expected = if (expected >= 0) mean(limit >= expected) else NA_real_,
           probability_at_zero = mean(limit >= 0),
           price_80 = if (target >= 0) target else NA_real_,
           probability_at_80 = if (target >= 0) mean(limit >= target) else NA_real_,
           probability_next_dollar = if (target >= 0) mean(limit >= target + 1) else NA_real_)
  })
  write_csv(prices, file.path(table_dir, "pack_price_decisions.csv"))
  profile <- map_dfr(prices$wtp, function(w) {
    limit <- (w * dq - dc) / packs
    tibble(wtp = w, pack = seq(0, 24000, 25),
           probability = map_dbl(pack, function(z) mean(limit >= z)))
  })
  write_csv(profile, file.path(table_dir, "pack_price_probabilities.csv"))
  marks <- filter(prices, wtp == 150000)
  fig <- ggplot(profile, aes(pack, probability, colour = factor(wtp))) +
    geom_hline(yintercept = .8, linewidth = .35, colour = "grey65", linetype = 2) +
    geom_line(linewidth = 1.05) +
    annotate("point", x = marks$price_80, y = marks$probability_at_80,
             shape = 21, fill = "white", colour = "#006D68", size = 3, stroke = 1.1) +
    annotate("text", x = marks$price_80 + 350, y = .84, hjust = 0,
             label = scales::dollar(marks$price_80), size = 3.6, colour = "#005650") +
    scale_colour_manual(values = c("#637383", "#BB5514", "#006D68", "#5552A1"),
                        labels = scales::dollar(prices$wtp, accuracy = 1)) +
    scale_x_continuous(breaks = seq(0, 24000, 4000), labels = scales::dollar,
                       expand = expansion(mult = c(.01, .04))) +
    scale_y_continuous(breaks = seq(0, 1, .2), labels = scales::percent,
                       limits = c(0, 1)) +
    labs(x = "Giredestrant acquisition price per 28 days (2026 US dollars)",
         y = "Probability of cost-effectiveness", colour = "Threshold per QALY") +
    publication_theme() + theme(legend.position = "top")
  save_plot(fig, result_dir, "Figure_3_pack_probability", 8, 5)

  # OS increments are blended on the hazard scale. The arm-specific curves
  # through year 2 are retained. No survival probabilities are clipped.
  assess <- function(label, pars = p, settings = cfg) {
    b <- evaluate_model(pars, models, inputs, settings)
    price_thresholds(b, settings) |>
      mutate(scenario = label, delta_qaly = b$qaly[1] - b$qaly[2],
             delta_ly = b$life_years[1] - b$life_years[2],
             delta_cost = diff(rev(b$cost - b$cost_gire)),
             discounted_days = b$discounted_gire_days[1])
  }
  waning <- map_dfr(c(2, 3, 5, 10), function(end) {
    assess(paste("Hazards converge by year", end),
           settings = modifyList(cfg, list(os_scenario = "wane", fade_end = end)))
  })
  # Trial-wide component medians relative to ITT median PFS (evERA Table S4).
  # Compress PF time only for treatment costs. Retain survival and AE risks.
  exposure <- map_dfr(c("everolimus", "both"), function(mode) {
    assess(paste("Shorter exposure:", mode),
           settings = modifyList(cfg, list(exposure = mode)))
  })
  # Jhaveri et al., ASCO 2026, abstract 1016. Receipt may overlap.
  # Allocate distinct spending categories, never add patient proportions.
  # Transfer relative receipt to monthly expenditure as a stress test only.
  mix <- map_dfr(c(.10, .25, .40), function(share) {
    pars <- p
    pars["cost_subsequent_GIRE_month"] <- p["cost_subsequent_SOC_month"] *
      (1 - 2 * share + share * .633 / .653 + share * .184 / .253)
    assess(paste("Cost share per class", share), pars)
  })
  checks <- bind_rows(assess("Reference"), waning, exposure, mix)
  write_csv(checks, file.path(table_dir, "additional_scenarios.csv"))
  # Context only. Neither cohort directly estimates giredestrant survival.
  external <- tibble(study = c("Dutheil 2025", "Vasseur 2024"),
    pfs_months = c(5.3, 6.8), os_months = c(21.8, 38.2),
    doi = c("10.1186/s13058-025-02109-3", "10.1038/s41388-024-02986-6"))
  soc <- filter(curves, arm == "SOC")
  median_months <- function(s) {
    i <- which(s <= .5)[1]
    approx(s[c(i, i-1)], 12 * soc$time[c(i, i-1)], xout = .5)$y
  }
  external <- mutate(external, fitted_soc_pfs = median_months(soc$pf),
                     fitted_soc_os = median_months(soc$os))
  write_csv(external, file.path(table_dir, "external_medians.csv"))
  landmarks <- map_dfr(c(2, 3, 5, 10, 20, 40, 50, 60), function(year) {
    sub <- filter(curves, time <= year)
    arms <- sub |> group_by(arm) |> summarise(ly = trapz(time, os), os = last(os))
    tibble(year, gire_os = arms$os[1], soc_os = arms$os[2],
           gain = arms$ly[1] - arms$ly[2])
  }) |> mutate(fraction_after = 1 - gain / last(gain))
  stopifnot(abs(last(landmarks$gain) - diff(rev(base$life_years))) < 1e-7,
            all(is.finite(landmarks$fraction_after)))
  write_csv(landmarks, file.path(table_dir, "survival_landmarks.csv"))
}

# 9. Run the complete analysis --------------------------------------------
# Fresh reconstruction and fitting occur on every run. No old RDS is imported.

started_at <- Sys.time()
validate_inputs()
message("1/5 Reconstructing survival and fitting six distributions per curve")
reconstruction <- reconstruct_survival(config)
bank <- readRDS(file.path(result_dir, "candidate_fits.rds"))
records <- reconstruction$reconstructed_records
selection <- select_pairs(bank, records, config)
models <- do.call(c, unname(selection$winners[paste(config$population, c("GIRE","SOC"), sep = "_")]))
selected_parameters <- imap_dfr(selection$winners, function(pair, group) {
  imap_dfr(pair, function(m, endpoint) {
    tibble(group, endpoint, family = m$family, parameter = m$fit$dlist$pars,
           transformed = unname(m$theta),
           estimate = map2_dbl(m$theta, m$fit$dlist$inv.transforms, ~ .y(.x)))
  })
})
write_csv(selected_parameters, file.path(table_dir, "selected_parameters.csv"))
compare_pairs(models, bank, records, config, parameters, inputs)
draws <- bootstrap_pairs(selection, records, config)
saveRDS(draws, file.path(result_dir, "bootstrap_banks.rds"))

# Offset the original grid, and compare the survival functions directly.
times <- sort(c(10^seq(-10,log10(config$horizon),length.out=600),seq(.5/365.25,config$horizon,1/365.25)))
audit <- imap_dfr(draws, function(bank, arm) {
  values <- vapply(bank, function(b) {
    pfs <- models[[paste0(arm,"_PFS")]]
    os <- models[[paste0(arm,"_OS")]]
    pfs$theta <- b[[1]]
    os$theta <- b[[2]]
    max(curve_survival(times,pfs) - curve_survival(times,os))
  },numeric(1))
  tibble(arm, checked = length(values), maximum_excess = max(values), failed = sum(values > 1e-10))
})
print(audit)
stopifnot(all(audit$failed == 0))
write_csv(audit, file.path(table_dir, "independent_ordering_check.csv"))

message("2/5 Calculating deterministic outcomes and sensitivity scenarios")
curves <- make_curves(models, parameters, inputs, config)
base <- evaluate_model(parameters, models, inputs, config, curves)
uncertainty <- uncertainty_table(parameters, config)
owsa <- run_owsa(parameters, models, inputs, config, uncertainty)
scenarios <- run_scenarios(parameters, models, inputs, config, bank)
export_parameters(bank, uncertainty, inputs)
saveRDS(
  list(config = config, parameters = parameters, inputs = inputs, models = models),
  file.path(result_dir, "run_inputs.rds")
)

message("3/5 Running 10000 accepted bootstrap PSA draws")
# The constrained sampling rule is explicit from the outset. It is not an
# unconstrained PSA followed by silently discarding incoherent outcomes.
psa <- run_bootstrap_psa(parameters, models, inputs, config, uncertainty, table_dir, draws)
saveRDS(psa, file.path(result_dir, "psa_raw.rds"))
analysis <- analyse_psa(psa, config)

message("4/5 Writing publication figures and tables")
write_analysis_outputs(
  base, psa, analysis, owsa, scenarios, curves,
  models, inputs, config, bank
)

pricing_evidence(base, psa, models, parameters, inputs, config, curves)

# Additional survival diagnostics and cost sensitivity analyses ---------------
# Use saved full-precision outputs. No survival or economic draws are replaced.
review_checks <- function(table_dir) {
  read_result <- function(name) read.csv(file.path(table_dir, paste0(name, ".csv")))
  save_result <- function(x, name) {
    write.csv(x, file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
  }

  fits <- subset(read_result("candidate_fits"), startsWith(key, "ESR1m_"))
  fits$n <- ifelse(grepl("GIRE", fits$key), 102, 105)
  fits$k <- ifelse(fits$family == "exp", 1, ifelse(fits$family == "gengamma", 3, 2))
  fits$aicc <- with(fits, aic + 2 * k * (k + 1) / (n - k - 1))
  stopifnot(max(abs(with(fits, bic - aic - k * (log(n) - 2)))) < 1e-6)
  save_result(fits, "marginal_criteria")

  # Smooth Nelson-Aalen increments with a Gaussian kernel (SD 2 months).
  # Mirror at time zero and compare with the same smoothing of monthly model hazards.
  records <- subset(read_result("reconstructed_records"), population == "ESR1m")
  states <- read_result("state_occupancy")
  grid <- seq(0, 18, by = 0.25)
  smooth_rate <- function(t, jumps) {
    vapply(grid, function(x) {
      sum(jumps * (dnorm(x - t, sd = 2) + dnorm(x + t, sd = 2))) * 12
    }, numeric(1))
  }
  hazards <- medians <- list()
  for (arm_id in c("GIRE", "SOC")) {
    for (ep in c("PFS", "OS")) {
      tag <- paste(arm_id, ep)
      rx <- subset(records, arm == arm_id & endpoint == ep)
      t <- sort(unique(rx$time[rx$status == 1])) * 12
      y <- vapply(t, function(x) sum(rx$time * 12 >= x), numeric(1))
      d <- vapply(t, function(x) sum(rx$time * 12 == x & rx$status == 1), numeric(1))
      s <- subset(states, arm == arm_id)
      prob <- if (ep == "PFS") s$pf else s$os
      i <- which(prob <= 0.5)[1]
      medians[[tag]] <- data.frame(
        curve = tag, events = sum(d), km = t[which(cumprod(1 - d / y) <= 0.5)[1]],
        fitted = approx(prob[c(i-1, i)], s$time[c(i-1, i)] * 12, xout = 0.5)$y
      )
      hazards[[tag]] <- data.frame(
        curve = tag, month = grid, reconstructed = smooth_rate(t, d / y),
        fitted = smooth_rate(0.5:35.5, -diff(log(prob[1:37])))
      )
    }
  }
  save_result(do.call(rbind, hazards), "hazard_diagnostics")
  save_result(do.call(rbind, medians), "median_diagnostics")

  # The same unit cost applies to both arms. Vary it once per paired draw.
  # Gamma means equal the original rates. CVs are illustrative, not measured.
  a <- read_result("psa_draws_excluded")
  x <- subset(a, arm == "GIRE")
  y <- subset(a, arm == "SOC")
  stopifnot(nrow(x) == 10000, identical(x$draw, y$draw), !anyDuplicated(x$draw))
  value <- 150000 * (x$qaly - y$qaly) - (x$cost - y$cost)
  packs <- x$discounted_gire_days / 28
  set.seed(20261220)
  compare <- function(cv) {
    multiplier <- function() {
      if (cv == 0) return(1)
      rgamma(length(packs), shape = 1 / cv^2, scale = cv^2)
    }
    net <- value - (multiplier() - 1) * (x$cost_subseq - y$cost_subseq) -
      (multiplier() - 1) * (x$cost_terminal - y$cost_terminal)
    price <- net / packs
    p80 <- floor(sort(price, decreasing = TRUE)[8000])
    stopifnot(mean(price >= p80) >= 0.8, mean(price >= p80 + 1) < 0.8)
    data.frame(cv, median = median(price), low = unname(quantile(price, .025)),
               high = unname(quantile(price, .975)), equal = mean(net) / mean(packs),
               p80, probability_at_6293 = mean(price >= 6293))
  }
  save_result(do.call(rbind, lapply(c(0, .1, .2, .3), compare)), "shared_cost_psa")

  # Reprice discounted months after progression, holding all other inputs fixed.
  base <- read_result("deterministic_excluded")
  inputs <- read_result("all_inputs")
  rates <- inputs$value[startsWith(inputs$id, "cost_subsequent_")]
  stopifnot(length(rates) == 2, rates[1] == rates[2], all(base$arm == c("GIRE","SOC")))
  costs <- c(rates[1], 1.5 * rates[1], 7500, 10000)
  remaining <- -150000 * diff(base$qaly) + diff(base$cost) +
    (costs / rates[1] - 1) * diff(base$cost_subseq)
  save_result(data.frame(monthly = costs, price = remaining * 28 / base$discounted_gire_days[1]),
              "monthly_cost_scenarios")
}
review_checks(table_dir)

message("5/5 Recording software and run information")
writeLines(capture.output(sessionInfo()), file.path(result_dir, "sessionInfo.txt"))
versions <- tibble(
  package = required_packages,
  version = map_chr(required_packages, ~ as.character(packageVersion(.x)))
)
write_csv(versions, file.path(table_dir, "package_versions.csv"))
checksums <- tools::md5sum(c(file.path(project_dir, "analysis.R"), workbook_path))
write_csv(
  tibble(file = basename(names(checksums)), md5 = unname(checksums)),
  file.path(table_dir, "input_checksums.csv")
)
writeLines(
  c(
    paste("Started:", started_at), paste("Completed:", Sys.time()),
    paste("Elapsed minutes:", round(as.numeric(difftime(Sys.time(), started_at, units = "mins")), 2)),
    paste("Seed:", config$seed), paste("Accepted PSA draws:", config$psa_n),
    "Run complete. Results remain conditional on the documented assumptions."
  ),
  file.path(result_dir, "RUN_COMPLETE.txt")
)
message("Complete. See results/tables and results/results.")
