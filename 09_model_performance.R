# MODEL PERFORMANCE ----
# Run after 08_multivariable_models.R.
# Harrell's C-index: mean and SD across the 20 imputed datasets.
# AIC: arithmetic mean across the imputed datasets.
# These are apparent performance estimates, not cross-validation results.

# Extract performance already calculated in script 08.
performance_table <- function(results) {
  data.frame(
    Model = names(results),
    C_mean = vapply(results, function(x) x$c_index_mean, numeric(1)),
    C_sd = vapply(results, function(x) x$c_index_sd, numeric(1)),
    AIC_mean = vapply(results, function(x) x$aic_mean, numeric(1)),
    row.names = NULL
  )
}

# 1. ALL-CAUSE DEMENTIA ----
performance_dementia <- performance_table(multivariable_results_dementia)
print(performance_dementia)

# 2. AD DEMENTIA ----
performance_AD <- performance_table(multivariable_results_AD)
print(performance_AD)

# 3. MCI CONVERSION ----
performance_MCI <- performance_table(multivariable_results_MCI)
print(performance_MCI)

# Combined table for reporting (unrounded estimates).
performance_all <- rbind(
  data.frame(Outcome = "All-cause dementia", performance_dementia),
  data.frame(Outcome = "AD dementia", performance_AD),
  data.frame(Outcome = "MCI conversion", performance_MCI)
)
print(performance_all)
