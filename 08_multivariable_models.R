# MULTIVARIABLE COX MODELS ----
# Inputs: imp and imp_MCI from 06_multiple_imputation.R.
# Nine models per outcome, following the original multiple-imputation analyses.
# Model performance is apparent (not cross-validated).

library(survival)
library(mice)

# Pool coefficients using Rubin's rules and summarize performance.
summarize_multivariable <- function(model) {
  c_index <- vapply(model$analyses, function(fit) {
    concordance(fit)$concordance
  }, numeric(1))
  aic <- vapply(model$analyses, AIC, numeric(1))
  list(
    coefficients = summary(pool(model), conf.int = TRUE, exponentiate = TRUE),
    c_index_mean = mean(c_index),
    c_index_sd = sd(c_index),
    aic_mean = mean(aic)
  )
}

# 1. ALL-CAUSE DEMENTIA ----

# Demographic
multi_demographic_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education,
    x = TRUE
  )
)

# Cognition
multi_cognition_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive,
    x = TRUE
  )
)

# Cognition Apoe4
multi_cognition_apoe4_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + as.factor(apoe4),
    x = TRUE
  )
)

# Plasma
multi_plasma_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + ptau,
    x = TRUE
  )
)

# Plasma Apoe4
multi_plasma_apoe4_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + ptau +
      as.factor(apoe4),
    x = TRUE
  )
)

# Mri
multi_mri_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas),
    x = TRUE
  )
)

# Mri Apoe4
multi_mri_apoe4_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + as.factor(apoe4),
    x = TRUE
  )
)

# Combined
multi_combined_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + ptau,
    x = TRUE
  )
)

# Combined Apoe4
multi_combined_apoe4_dementia <- with(
  imp,
  coxph(
    Surv(follow_up, converted_dementia) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + ptau + as.factor(apoe4),
    x = TRUE
  )
)

multivariable_models_dementia <- list(
  demographic = multi_demographic_dementia,
  cognition = multi_cognition_dementia,
  cognition_apoe4 = multi_cognition_apoe4_dementia,
  plasma = multi_plasma_dementia,
  plasma_apoe4 = multi_plasma_apoe4_dementia,
  mri = multi_mri_dementia,
  mri_apoe4 = multi_mri_apoe4_dementia,
  combined = multi_combined_dementia,
  combined_apoe4 = multi_combined_apoe4_dementia
)
multivariable_results_dementia <- lapply(
  multivariable_models_dementia, summarize_multivariable
)

# 2. AD DEMENTIA ----

# Demographic
multi_demographic_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education,
    x = TRUE
  )
)

# Cognition
multi_cognition_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive,
    x = TRUE
  )
)

# Cognition Apoe4
multi_cognition_apoe4_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + as.factor(apoe4),
    x = TRUE
  )
)

# Plasma
multi_plasma_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + ptau,
    x = TRUE
  )
)

# Plasma Apoe4
multi_plasma_apoe4_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + ptau +
      as.factor(apoe4),
    x = TRUE
  )
)

# Mri
multi_mri_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas),
    x = TRUE
  )
)

# Mri Apoe4
multi_mri_apoe4_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + as.factor(apoe4),
    x = TRUE
  )
)

# Combined
multi_combined_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + ptau,
    x = TRUE
  )
)

# Combined Apoe4
multi_combined_apoe4_AD <- with(
  imp,
  coxph(
    Surv(follow_up, converted_AD) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + ptau + as.factor(apoe4),
    x = TRUE
  )
)

multivariable_models_AD <- list(
  demographic = multi_demographic_AD,
  cognition = multi_cognition_AD,
  cognition_apoe4 = multi_cognition_apoe4_AD,
  plasma = multi_plasma_AD,
  plasma_apoe4 = multi_plasma_apoe4_AD,
  mri = multi_mri_AD,
  mri_apoe4 = multi_mri_apoe4_AD,
  combined = multi_combined_AD,
  combined_apoe4 = multi_combined_apoe4_AD
)
multivariable_results_AD <- lapply(
  multivariable_models_AD, summarize_multivariable
)

# 3. MCI CONVERSION ----

# Demographic
multi_demographic_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education,
    x = TRUE
  )
)

# Cognition
multi_cognition_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive,
    x = TRUE
  )
)

# Cognition Apoe4
multi_cognition_apoe4_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + as.factor(apoe4),
    x = TRUE
  )
)

# Plasma
multi_plasma_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + ptau,
    x = TRUE
  )
)

# Plasma Apoe4
multi_plasma_apoe4_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + ptau +
      as.factor(apoe4),
    x = TRUE
  )
)

# Mri
multi_mri_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas),
    x = TRUE
  )
)

# Mri Apoe4
multi_mri_apoe4_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + as.factor(apoe4),
    x = TRUE
  )
)

# Combined
multi_combined_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + ptau,
    x = TRUE
  )
)

# Combined Apoe4
multi_combined_apoe4_MCI <- with(
  imp_MCI,
  coxph(
    Surv(follow_up_MCI, converted_MCI) ~
      age + as.factor(sex) + education + memory + executive + thickness +
      hippocampus + as.factor(fazekas) + ptau + as.factor(apoe4),
    x = TRUE
  )
)

multivariable_models_MCI <- list(
  demographic = multi_demographic_MCI,
  cognition = multi_cognition_MCI,
  cognition_apoe4 = multi_cognition_apoe4_MCI,
  plasma = multi_plasma_MCI,
  plasma_apoe4 = multi_plasma_apoe4_MCI,
  mri = multi_mri_MCI,
  mri_apoe4 = multi_mri_apoe4_MCI,
  combined = multi_combined_MCI,
  combined_apoe4 = multi_combined_apoe4_MCI
)
multivariable_results_MCI <- lapply(
  multivariable_models_MCI, summarize_multivariable
)
