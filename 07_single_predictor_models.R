# SINGLE-PREDICTOR COX MODELS ----
# Inputs: imp and imp_MCI from 06_multiple_imputation.R.
# Each biomarker is evaluated separately, adjusting for age, sex and education.
# HRs and 95% CIs are pooled using Rubin's rules.
# Harrell's C-index is summarized across imputations (apparent performance).

library(survival)
library(mice)

# Summarize fitted models without refitting them.
summarize_model <- function(model) {
  c_index <- vapply(model$analyses, function(fit) {
    concordance(fit)$concordance
  }, numeric(1))
  list(
    coefficients = summary(pool(model), conf.int = TRUE, exponentiate = TRUE),
    c_index_mean = mean(c_index),
    c_index_sd = sd(c_index)
  )
}

# 1. ALL-CAUSE DEMENTIA ----

# memory
model_memory_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + memory, x = TRUE)
)

# executive
model_executive_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + executive, x = TRUE)
)

# ptau
model_ptau_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + ptau, x = TRUE)
)

# thickness
model_thickness_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + thickness, x = TRUE)
)

# hippocampus
model_hippocampus_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + hippocampus, x = TRUE)
)

# fazekas
model_fazekas_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + as.factor(fazekas), x = TRUE)
)

# apoe4
model_apoe4_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + as.factor(apoe4), x = TRUE)
)

# Additional original analysis: APOE4 allele count as a categorical predictor.

# apoe_count
model_apoe_count_dementia <- with(
  imp,
  coxph(Surv(follow_up, converted_dementia) ~
          age + as.factor(sex) + education + as.factor(apoe_count), x = TRUE)
)

results_dementia <- lapply(list(
  memory = model_memory_dementia,
  executive = model_executive_dementia,
  ptau = model_ptau_dementia,
  thickness = model_thickness_dementia,
  hippocampus = model_hippocampus_dementia,
  fazekas = model_fazekas_dementia,
  apoe4 = model_apoe4_dementia,
  apoe_count = model_apoe_count_dementia
), summarize_model)
print(results_dementia)

# 2. AD DEMENTIA ----

# memory
model_memory_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + memory, x = TRUE)
)

# executive
model_executive_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + executive, x = TRUE)
)

# ptau
model_ptau_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + ptau, x = TRUE)
)

# thickness
model_thickness_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + thickness, x = TRUE)
)

# hippocampus
model_hippocampus_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + hippocampus, x = TRUE)
)

# fazekas
model_fazekas_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + as.factor(fazekas), x = TRUE)
)

# apoe4
model_apoe4_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + as.factor(apoe4), x = TRUE)
)

# Additional original analysis: APOE4 allele count as a categorical predictor.

# apoe_count
model_apoe_count_AD <- with(
  imp,
  coxph(Surv(follow_up, converted_AD) ~
          age + as.factor(sex) + education + as.factor(apoe_count), x = TRUE)
)

results_AD <- lapply(list(
  memory = model_memory_AD,
  executive = model_executive_AD,
  ptau = model_ptau_AD,
  thickness = model_thickness_AD,
  hippocampus = model_hippocampus_AD,
  fazekas = model_fazekas_AD,
  apoe4 = model_apoe4_AD,
  apoe_count = model_apoe_count_AD
), summarize_model)
print(results_AD)

# 3. MCI CONVERSION (BIOFINDER-2) ----
# The original multiple-imputation individual-model block contains Fazekas only.
# Other individual MCI models in the original code use complete cases.

# fazekas
model_fazekas_MCI <- with(
  imp_MCI,
  coxph(Surv(follow_up_MCI, converted_MCI) ~
          age + as.factor(sex) + education + as.factor(fazekas), x = TRUE)
)

results_MCI <- lapply(list(
  fazekas = model_fazekas_MCI
), summarize_model)
print(results_MCI)
