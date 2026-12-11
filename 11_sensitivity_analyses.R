# SENSITIVITY ANALYSES ----
library(survival)
library(mice)

# 1. COMPLETE-CASE ANALYSES ----
# Inputs: study_CC and study_MCI_CC, the original preselected all-variable
# samples (including the original amygdala availability requirement).
# Do not replace these samples with model-specific complete cases.
# Preserve original variable types and APOE4 availability.

# dementia
cc_demographic_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education),
  data = study_CC, x = TRUE
)
cc_cognition_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive),
  data = study_CC, x = TRUE
)
cc_cognition_apoe4_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_plasma_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(ptau),
  data = study_CC, x = TRUE
)
cc_plasma_apoe4_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(ptau) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_mri_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas),
  data = study_CC, x = TRUE
)
cc_mri_apoe4_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_combined_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + scale(ptau),
  data = study_CC, x = TRUE
)
cc_combined_apoe4_dementia <- coxph(
  Surv(follow_up, converted_dementia) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + scale(ptau) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_models_dementia <- list(
  demographic = cc_demographic_dementia,
  cognition = cc_cognition_dementia,
  cognition_apoe4 = cc_cognition_apoe4_dementia,
  plasma = cc_plasma_dementia,
  plasma_apoe4 = cc_plasma_apoe4_dementia,
  mri = cc_mri_dementia,
  mri_apoe4 = cc_mri_apoe4_dementia,
  combined = cc_combined_dementia,
  combined_apoe4 = cc_combined_apoe4_dementia
)
cc_results_dementia <- lapply(cc_models_dementia, function(fit) {
  list(coefficients = summary(fit),
       concordance = summary(fit)$concordance,
       AIC = AIC(fit), n = fit$n)
})

# AD
cc_demographic_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education),
  data = study_CC, x = TRUE
)
cc_cognition_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive),
  data = study_CC, x = TRUE
)
cc_cognition_apoe4_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_plasma_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(ptau),
  data = study_CC, x = TRUE
)
cc_plasma_apoe4_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(ptau) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_mri_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas),
  data = study_CC, x = TRUE
)
cc_mri_apoe4_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_combined_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + scale(ptau),
  data = study_CC, x = TRUE
)
cc_combined_apoe4_AD <- coxph(
  Surv(follow_up, converted_AD) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + scale(ptau) + as.factor(apoe4),
  data = study_CC, x = TRUE
)
cc_models_AD <- list(
  demographic = cc_demographic_AD,
  cognition = cc_cognition_AD,
  cognition_apoe4 = cc_cognition_apoe4_AD,
  plasma = cc_plasma_AD,
  plasma_apoe4 = cc_plasma_apoe4_AD,
  mri = cc_mri_AD,
  mri_apoe4 = cc_mri_apoe4_AD,
  combined = cc_combined_AD,
  combined_apoe4 = cc_combined_apoe4_AD
)
cc_results_AD <- lapply(cc_models_AD, function(fit) {
  list(coefficients = summary(fit),
       concordance = summary(fit)$concordance,
       AIC = AIC(fit), n = fit$n)
})

# MCI
cc_demographic_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education),
  data = study_MCI_CC, x = TRUE
)
cc_cognition_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive),
  data = study_MCI_CC, x = TRUE
)
cc_cognition_apoe4_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + as.factor(apoe4),
  data = study_MCI_CC, x = TRUE
)
cc_plasma_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(ptau),
  data = study_MCI_CC, x = TRUE
)
cc_plasma_apoe4_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(ptau) + as.factor(apoe4),
  data = study_MCI_CC, x = TRUE
)
cc_mri_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas),
  data = study_MCI_CC, x = TRUE
)
cc_mri_apoe4_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + as.factor(apoe4),
  data = study_MCI_CC, x = TRUE
)
cc_combined_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + scale(ptau),
  data = study_MCI_CC, x = TRUE
)
cc_combined_apoe4_MCI <- coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    scale(age) + as.factor(sex) + scale(education) + scale(memory) + scale(executive) + scale(thickness) + scale(hippocampus) + as.factor(fazekas) + scale(ptau) + as.factor(apoe4),
  data = study_MCI_CC, x = TRUE
)
cc_models_MCI <- list(
  demographic = cc_demographic_MCI,
  cognition = cc_cognition_MCI,
  cognition_apoe4 = cc_cognition_apoe4_MCI,
  plasma = cc_plasma_MCI,
  plasma_apoe4 = cc_plasma_apoe4_MCI,
  mri = cc_mri_MCI,
  mri_apoe4 = cc_mri_apoe4_MCI,
  combined = cc_combined_MCI,
  combined_apoe4 = cc_combined_apoe4_MCI
)
cc_results_MCI <- lapply(cc_models_MCI, function(fit) {
  list(coefficients = summary(fit),
       concordance = summary(fit)$concordance,
       AIC = AIC(fit), n = fit$n)
})

# 2. QUANTITATIVE WMH (SAMSEG) ----
# Inputs: study and study_MCI, the original preselected analysis samples.
# wmh_z is the age-adjusted WMH z-score from script 01.
# Both Fazekas and quantitative WMH are included in the imputation model.
vars_scale_WMH <- c("age", "education", "memory", "executive",
                    "ptau", "thickness", "hippocampus", "wmh_z")

imp_data_WMH <- study[, c(
  "age", "sex", "education", "apoe4",
  "memory", "executive", "ptau", "thickness", "hippocampus", "fazekas",
  "wmh_z", "follow_up", "converted_dementia", "converted_AD", "apoe_count"
)]
for (v in vars_scale_WMH) {
  m <- mean(imp_data_WMH[[v]], na.rm = TRUE)
  sd_v <- sd(imp_data_WMH[[v]], na.rm = TRUE)
  imp_data_WMH[[v]] <- (imp_data_WMH[[v]] - m) / sd_v
}
meth_WMH <- make.method(imp_data_WMH)
meth_WMH[c("follow_up", "converted_dementia", "converted_AD",
  "apoe4", "apoe_count", "age", "sex", "education")] <- ""
imp_WMH <- mice(imp_data_WMH, m = 20, method = meth_WMH,
                 maxit = 20, seed = 123)

imp_data_MCI_WMH <- study_MCI[, c(
  "age", "sex", "education", "apoe4",
  "memory", "executive", "ptau", "thickness", "hippocampus", "fazekas",
  "follow_up_MCI", "converted_MCI", "apoe_count", "wmh_z"
)]
for (v in vars_scale_WMH) {
  m <- mean(imp_data_MCI_WMH[[v]], na.rm = TRUE)
  sd_v <- sd(imp_data_MCI_WMH[[v]], na.rm = TRUE)
  imp_data_MCI_WMH[[v]] <- (imp_data_MCI_WMH[[v]] - m) / sd_v
}
meth_MCI_WMH <- make.method(imp_data_MCI_WMH)
meth_MCI_WMH[c("follow_up_MCI", "converted_MCI",
  "apoe4", "apoe_count", "age", "sex", "education")] <- ""
imp_MCI_WMH <- mice(imp_data_MCI_WMH, m = 20, method = meth_MCI_WMH,
                 maxit = 20, seed = 123)

# Pool coefficients and calculate Harrell's C across imputations.
# Mean AIC is reported only where calculated in the original WMH block.
summarize_sensitivity <- function(model, report_aic = FALSE) {
  ci <- vapply(model$analyses, function(fit) concordance(fit)$concordance,
               numeric(1))
  result <- list(coefficients = summary(pool(model), conf.int = TRUE,
                                       exponentiate = TRUE),
                 c_index_mean = mean(ci), c_index_sd = sd(ci))
  if (report_aic) result$aic_mean <- mean(vapply(model$analyses, AIC, numeric(1)))
  result
}

wmh_individual_dementia <- with(imp_WMH, coxph(
  Surv(follow_up, converted_dementia) ~
    age + as.factor(sex) + education + wmh_z, x = TRUE
))
results_wmh_individual_dementia <- summarize_sensitivity(wmh_individual_dementia)

wmh_mri_dementia <- with(imp_WMH, coxph(
  Surv(follow_up, converted_dementia) ~
    age + as.factor(sex) + education + memory + executive + thickness + hippocampus + wmh_z, x = TRUE
))
results_wmh_mri_dementia <- summarize_sensitivity(wmh_mri_dementia, report_aic = TRUE)

wmh_individual_AD <- with(imp_WMH, coxph(
  Surv(follow_up, converted_AD) ~
    age + as.factor(sex) + education + wmh_z, x = TRUE
))
results_wmh_individual_AD <- summarize_sensitivity(wmh_individual_AD)

wmh_individual_MCI <- with(imp_MCI_WMH, coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    age + as.factor(sex) + education + wmh_z, x = TRUE
))
results_wmh_individual_MCI <- summarize_sensitivity(wmh_individual_MCI)

wmh_mri_MCI <- with(imp_MCI_WMH, coxph(
  Surv(follow_up_MCI, converted_MCI) ~
    age + as.factor(sex) + education + memory + executive + thickness + hippocampus + wmh_z, x = TRUE
))
results_wmh_mri_MCI <- summarize_sensitivity(wmh_mri_MCI)

# 3. EXPLORATORY NON-AD DEMENTIA ----
# Original binary endpoint: dementia conversion without AD conversion.
# AD converters are coded as non-events at the original follow-up time.
imp_data_non_AD <- study[, c(
  "age", "sex", "education", "apoe4",
  "memory", "executive", "ptau", "thickness", "hippocampus", "fazekas",
  "follow_up", "apoe_count"
)]
imp_data_non_AD$converted_non_AD <- ifelse(
  study$converted_dementia == 1 & study$converted_AD == 0, 1, 0)
# Preserve original column order for MICE.
imp_data_non_AD <- imp_data_non_AD[, c(
  "age", "sex", "education", "apoe4",
  "memory", "executive", "ptau", "thickness", "hippocampus", "fazekas",
  "follow_up", "converted_non_AD", "apoe_count"
)]
vars_scale_non_AD <- c("age", "education", "memory", "executive",
                       "ptau", "thickness", "hippocampus")
for (v in vars_scale_non_AD) {
  m <- mean(imp_data_non_AD[[v]], na.rm = TRUE)
  sd_v <- sd(imp_data_non_AD[[v]], na.rm = TRUE)
  imp_data_non_AD[[v]] <- (imp_data_non_AD[[v]] - m) / sd_v
}
meth_non_AD <- make.method(imp_data_non_AD)
meth_non_AD[c("follow_up", "converted_non_AD", "apoe4", "apoe_count",
              "age", "sex", "education")] <- ""
imp_non_AD <- mice(imp_data_non_AD, m = 20, method = meth_non_AD,
                   maxit = 20, seed = 123)

# Fazekas: the individual model explicitly present in the original script.
non_AD_fazekas <- with(imp_non_AD, coxph(
  Surv(follow_up, converted_non_AD) ~
    as.factor(fazekas) + age + as.factor(sex) + education,
  x = TRUE
))
results_non_AD_fazekas <- summarize_sensitivity(non_AD_fazekas)
