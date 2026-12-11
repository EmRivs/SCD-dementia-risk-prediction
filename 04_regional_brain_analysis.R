# Regional brain differences associated with dementia progression.
# Input: study, the preselected SCD analysis cohort.
# Required outcomes: dementia and ad_dementia (0 = no event, 1 = event),
# age, sex, regional cortical thickness, subcortical volumes and ICV.
# Rename outcome/covariate columns as needed before running.

# 1. Cortical thickness: 68 Desikan-Killiany regions ---------------------
cortical_rois <- c(
  "lh_entorhinal", "rh_entorhinal", "lh_bankssts", "rh_bankssts",
  "lh_caudalanteriorcingulate", "rh_caudalanteriorcingulate", "lh_rostralanteriorcingulate", "rh_rostralanteriorcingulate",
  "lh_posteriorcingulate", "rh_posteriorcingulate", "lh_middletemporal", "rh_middletemporal",
  "lh_precuneus", "rh_precuneus", "lh_fusiform", "rh_fusiform",
  "rh_superiorparietal", "lh_superiorparietal", "rh_inferiorparietal", "lh_inferiorparietal",
  "rh_inferiortemporal", "lh_inferiortemporal", "rh_parahippocampal", "lh_parahippocampal",
  "lh_caudalmiddlefrontal", "rh_caudalmiddlefrontal", "lh_cuneus", "rh_cuneus",
  "lh_frontalpole", "rh_frontalpole", "lh_temporalpole", "rh_temporalpole",
  "lh_insula", "rh_insula", "lh_isthmuscingulate", "rh_isthmuscingulate",
  "lh_lateraloccipital", "rh_lateraloccipital", "lh_lateralorbitofrontal", "rh_lateralorbitofrontal",
  "lh_medialorbitofrontal", "rh_medialorbitofrontal", "lh_lingual", "rh_lingual",
  "lh_paracentral", "rh_paracentral", "lh_precentral", "rh_precentral",
  "lh_postcentral", "rh_postcentral", "lh_parsopercularis", "rh_parsopercularis",
  "lh_parsorbitalis", "rh_parsorbitalis", "lh_parstriangularis", "rh_parstriangularis",
  "lh_pericalcarine", "rh_pericalcarine", "lh_rostralmiddlefrontal", "rh_rostralmiddlefrontal",
  "lh_superiorfrontal", "rh_superiorfrontal", "lh_superiortemporal", "rh_superiortemporal",
  "lh_supramarginal", "rh_supramarginal", "lh_transversetemporal", "rh_transversetemporal"
)

# Map original cortical thickness columns to atlas labels.
cortical_columns <- paste0(
  "aparc_ct_avg_", substring(cortical_rois, 4),
  ifelse(startsWith(cortical_rois, "lh_"), "_L", "_R")
)
cortical_data <- study[!is.na(study$aparc_ct_avg_bankssts_L), , drop = FALSE]
cortical_data[cortical_rois] <- cortical_data[cortical_columns]

# 2. Subcortical volumes: normalize each hemisphere by ICV --------------
subcortical_data <- study
subcortical_data$`Right-Amygdala` <- study$samseg_vols_Right_Amygdala / study$icv_mm3
subcortical_data$`Left-Amygdala` <- study$samseg_vols_Left_Amygdala / study$icv_mm3
subcortical_data$`Right-Hippocampus` <- study$samseg_vols_Right_Hippocampus / study$icv_mm3
subcortical_data$`Left-Hippocampus` <- study$samseg_vols_Left_Hippocampus / study$icv_mm3
subcortical_data <- subcortical_data[!is.na(subcortical_data$`Right-Hippocampus`), , drop = FALSE]
subcortical_rois <- c("Right-Amygdala", "Right-Hippocampus",
                      "Left-Amygdala", "Left-Hippocampus")

# 3. Logistic regression: all-cause dementia, cortical thickness --------
cortical_results <- list()
for (roi in cortical_rois) {
  model_data <- data.frame(event = cortical_data$dementia,
                           roi = cortical_data[[roi]], age = cortical_data$age)
  fit <- glm(event ~ roi + age, data = model_data, family = binomial())
  cortical_results[[roi]] <- broom::tidy(fit) |>
    dplyr::filter(term == "roi") |>
    dplyr::mutate(z = estimate / std.error)
}
cortical_results <- dplyr::bind_rows(cortical_results, .id = "label")
cortical_results$fdr <- p.adjust(cortical_results$p.value, method = "fdr")

# 4. Logistic regression: all-cause dementia, subcortical volumes --------
subcortical_results <- list()
for (roi in subcortical_rois) {
  model_data <- data.frame(event = subcortical_data$dementia,
                           roi = subcortical_data[[roi]], age = subcortical_data$age)
  fit <- glm(event ~ roi + age, data = model_data, family = binomial())
  subcortical_results[[roi]] <- broom::tidy(fit) |>
    dplyr::filter(term == "roi") |>
    dplyr::mutate(z = estimate / std.error)
}
subcortical_results <- dplyr::bind_rows(subcortical_results, .id = "label")
subcortical_results$fdr <- p.adjust(subcortical_results$p.value, method = "fdr")

# 5. Logistic regression: AD dementia, cortical thickness --------------
# The original R code additionally adjusts this analysis for sex.
# The Supplementary Methods describe age adjustment only.
# Preserve the original specification pending author confirmation.
ad_cortical_results <- list()
for (roi in cortical_rois) {
  model_data <- data.frame(event = cortical_data$ad_dementia,
                           roi = cortical_data[[roi]], age = cortical_data$age,
                           sex = cortical_data$sex)
  fit <- glm(event ~ roi + age + sex, data = model_data, family = binomial())
  ad_cortical_results[[roi]] <- broom::tidy(fit) |>
    dplyr::filter(term == "roi") |>
    dplyr::mutate(z = estimate / std.error)
}
ad_cortical_results <- dplyr::bind_rows(ad_cortical_results, .id = "label")
ad_cortical_results$fdr <- p.adjust(ad_cortical_results$p.value, method = "fdr")

# Results contain atlas labels, log-odds coefficients, standard errors,
# Wald z-statistics, raw p-values and FDR-adjusted p-values.
# FDR correction is performed separately for each analysis.
# For visualization, use label, z and fdr in the ggseg script.
