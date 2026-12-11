# Reference-based z-score calculation
# Inputs: preselected reference and study cohorts with harmonized measurements.
# Z-scores use the residual RMSE of regression models in the reference cohort.

reference_z <- function(reference, study, variable, adjust) {
  fit <- lm(reformulate(adjust, variable), data = reference)
  predicted <- predict(fit, newdata = study)
  rmse <- sqrt(mean(residuals(fit)^2))
  (study[[variable]] - predicted) / rmse
}

# 1. Cognitive measures ---------------------------------------------------
# Reverse ADAS error counts and TMT completion times so that higher scores
# indicate better performance. Run this block once on the original data.

reference$adas_immediate <- -reference$adas_immediate
reference$adas_delayed <- -reference$adas_delayed
reference$tmt_a <- -reference$tmt_a
reference$tmt_b <- -reference$tmt_b

study$adas_immediate <- -study$adas_immediate
study$adas_delayed <- -study$adas_delayed
study$tmt_a <- -study$tmt_a
study$tmt_b <- -study$tmt_b

# ADAS-Cog immediate recall
study$adas_immediate_z <- reference_z(
  reference, study, "adas_immediate", c("age", "education")
)

# ADAS-Cog delayed recall
# Additional sex adjustment retained from the original code.
study$adas_delayed_z <- reference_z(
  reference, study, "adas_delayed", c("age", "education", "sex")
)

# Trail Making Test A
study$tmt_a_z <- reference_z(
  reference, study, "tmt_a", c("age", "education")
)

# Trail Making Test B
study$tmt_b_z <- reference_z(
  reference, study, "tmt_b", c("age", "education")
)

# Animal verbal fluency
study$animal_fluency_z <- reference_z(
  reference, study, "animal_fluency", c("age", "education")
)

# 2. Plasma biomarkers ----------------------------------------------------
# Plasma p-tau217 standardized for age.
study$ptau217_z <- reference_z(reference, study, "ptau217", "age")

# 3. MRI biomarkers -------------------------------------------------------
# AD-signature cortical thickness standardized for age.
study$ad_thickness_z <- reference_z(reference, study, "ad_thickness", "age")

# Bilateral volume normalization: mean of available hemispheres / ICV.
volume_ratio <- function(left, right, icv) {
  rowMeans(cbind(left, right), na.rm = TRUE) / icv
}

# Age-adjusted hippocampal volume z-score using previously normalized volumes.
study$hippocampus_ratio_z <- reference_z(
  reference, study, "hippocampus_ratio", "age"
)

# 4. Quantitative white matter hyperintensities ----------------------------
# Optional sensitivity analysis using previously normalized WMH volumes.
if ("wmh_ratio" %in% names(reference) && "wmh_ratio" %in% names(study)) {
  study$wmh_z <- reference_z(reference, study, "wmh_ratio", "age")
}
