# Input: study data frame after z-score and cognitive composite calculation.

# Cognitive predictors: higher values indicate worse performance.
study$memory <- -study$memory_composite
study$executive <- -study$executive_composite

# MRI predictors: higher values indicate lower volume or thickness.
study$hippocampus <- -study$hippocampus_ratio_z
study$thickness <- -study$ad_thickness_z

# Plasma p-tau217: no inversion required.
study$ptau <- study$ptau217_z

# Fazekas score: 0-1 (absent/mild) versus 2-3 (moderate/severe).
# Other or missing scores are coded as NA; 0 is the reference level.
study$fazekas <- factor(
  ifelse(study$fazekas_score %in% c(0, 1), 0,
    ifelse(study$fazekas_score %in% c(2, 3), 1, NA)),
  levels = c(0, 1)
)
