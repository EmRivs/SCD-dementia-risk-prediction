# MULTIPLE IMPUTATION ----

library(mice)

# Continuous variables standardized before imputation

vars_scale <- c(
  "age",
  "education",
  "memory",
  "executive",
  "ptau",
  "thickness",
  "hippocampus"
)


# 1. ALL-CAUSE DEMENTIA AND AD DEMENTIA ----

# Select variables included in the imputation model

imp_data <- study[, c(
  "age", "sex", "education", "apoe4",
  "memory", "executive",
  "ptau", "thickness", "hippocampus",
  "fazekas",
  "follow_up", "converted_dementia",
  "converted_AD", "apoe_count"
)]

# Standardization of continuous variables

for (v in vars_scale) {
  m <- mean(imp_data[[v]], na.rm = TRUE)
  s <- sd(imp_data[[v]], na.rm = TRUE)
  imp_data[[v]] <- (imp_data[[v]] - m) / s
}

# Define imputation methods

meth <- make.method(imp_data)

# Demographic, genetic and outcome variables
# are not imputed but are retained in the dataset.

meth[c(
  "follow_up", "converted_dementia", "converted_AD",
  "apoe4", "apoe_count",
  "age", "sex", "education"
)] <- ""

# Multiple imputation by chained equations

imp <- mice(
  imp_data,
  m = 20,
  method = meth,
  maxit = 20,
  seed = 123
)


# 2. MCI CONVERSION ----

# MCI analyses are restricted to the BioFINDER-2 cohort.
# Input: study_MCI, the preselected BioFINDER-2 sample.

imp_data_MCI <- study_MCI[, c(
  "age", "sex", "education", "apoe4",
  "memory", "executive",
  "ptau", "thickness", "hippocampus",
  "fazekas",
  "follow_up_MCI", "converted_MCI",
  "apoe_count"
)]

# Standardization of continuous variables

for (v in vars_scale) {
  m <- mean(imp_data_MCI[[v]], na.rm = TRUE)
  s <- sd(imp_data_MCI[[v]], na.rm = TRUE)
  imp_data_MCI[[v]] <- (imp_data_MCI[[v]] - m) / s
}

# Define imputation methods

meth_MCI <- make.method(imp_data_MCI)

meth_MCI[c(
  "follow_up_MCI", "converted_MCI",
  "apoe4", "apoe_count",
  "age", "sex", "education"
)] <- ""

# Multiple imputation by chained equations

imp_MCI <- mice(
  imp_data_MCI,
  m = 20,
  method = meth_MCI,
  maxit = 20,
  seed = 123
)