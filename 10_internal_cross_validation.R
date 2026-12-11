# INTERNAL CROSS-VALIDATION ----
library(survival)
library(mice)
library(caret)

# Inputs: imp_data and imp_data_MCI from script 06;
# multivariable_models_* from script 08.
# Preserve original outcome types for fold allocation.
vars_scale <- c("age", "education", "memory", "executive",
                "ptau", "thickness", "hippocampus")

cv_cox_internal <- function(data, formula, time, event, K = 5,
                            m = 20, seed = 123, vars_scale,
                            mci = FALSE) {
  set.seed(seed)
  folds_list <- createFolds(data[[event]], k = K, list = TRUE)
  c_index_folds <- numeric(K)

  for (k in seq_len(K)) {
    test_id <- folds_list[[k]]
    train_id <- setdiff(seq_len(nrow(data)), test_id)
    train_data <- data[train_id, , drop = FALSE]
    test_data <- data[test_id, , drop = FALSE]

    # Scale using training data only.
    for (v in vars_scale) {
      m_val <- mean(train_data[[v]], na.rm = TRUE)
      s_val <- sd(train_data[[v]], na.rm = TRUE)
      train_data[[v]] <- (train_data[[v]] - m_val) / s_val
      test_data[[v]] <- (test_data[[v]] - m_val) / s_val
    }

    # Preserve the original cross-validation imputation specification.
    meth <- make.method(train_data)
    vars_no_impute <- c(time, "apoe4", "age", "sex", "education",
                        if (mci) "converted_MCI" else
                          c("converted_dementia", "converted_AD"))
    meth[vars_no_impute] <- ""
    pred <- make.predictorMatrix(train_data)
    pred[, event] <- 0
    fixed_predictors <- c("age", "sex", "education", if (mci) "apoe4")
    for (v in fixed_predictors) {
      pred[v, ] <- 0
      pred[, v] <- 1
      pred[v, v] <- 0
    }

    imp_train <- mice(train_data, m = m, method = meth,
                      predictorMatrix = pred, maxit = 20,
                      seed = seed + k, printFlag = FALSE)

    c_index_imps <- numeric(m)
    for (i in seq_len(m)) {
      train_i <- complete(imp_train, i)
      fit <- coxph(formula, data = train_i, x = TRUE)
      test_i <- test_data

      # Simple test-set imputation using the corresponding training dataset.
      for (v in names(test_i)) {
        if (any(is.na(test_i[[v]])) && v %in% names(train_i)) {
          if (is.numeric(test_i[[v]])) {
            test_i[[v]][is.na(test_i[[v]])] <- mean(train_i[[v]], na.rm = TRUE)
          } else if (is.factor(test_i[[v]])) {
            test_i[[v]] <- factor(test_i[[v]], levels = levels(train_i[[v]]))
            mode_val <- names(sort(table(train_i[[v]]), decreasing = TRUE))[1]
            test_i[[v]][is.na(test_i[[v]])] <- mode_val
          }
        }
      }

      pred_risk <- predict(fit, newdata = test_i)
      # Modern equivalent of survConcordance for predicted Cox risk.
      c_index_imps[i] <- concordance(
        Surv(test_i[[time]], test_i[[event]]) ~ pred_risk,
        reverse = TRUE
      )$concordance
    }
    c_index_folds[k] <- mean(c_index_imps)
  }
  list(mean = mean(c_index_folds), sd = sd(c_index_folds),
       all_folds = c_index_folds)
}

# Reuse the explicit model formulas from script 08, not the fitted coefficients.
# Each model is fitted anew within each training fold.

# 1. ALL-CAUSE DEMENTIA ----
cv_dementia <- lapply(multivariable_models_dementia, function(model) {
  cv_cox_internal(imp_data, formula(model$analyses[[1]]),
                  time = "follow_up", event = "converted_dementia",
                  vars_scale = vars_scale)
})

# 2. AD DEMENTIA ----
cv_AD <- lapply(multivariable_models_AD, function(model) {
  cv_cox_internal(imp_data, formula(model$analyses[[1]]),
                  time = "follow_up", event = "converted_AD",
                  vars_scale = vars_scale)
})

# 3. MCI CONVERSION ----
imp_data_MCI$fazekas <- factor(imp_data_MCI$fazekas, levels = c(0, 1))
cv_MCI <- lapply(multivariable_models_MCI, function(model) {
  cv_cox_internal(imp_data_MCI, formula(model$analyses[[1]]),
                  time = "follow_up_MCI", event = "converted_MCI",
                  vars_scale = vars_scale, mci = TRUE)
})

# Summary across the five folds.
cv_table <- function(results) {
  data.frame(Model = names(results),
             C_mean = vapply(results, function(x) x$mean, numeric(1)),
             C_sd = vapply(results, function(x) x$sd, numeric(1)))
}
print(cv_table(cv_dementia))
print(cv_table(cv_AD))
print(cv_table(cv_MCI))
