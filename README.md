# Dementia risk prediction in subjective cognitive decline

R analysis code accompanying the article:

Rivera Sánchez M, et al. *The Role of Clinical, Plasma, and Imaging Biomarkers in Assessing Future Dementia Risk in Individuals With Subjective Cognitive Decline*. Neurology. 2026;106:e214983.

[DOI](https://doi.org/10.1212/WNL.0000000000214983) | [PubMed](https://pubmed.ncbi.nlm.nih.gov/42133909/)

## Overview

This repository provides a refactored version of the statistical analysis code used to assess clinical, plasma and imaging biomarkers of progression to all-cause dementia, Alzheimer's disease (AD) dementia and mild cognitive impairment (MCI) in individuals with subjective cognitive decline (SCD) from the BioFINDER-1 and BioFINDER-2 cohorts.

The study included 469 participants with SCD, of whom 84 progressed to dementia, including 56 to AD dementia. MCI progression was assessed in BioFINDER-2 only (249 participants; 84 events).

The repository includes statistical analyses and regional brain maps. Code for the remaining figures, cohort selection, diagnostic adjudication and internal data management is not included.

## Data availability

Individual-level BioFINDER data are not included. Access is subject to the ethical approvals, data protection requirements and material transfer agreements described in the accompanying article. The scripts require authorized, preselected and harmonized data; they do not constitute a standalone raw-data processing pipeline.

## Software requirements

The article reports R version 4.5.0. The historical package versions are not specified here. Install the packages listed in `00_packages.R` before running the analyses:

```r
install.packages(c("survival", "survminer", "broom", "mice", "caret",
                   "dplyr", "stringr", "ggplot2", "ggseg", "ggthemes",
                   "paletteer", "gt"))
```

The `stats` package is included with R. Compatible versions of the brain atlases and palettes are required for script 05.

## Repository structure

| Script | Description |
|---|---|
| `00_packages.R` | Load R packages. |
| `01_z_scores.R` | Reference-based regression z-scores for cognitive, plasma and MRI measures. |
| `02_cognitive_composites.R` | Memory and attention/executive function composites. |
| `03_predictor_preparation.R` | Predictor direction and dichotomization of Fazekas scores. |
| `04_regional_brain_analysis.R` | Regional logistic regressions and FDR correction. |
| `05_ggseg_visualization.R` | Cortical and subcortical brain maps. |
| `06_multiple_imputation.R` | Multiple imputation for dementia and MCI analyses. |
| `07_single_predictor_models.R` | Adjusted single-predictor Cox models. |
| `08_multivariable_models.R` | Multivariable Cox models and performance estimates. |
| `09_model_performance.R` | Summary tables of Harrell's C-index and AIC. |
| `10_internal_cross_validation.R` | Five-fold internal cross-validation. |
| `11_sensitivity_analyses.R` | Complete-case, quantitative WMH and exploratory non-AD dementia analyses. |

## Required inputs

Prepare the following data frames externally, with one row per participant:

| Object | Contents |
|---|---|
| `reference` | Preselected cognitively unimpaired reference cohort. |
| `study` | Preselected SCD cohort for dementia analyses. |
| `study_MCI` | Preselected BioFINDER-2 sample for MCI analyses, with prepared predictors. |
| `study_CC` | Original common complete-case sample for dementia analyses. |
| `study_MCI_CC` | Original common complete-case sample for MCI analyses. |

The reference and study data require `age`, `education`, `sex`, `adas_immediate`, `adas_delayed` (error counts), `tmt_a`, `tmt_b` (completion times), `animal_fluency`, `ptau217`, `ad_thickness` (surface-area-weighted AD signature), and `hippocampus_ratio` (bilateral mean volume divided by intracranial volume [ICV]). The quantitative white matter hyperintensity (WMH) analysis additionally requires `wmh_ratio` (WMH volume divided by ICV) in both reference and study data.

The study data also require `fazekas_score` (0–3), `apoe4` (0/1), `apoe_count` (0–2), `follow_up`, `converted_dementia` and `converted_AD`. Event indicators must use 0 for no event and 1 for an event. Script 04 uses the aliases `dementia` and `ad_dementia` for the same dementia outcomes. Regional MRI columns follow the `aparc_ct_avg_<region>_L/R` and `samseg_vols_<Left/Right>_<Amygdala/Hippocampus>` naming conventions, together with `icv_mm3`. Script 04 normalizes subcortical volumes internally.

The MCI and complete-case inputs must already contain the prepared predictors `age`, `sex`, `education`, `memory`, `executive`, `ptau`, `thickness`, `hippocampus`, `fazekas`, and `apoe4`, with `apoe_count` additionally required for MCI imputation. MCI inputs use `follow_up_MCI` and `converted_MCI`; dementia complete-case inputs use the dementia follow-up and event columns. Include `wmh_z` in `study_MCI` for the quantitative WMH analysis. Preserve original variable types, factor levels, sample membership and row order.


## Statistical methods

- **Reference-based standardization:** the published reference cohort comprised 607 cognitively unimpaired participants aged over 50 years with normal CSF Aβ42/40 ratio. Regression-based z-scores are calculated as (observed − predicted)/RMSE. Cognitive scores are adjusted for age and education, with additional sex adjustment for delayed recall in the supplied code. Plasma and MRI measures are adjusted for age.
- **Cognitive composites:** memory is the mean of standardized ADAS-Cog immediate and delayed recall; attention/executive function is the mean of standardized animal fluency, TMT-A and TMT-B. ADAS error counts and TMT completion times are reversed before standardization. Cognitive composites and hippocampal and cortical thickness z-scores are reversed for risk modeling.
- **Regional imaging:** logistic regressions assess 68 cortical regions and four ICV-normalized hippocampal/amygdala volumes for all-cause dementia, and 68 cortical regions for AD dementia. The supplied AD cortical models additionally adjust for sex. FDR correction is applied separately to each analysis. Brain maps display negative Wald z-statistics meeting FDR ≤ 0.05 and z ≤ −1.96; these statistics are not measures of the magnitude of atrophy.
- **Multiple imputation:** MICE uses 20 imputations, 20 iterations and seed 123 in script 06. Continuous predictors are standardized; demographic, APOE and outcome variables are retained without imputation. Cox estimates are pooled using Rubin's rules. Apparent discrimination is summarized by the mean and SD of Harrell's C-index across imputations; mean AIC is reported for multivariable models.
- **Single-predictor models:** each biomarker is evaluated separately with adjustment for age, sex and education. The supplied imputed MCI single-predictor block includes Fazekas only.

### Multivariable models

| Model | Predictors |
|---|---|
| Demographic | Age, sex, education |
| Cognition | Demographic + memory and attention/executive composites |
| Plasma | Cognition + plasma p-tau217 |
| MRI | Cognition + AD-signature cortical thickness, hippocampal volume and dichotomized Fazekas score |
| Combined | Cognition + plasma and MRI predictors |

The cognition, plasma, MRI and combined models are additionally fitted with APOE4 carrier status, yielding nine models per outcome in script 08.

### Internal validation and sensitivity analyses

Script 10 implements five-fold internal validation using `caret::createFolds()` with the supplied outcome types. Scaling and multiple imputation are performed within the training folds; missing test values are replaced using training-derived means or modes. Test-set C-indices are averaged across the 20 imputations and summarized as mean and SD across folds.

Script 11 includes multivariable models in the original preselected common complete-case samples, individual quantitative SAMSEG-WMH models for all three outcomes, MRI models replacing Fazekas with quantitative WMH for all-cause dementia and MCI, and an exploratory adjusted Fazekas model for non-AD dementia.

## Implementation and reproducibility notes

This public version has been reorganized and variable names have been harmonized. It has not been execution-validated against the original data or published estimates. 

## Citation

Please cite the accompanying article when using this code:

Rivera Sánchez M, et al. The Role of Clinical, Plasma, and Imaging Biomarkers in Assessing Future Dementia Risk in Individuals With Subjective Cognitive Decline. *Neurology*. 2026;106:e214983. https://doi.org/10.1212/WNL.0000000000214983
