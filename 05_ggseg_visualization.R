# Regional brain maps from age-adjusted logistic regression models.
# Run after 04_regional_brain_analysis.R.
# Input: cortical_results, subcortical_results, ad_cortical_results.
# Only significant negative associations are displayed.

library(ggplot2)
library(ggseg)
library(dplyr)
library(paletteer)
library(stringr)

# 1. Cortical thickness and all-cause dementia progression: logistic regression adjusted for age
cortical_results_map <- cortical_results |>
  mutate(display = ifelse(fdr <= 0.05 & z <= -1.96, z, NA_real_))

plot_cortical_data <- dk$data |>
  left_join(cortical_results_map, by = "label")

plot_cortical <- ggplot(plot_cortical_data, aes(fill = display)) +
  geom_brain(atlas = dk, position = position_brain(hemi ~ side), color = "grey90") +
  scale_fill_gradientn(
    colors = as.character(paletteer_c("grDevices::BluYl", 30)),
    na.value = "grey",
    name = "z value"
  ) +
  labs(title = str_wrap("Cortical thickness and all-cause dementia progression: logistic regression adjusted for age", width = 60)) +
  theme_void() +
  theme(plot.title = element_text(family = "Arial", size = 14,
                                 face = "bold", hjust = 0.5, lineheight = 1.2))

print(plot_cortical)

# 2. Amygdala and hippocampal volumes and all-cause dementia progression: ICV-normalized volumes, logistic regression adjusted for age
subcortical_results_map <- subcortical_results |>
  mutate(display = ifelse(fdr <= 0.05 & z <= -1.96, z, NA_real_))

plot_subcortical_data <- aseg$data |>
  left_join(subcortical_results_map, by = "label") |>
  filter(side == "coronal")

plot_subcortical <- ggplot(plot_subcortical_data, aes(fill = display)) +
  geom_brain(atlas = aseg, side = "coronal") +
  scale_fill_gradientn(
    colors = as.character(paletteer_c("grDevices::BluYl", 30)),
    na.value = "#8A9497", limits = c(-6.5, -1.96),
    name = "z value"
  ) +
  labs(title = str_wrap("Amygdala and hippocampal volumes and all-cause dementia progression: ICV-normalized volumes, logistic regression adjusted for age", width = 60)) +
  theme_void() +
  theme(plot.title = element_text(family = "Arial", size = 14,
                                 face = "bold", hjust = 0.5, lineheight = 1.2))

print(plot_subcortical)

# 3. Cortical thickness and AD dementia progression: logistic regression adjusted for age and sex
ad_cortical_results_map <- ad_cortical_results |>
  mutate(display = ifelse(fdr <= 0.05 & z <= -1.96, z, NA_real_))

plot_ad_cortical_data <- dk$data |>
  left_join(ad_cortical_results_map, by = "label")

plot_ad_cortical <- ggplot(plot_ad_cortical_data, aes(fill = display)) +
  geom_brain(atlas = dk, position = position_brain(hemi ~ side), color = "grey90") +
  scale_fill_gradientn(
    colors = as.character(paletteer_c("grDevices::Blue-Yellow", 30)),
    na.value = "grey",
    name = "z value"
  ) +
  labs(title = str_wrap("Cortical thickness and AD dementia progression: logistic regression adjusted for age and sex", width = 60)) +
  theme_void() +
  theme(plot.title = element_text(family = "Arial", size = 14,
                                 face = "bold", hjust = 0.5, lineheight = 1.2))

print(plot_ad_cortical)

