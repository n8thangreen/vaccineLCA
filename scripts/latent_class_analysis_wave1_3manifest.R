# ==============================================================================
# HARMONISED LATENT CLASS ANALYSIS (YEAR 1 DATA - 3 MANIFEST VARIABLES)
# ==============================================================================
# This script applies the methodology from the Oct 2025 (Year 2) analysis
# to the Year 1 dataset using 3 manifest attitude variables (vacc_eff, concerned, vacc_important).

library(poLCA)
library(dplyr)
library(nnet)
library(ggplot2)
library(effects)
library(tidyr)
library(poLCAExtra)
library(purrr)
library(gt)
library(forcats)
library(stringr)
library(scales)
library(RColorBrewer)

source(here::here("R/helper_functions.R"))

set.seed(123) # For reproducibility

# 1. LOAD DATA -----------------------------------------------------------------
load(here::here("../data_clean_wave1.RData"))

# 2. DATA PREPARATION ----------------------------------------------------------

# Form formula with 3 manifest variables (harmonised with wave 2)
form0 <- cbind(vacc_eff, concerned, vacc_important) ~ 1

# Select relevant columns and complete cases
data0 <- data[, c(
  "vacc_eff", "concerned", "vacc_important",
  "vacc_last_yr", "vacc_next_yr", "mmr_doses",
  "Age", "Age_Group_Binary", "Gender", "social_grade",
  "ethnicity_grp", "ethnicity_collapsed",
  "marital_status", "marital_collapsed",
  "house_tenure", "house_tenure_grouped",
  "working_status", "working_status_grouped",
  "parent_guardian18", "parent_guardian", "children_in_household",
  "borough")]

data_null <- na.omit(data0)

# 3. STEP 1: FIT NULL MODELS (MEASUREMENT MODEL) ------------------------------
model0_1 <- poLCA(form0, data = data_null, nclass = 1, maxiter = 10000, graphs = FALSE, nrep = 10)
model0_2 <- poLCA(form0, data = data_null, nclass = 2, maxiter = 10000, graphs = FALSE, nrep = 10)
model0_3 <- poLCA(form0, data = data_null, nclass = 3, maxiter = 10000, graphs = FALSE, nrep = 10)
model0_4 <- poLCA(form0, data = data_null, nclass = 4, maxiter = 10000, graphs = FALSE, nrep = 10)
model0_5 <- poLCA(form0, data = data_null, nclass = 5, maxiter = 10000, graphs = FALSE, nrep = 10)
model0_6 <- poLCA(form0, data = data_null, nclass = 6, maxiter = 10000, graphs = FALSE, nrep = 10)
model0_7 <- poLCA(form0, data = data_null, nclass = 7, maxiter = 10000, graphs = FALSE, nrep = 10)

# Model fit evaluation (AIC / BIC)
model_fit <- data.frame(
  Classes = c(1, 2, 3, 4, 5, 6),
  AIC     = c(model0_1$aic, model0_2$aic, model0_3$aic, model0_4$aic, model0_5$aic, model0_6$aic),
  BIC     = c(model0_1$bic, model0_2$bic, model0_3$bic, model0_4$bic, model0_5$bic, model0_6$bic)) |>
  pivot_longer(
    cols = c(AIC, BIC),
    names_to = "Criterion",
    values_to = "Value")

gg_fit <- ggplot(model_fit, aes(x = Classes, y = Value, color = Criterion, group = Criterion)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  labs(
    x = "Number of Latent Classes",
    y = "Criterion Value",
    title = "Model Fit Criteria by Number of Classes (Wave 1 - 3 Manifest)") +
  scale_x_continuous(breaks = unique(model_fit$Classes)) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  scale_color_manual(values = c("AIC" = "darkblue", "BIC" = "darkred"))

ggsave(plot = gg_fit, path = here::here("figures"),
       filename = "nclass_plot_wave1_3manifest.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")

# Likelihood Ratio Tests
poLCA.lrt(model0_3, model0_2)
poLCA.lrt(model0_4, model0_3)
poLCA.lrt(model0_5, model0_4)
poLCA.lrt(model0_6, model0_5)
poLCA.lrt(model0_7, model0_6)

# Assign class probabilities & predictions
data_null$posterior <- model0_3$posterior
data_null$predclass <- model0_3$predclass

save(data_null, file = here::here("output_data/lca_no_covariates_wave1_3manifest.RData"))

# 4. CLASS PROFILING -----------------------------------------------------------
threshold <- 0.998

strongly_in_class1_indices <- which(data_null$posterior[, 1] > threshold)
exemplar_1 <- data_null[strongly_in_class1_indices, ]

strongly_in_class2_indices <- which(data_null$posterior[, 2] > threshold)
exemplar_2 <- data_null[strongly_in_class2_indices, ]

strongly_in_class3_indices <- which(data_null$posterior[, 3] > threshold)
exemplar_3 <- data_null[strongly_in_class3_indices, ]

sapply(exemplar_1, get_mode)
sapply(exemplar_2, get_mode)
sapply(exemplar_3, get_mode)

data_by_class <- split(x = data_null, f = data_null$predclass)
lapply(data_by_class, nrow)

most_frequent_row <- lapply(
  data_by_class, FUN = function(x) {
    total_rows_in_x <- nrow(x)
    x |>
      group_by(across(everything())) |>
      summarise(count = n(), prop = count / total_rows_in_x, .groups = 'drop') |>
      arrange(desc(count)) |>
      slice_head(n = 5)
  }
)

# 5. GT PROFILES TABLE ---------------------------------------------------------
class_shares <- round(model0_3$P * 100, 1)

df_plot <- bind_rows(
  tidy_probs(model0_3$probs$vacc_eff, "Vaccine Efficacy", class_shares),
  tidy_probs(model0_3$probs$concerned, "Concerned", class_shares),
  tidy_probs(model0_3$probs$vacc_important, "Vaccine Importance", class_shares)
)

profiles_tab <- df_plot %>%
  group_by(Variable) %>%
  gt() %>%
  tab_header(title = "Latent Class Profiles (Year 1 Harmonised - 3 Manifest)") %>%
  fmt_number(columns = starts_with("Pr"), decimals = 3) %>%
  cols_label(
    `Pr(1)` = "Strongly Disagree",
    `Pr(2)` = "Tend to disagree",
    `Pr(3)` = "Don't know",
    `Pr(4)` = "Neither agree nor disagree",
    `Pr(5)` = "Tend to agree",
    `Pr(6)` = "Strongly Agree"
  ) %>%
  cols_move(columns = `Pr(4)`, after = `Pr(2)`) %>%
  data_color(columns = starts_with("Pr"), palette = "Blues", domain = c(0, 1))

print(profiles_tab)

save_gt_table <- function(gt_tab, filename) {
  if (requireNamespace("webshot2", quietly = TRUE)) {
    gtsave(gt_tab, filename = filename)
  } else {
    html_filename <- sub("\\.png$", ".html", filename)
    gtsave(gt_tab, filename = html_filename)
    message("Saved GT table as HTML (webshot2 not installed for PNG): ", html_filename)
  }
}

save_gt_table(profiles_tab, filename = here::here("tables/lca_table_wave1_3manifest.png"))

# 6. RADAR PLOT ----------------------------------------------------------------
if (requireNamespace("ggradar", quietly = TRUE)) {
  library(ggradar)

  rescale_likert <- function(x) {
    (as.numeric(x) - 1) / (length(levels(x)) - 1)
  }

  radar_data <- data_null |>
    group_by(predclass) |>
    summarise(
      `Took Flu Vax` = mean(vacc_last_yr == "Yes, I did", na.rm = TRUE),
      `Intend Flu Vax` = mean(vacc_next_yr %in% c("Very likely", "Fairly likely"), na.rm = TRUE),
      `MMR doses` = mean(mmr_doses == "Yes, I have", na.rm = TRUE),
      `Believes Effective` = mean(rescale_likert(vacc_eff), na.rm = TRUE),
      `High Concern` = mean(rescale_likert(concerned), na.rm = TRUE),
      `Believes Important` = mean(rescale_likert(vacc_important), na.rm = TRUE),
      `High Social Grade` = mean(social_grade == "High", na.rm = TRUE),
      `Young Parent` = mean(!parent_guardian %in% c("Over 18 years", "Not parent/ guardian"), na.rm = TRUE),
      `Over 55` = mean(Age == "55+", na.rm = TRUE)
    )

  my_colors <- brewer.pal(max(3, nrow(radar_data)), "Set1")[1:nrow(radar_data)]

  radar_plot <- ggradar(
    radar_data,
    values.radar = c("0%", "50%", "100%"),
    grid.min = 0, grid.mid = 0.5, grid.max = 1,
    group.line.width = 1,
    group.point.size = 3,
    background.circle.colour = "white",
    gridline.mid.colour = "grey",
    group.colours = my_colors,
    legend.position = "bottom"
  )

  ggsave(plot = radar_plot, path = here::here("figures"),
         filename = "radar_plot_wave1_3manifest.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")
} else {
  message("Skipping radar plot: package 'ggradar' is not installed.")
}

# 7. STEP 2: ADD COVARIATES (FIXED PARAMETER APPROACH) -------------------------
entropy_score <- calc_entropy(model0_3)
print(paste("Entropy:", round(entropy_score, 3)))

data_3step <- data_null |>
  filter(marital_status != "blank", ethnicity_grp != "Prefer not to say") |>
  droplevels()

form_cov <- cbind(vacc_eff, concerned, vacc_important) ~
  Age + Gender + social_grade + ethnicity_grp + marital_status +
  working_status_grouped + parent_guardian18 + children_in_household

probs_start <- model0_3$probs

model_cov <- poLCA(
  form_cov,
  data = data_3step,
  nclass = 3,
  probs.start = probs_start,
  maxiter = 1000,
  nrep = 1,
  verbose = FALSE,
  graphs = FALSE
)

print_poLCA_stars(model_cov)

# 8. FOREST PLOT OF ODDS RATIOS ------------------------------------------------
get_lca_coeffs <- function(model, class_num) {
  matrix_col <- class_num - 1
  tibble(
    term = rownames(model$coeff),
    estimate = model$coeff[, matrix_col],
    std.error = model$coeff.se[, matrix_col]
  ) |>
    mutate(
      comparison = paste0("Class ", class_num, " vs Class 1"),
      OR = exp(estimate),
      conf.low = exp(estimate - 1.96 * std.error),
      conf.high = exp(estimate + 1.96 * std.error),
      p.value = 2 * (1 - pnorm(abs(estimate / std.error))),
      Significant = ifelse(p.value < 0.05, "Significant", "Not Significant")
    )
}

plot_data <- bind_rows(
  get_lca_coeffs(model_cov, 2),
  get_lca_coeffs(model_cov, 3)
) |>
  filter(term != "(Intercept)") |>
  mutate(
    clean_label = case_when(
      str_detect(term, "^Age") ~ str_replace(term, "Age", "Age: "),
      str_detect(term, "^Gender") ~ str_replace(term, "Gender", "Gender: "),
      str_detect(term, "^social_grade") ~ str_replace(term, "social_grade", "Social Grade: "),
      str_detect(term, "^ethnicity_grp") ~ str_replace(term, "ethnicity_grp", "Ethnicity: "),
      str_detect(term, "^marital_status") ~ str_replace(term, "marital_status", "Marital: "),
      str_detect(term, "^working_status") ~ str_replace(term, "working_status", "Work: "),
      str_detect(term, "^children_in_household") ~ str_replace(term, "children_in_household", "Children: "),
      TRUE ~ term
    ),
    var_group = str_extract(clean_label, "^[^:]+"),
    level_only = str_remove(clean_label, "^[^:]+: ")
  )

poLCA_forest <- ggplot(plot_data, aes(x = OR, y = level_only, color = Significant)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_point(size = 2) +
  facet_grid(var_group ~ comparison, scales = "free_y", space = "free_y") +
  scale_x_log10() +
  scale_color_manual(values = c("Not Significant" = "grey80", "Significant" = "#E41A1C")) +
  theme_bw() +
  labs(
    title = "Predictors of Class Membership (Wave 1 Harmonised - 3 Manifest)",
    x = "Odds Ratio (Log Scale)",
    y = ""
  ) +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold"),
    strip.background = element_rect(fill = "grey95"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(plot = poLCA_forest, path = here::here("figures"),
       filename = "poLCA_forest_wave1_3manifest.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")

# 9. BINARY LOGISTIC REGRESSION & BOROUGH ANALYSIS -----------------------------
data_3step$predicted_class <- model0_3$predclass[which(data_null$marital_status != "blank" & data_null$ethnicity_grp != "Prefer not to say")]
data_3step$is_class_2 <- ifelse(data_3step$predicted_class == 2, 1, 0)

binary_model <- glm(
  is_class_2 ~ Age + Gender + social_grade + ethnicity_grp + marital_status + working_status_grouped + parent_guardian18 + children_in_household,
  data = data_3step, family = "binomial")

summary(binary_model)

data_cov <- data_3step
data_cov$posterior <- model_cov$posterior
data_cov$predclass <- factor(model_cov$predclass)

if ("borough" %in% names(data_cov)) {
  area_summary <- data_cov %>%
    group_by(borough, predclass) %>%
    summarise(count = n(), .groups = "drop_last") %>%
    mutate(percentage = count / sum(count)) |>
    select(-count)

  area_summary_wide <- area_summary |>
    tidyr::pivot_wider(names_from = "predclass", values_from = "percentage")

  print(na.omit(area_summary_wide), n = 100)
}

# 10. SAVE OUTPUTS -------------------------------------------------------------
save(model_cov, data_cov, file = here::here("output_data/lca_harmonised_year1.RData"))
