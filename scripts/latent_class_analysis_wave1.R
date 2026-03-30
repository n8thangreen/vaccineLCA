# latent class analysis with WWGV vaccine survey data
# wave 1 (2024)


library(poLCA)
library(dplyr)
library(nnet)
library(ggplot2)
library(effects)
library(tidyr)
library(poLCAExtra)
library(purrr)

set.seed(123)

load(here::here("../data_clean_wave1.RData"))

# model formula (all variables must be factors or integers)
# no covariates
form0 <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ 1

data0 <- data[, c(
  "vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff", "concerned",
  "Age", "Gender", "social_grade", "ethnicity_grp", "marital_status", "marital_collapsed", "house_tenure",
  "working_status", "parent_guardian18", "parent_guardian", "children_in_household")]

# check NAs
all(sapply(data0, FUN = \(x) table(is.na(x))) == nrow(data0))

data_complete <- na.omit(data[, c(
  "vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff", "concerned",
  "Age", "Age_Group_Binary", "Gender", "social_grade",
  "ethnicity_grp", "ethnicity_collapsed",
  "marital_status", "marital_collapsed",
  "house_tenure", "house_tenure_grouped",
  "working_status", "working_status_grouped",
  "parent_guardian18", "parent_guardian", "children_in_household")])

data_null <- data_complete

# fit different number of classes
model0_1 <- poLCA(form0, data = data_null, nclass = 1, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_2 <- poLCA(form0, data = data_null, nclass = 2, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_3 <- poLCA(form0, data = data_null, nclass = 3, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_4 <- poLCA(form0, data = data_null, nclass = 4, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_5 <- poLCA(form0, data = data_null, nclass = 5, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_6 <- poLCA(form0, data = data_null, nclass = 6, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_7 <- poLCA(form0, data = data_null, nclass = 7, maxiter = 10000, graphs = TRUE, nrep = 10)

# decide how many classes? ---

model_fit <- data.frame(
  Classes = c(1, 2, 3, 4, 5, 6),
  AIC     = c(model0_1$aic, model0_2$aic, model0_3$aic, model0_4$aic, model0_5$aic, model0_6$aic),
  BIC     = c(model0_1$aic, model0_2$bic, model0_3$bic, model0_4$bic, model0_5$bic, model0_6$bic)) |>
  pivot_longer(
    cols = c(AIC, BIC),
    names_to = "Criterion",
    values_to = "Value")

# line plot of AIC, BIC for different number of latent classes
gg <-
  ggplot(model_fit, aes(x = Classes, y = Value,
                        color = Criterion, group = Criterion)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  labs(
    x = "Number of Latent Classes",
    y = "Criterion Value") +
  scale_x_continuous(breaks = unique(model_fit$Classes)) + # Ensure all class numbers are ticks
  theme_minimal() +
  theme(
    legend.position = "bottom") +
  scale_color_manual(values = c("AIC" = "darkblue", "BIC" = "darkred"))

gg

ggsave(plot = gg, path = here::here("figures"),
       filename = "nclass_plot_wave1.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")

# likelihood ratio test
poLCA.lrt(model0_3, model0_2)
poLCA.lrt(model0_4, model0_3)
poLCA.lrt(model0_5, model0_4)
poLCA.lrt(model0_6, model0_5)
poLCA.lrt(model0_7, model0_6)

model0_3$probs

# assign people to classes
data_null$posterior <- model0_3$posterior
data_null$predclass <- model0_3$predclass

save(data_null, file = here::here("output_data/lca_no_covariates_wave1.RData"))

#################################################
# understand what type of person in each class

# Individuals with the highest chance of being in a class
#
# the issue with this is that there are lots of individuals in these groups
# and its not always clear what they have in common

threshold <- 0.998

strongly_in_class1_indices <- which(data_null$posterior[, 1] > threshold)
exemplar_1 <- data_null[strongly_in_class1_indices, ]
exemplar_1

strongly_in_class2_indices <- which(data_null$posterior[, 2] > threshold)
exemplar_2 <- data_null[strongly_in_class2_indices, ]
exemplar_2

strongly_in_class3_indices <- which(data_null$posterior[, 3] > threshold)
exemplar_3 <- data_null[strongly_in_class3_indices, ]
exemplar_3

## most frequent assuming independent columns

# marginal proportions
apply(exemplar_1, 2, \(x) prop.table(table(x)))
apply(exemplar_2, 2, \(x) prop.table(table(x)))
apply(exemplar_3, 2, \(x) prop.table(table(x)))

get_mode <- function(x) {
  x <- x[!is.na(x)]
  names(which.max(table(x)))
}

# single best
sapply(exemplar_1, get_mode)
sapply(exemplar_2, get_mode)
sapply(exemplar_3, get_mode)


## alternatively
# single most frequent profile without probabilities
data_by_class <- split(x = data_null, f = data_null$predclass)

# size of each class
lapply(data_by_class, nrow)

#
most_frequent_row <- lapply(
  data_by_class, FUN = function(x) {
    total_rows_in_x <- nrow(x)

    x |>
      group_by(across(everything())) |>
      summarise(
        count = n(),
        prop = count / total_rows_in_x,
        .groups = 'drop'
      ) |>
      arrange(desc(count)) |>
      slice_head(n = 5)
  }
)

most_frequent_row

# ----------------
# pretty table ---

library(gt)

# 1. Define a helper function to extract probs with correct names
extract_lca_probs <- function(model, data, var_name, clean_name) {

  # Extract the probability matrix for this specific variable
  prob_matrix <- model$probs[[var_name]]

  # Get the actual factor levels (the text) from the original data
  level_names <- levels(data[[var_name]])

  # Verify dimensions match (Safety check)
  if(ncol(prob_matrix) != length(level_names)) {
    stop(paste(
      "Mismatch: Model has", ncol(prob_matrix), "levels but data has", length(level_names)))
  }

  as.data.frame(prob_matrix) %>%
    mutate(Class = paste0("Class ", 1:n())) %>% # Create Class ID
    pivot_longer(-Class, values_to = "Prob") %>% # Make it long
    group_by(Class) %>%
    mutate(Level = level_names[row_number()]) %>% # Assign real text names
    ungroup() %>%
    mutate(Variable = clean_name) %>%
    select(Variable, Level, Class, Prob)
}

vars_to_plot <- c(
  "vacc_eff"       = "Vaccine Efficacy",
  "concerned"      = "Concerned",
  # "vacc_important" = "Vaccine Importance",
  "mmr_doses"      = "MMR Doses",
  "vacc_next_yr"   = "Vaccinate Next Year",
  "vacc_last_yr"   = "Vaccinated Last Year"
)

# Loop through and combine
plot_data <- map2_dfr(names(vars_to_plot), vars_to_plot,
                      ~extract_lca_probs(model0_3, data0, .x, .y))

# Add Class Share % to column headers
class_shares <- round(model0_3$P * 100, 1)
class_labels <-
  paste0("Class ", 1:length(class_shares), " (", class_shares, "%)")

lca_table <- plot_data %>%
  # Reshape: Classes become columns
  pivot_wider(names_from = Class, values_from = Prob) %>%

  # Rename columns to include the % share
  rename_with(~class_labels, starts_with("Class")) %>%

  gt(groupname_col = "Variable", rowname_col = "Level") %>%

  fmt_percent(columns = starts_with("Class"), decimals = 0) %>%

  data_color(
    columns = starts_with("Class"),
    method = "numeric",
    palette = "Blues",
    domain = c(0, 1) # Force scale from 0% to 100%
  ) %>%

  # Clean up layout
  tab_options(
    row_group.font.weight = "bold"
    # column_labels.markdown = TRUE # Allows the <br> in headers
  )

lca_table

gtsave(lca_table, filename = here::here("tables/lca_table_wave1.png"))


#################
# radar plot

library(scales)
library(ggradar)
library(RColorBrewer)

# 1. Define helper to turn Likert (1-5) into 0-1 range
rescale_likert <- function(x) {
  # Convert factor to number (1-5), subtract 1, divide by 4 -> 0 to 1
  (as.numeric(x) - 1) / 4
}

# 2. Summarize the "Average Person" per cluster
radar_data <- data_null |>
  group_by(predclass) |>
  summarise(
    # --- Behaviors (Proportions) ---
    `Took Flu Vax` = mean(vacc_last_yr == "Yes, I did", na.rm = TRUE),
    `Intend Flu Vax` = mean(vacc_next_yr %in% c("Very likely", "Fairly likely"), na.rm = TRUE),
    `MMR doses` = mean(mmr_doses == "Yes, I have", na.rm = TRUE),

    # --- Attitudes (Likert converted to 0-1 Score) ---
    # High score = High effectiveness / High concern
    `Believes Effective` = mean(rescale_likert(vacc_eff), na.rm = TRUE),
    `High Concern` = mean(rescale_likert(concerned), na.rm = TRUE),

    # --- Demographics (Target groups) ---
    `High Social Grade` = mean(social_grade == "High", na.rm = TRUE),
    `Young Parent` = mean(!parent_guardian %in% c("Over 18 years", "Not parent/ guardian"), na.rm = TRUE),
    # `Parent` = mean(parent_guardian != "Not parent/ guardian", na.rm = TRUE),
    `Over 55` = mean(Age == "55+", na.rm = TRUE)
  )

my_colors <- brewer.pal(nrow(radar_data), "Set1")

radar_plot <-
  ggradar(
    radar_data,
    values.radar = c("0%", "50%", "100%"), # Axis labels
    grid.min = 0, grid.mid = 0.5, grid.max = 1,

    # Styling
    group.line.width = 1,
    group.point.size = 3,
    background.circle.colour = "white",
    gridline.mid.colour = "grey",
    group.colours = my_colors,
    legend.position = "bottom"
  )

radar_plot

ggsave(plot = radar_plot, path = here::here("figures"),
       filename = "radar_plot_wave1.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")

###############################################
# bias-adjusted 3-Step approach

# check class separation ---

entropy_score <- calc_entropy(model0_3)  # 0.84 so not bad
print(paste("Entropy:", round(entropy_score, 3)))
# If this is < 0.90, consider one-step approach


# --- multinomial regression relative to baseline ---

# deal with separation by collapsing groups
data_3step <- data0 |>
  filter(marital_status != "blank") |>
  # ethnicity_grp != "Prefer not to say") |>
  droplevels() #

# formula
# form_cov <- cbind(vacc_eff, concerned, vacc_important) ~  # wave 2 manifest variables
form_cov <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~
  Age + Gender + social_grade + ethnicity_grp + marital_collapsed + working_status + children_in_household  # + parent_guardian18

model_cov <- poLCA(
  form_cov,
  data = data_3step,
  nclass = 3,
  verbose = FALSE,
  nrep = 10) #probs.start = saved_start_probs_cov

# # for fixed starting probs
# model_cov <- poLCA(
#   form_cov,
#   data = data_3step,
#   nclass = 3,
#   probs.start = master_class_definitions,
#   nrep = 1, # Only need 1 rep because we are giving it the "correct" answer to start with
#   maxiter = 1000,
#   verbose = FALSE
# )

print_poLCA_stars(model_cov)

## forest plot of ORs ---

# 1. Helper function to extract data for a specific class comparison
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

library(stringr)

# 2. Combine data for Class 2 and Class 3
# 2. Extract and Create Clean Labels
plot_data <- bind_rows(
  get_lca_coeffs(model_cov, 2),
  get_lca_coeffs(model_cov, 3)
) |>
  filter(term != "(Intercept)") |>
  mutate(
    # Create a nice "Variable: Level" label using regex
    clean_label = case_when(
      str_detect(term, "^Age") ~ str_replace(term, "Age", "Age: "),
      str_detect(term, "^Gender") ~ str_replace(term, "Gender", "Gender: "),
      str_detect(term, "^social_grade") ~ str_replace(term, "social_grade", "Social Grade: "),
      str_detect(term, "^ethnicity_grp") ~ str_replace(term, "ethnicity_grp", "Ethnicity: "),
      str_detect(term, "^marital_collapsed") ~ str_replace(term, "marital_collapsed", "Marital: "),
      str_detect(term, "^working_status") ~ str_replace(term, "working_status", "Work: "),
      str_detect(term, "^children_in_household") ~ str_replace(term, "children_in_household", "Children: "),
      TRUE ~ term # Fallback
    )
  )

# Create a "Variable Group" column for faceting
plot_data <- plot_data |>
  mutate(
    var_group = str_extract(clean_label, "^[^:]+"), # Extracts text before the colon
    level_only = str_remove(clean_label, "^[^:]+: ") # Extracts text after the colon
  )

ggplot(plot_data, aes(x = OR, y = level_only, color = Significant)) +

  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_point(size = 2) +

  # --- THE KEY CHANGE: Grid Faceting ---
  # Rows = Variable Group (Age, Work, etc)
  # Cols = Class Comparison (Class 2 vs 1, Class 3 vs 1)
  facet_grid(var_group ~ comparison, scales = "free_y", space = "free_y") +

  scale_x_log10() +
  scale_color_manual(values = c("Not Significant" = "grey80", "Significant" = "#E41A1C")) +

  theme_bw() + # BW theme looks cleaner with grids
  labs(
    title = "Predictors of Class Membership",
    x = "Odds Ratio (Log Scale)",
    y = ""
  ) +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold"), # Make row labels horizontal
    strip.background = element_rect(fill = "grey95"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(plot = poLCA_forest, path = here::here("figures"),
       filename = "poLCA_forest_wave1.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")

# --- binary logistic regression (vs everyone else) ---
# "classify-analyse" approach

# extract class membership from basic model
data_3step$predicted_class <- model0_3$predclass[data0$marital_status != "blank"]

# create a binary variable for specific class care about (e.g., Class 2)
# Returns 1 if Class 2, 0 if Class 1 or 3
data_3step$is_class_2 <- ifelse(data_3step$predicted_class == 2, 1, 0)

binary_model <- glm(
  is_class_2 ~ Age + Gender + social_grade + ethnicity_grp + marital_status + working_status + parent_guardian + children_in_household,
  data = data_3step, family = "binomial")

summary(binary_model)
exp(coef(binary_model))  # odds-ratio

# plot class 2 predictions ---

# create a new dataset to "predict" on
# We vary one but keep other variables constant
# new_data <- data.frame(age = seq(min(data_3step$Age), max(data_3step$Age), by = 1))
new_data <- data.frame(age = levels(data_3step$Age))

# calculate probabilities manually (poLCA doesn't have a 'predict' function for new data)
# probs <- poLCA.pred(lca_cov, new_data) # NOTE: poLCA doesn't have a native .pred function, we must use the coefficients.

# --- SIMPLIFIED ALTERNATIVE FOR PLOTTING ---
# just plot existing posterior probabilities against age for specific class

# get probability of being in Class 2 for every person
class2_prob <- model0_3$posterior[data0$marital_status != "blank", 2]

covariate_names <-
  c("Age", "Gender", "social_grade", "ethnicity_grp", "marital_status",
    "working_status", "parent_guardian", "children_in_household")

for (cov in covariate_names) {
  plot(data_3step[[cov]], class2_prob,
       xlab = cov,
       ylab = "Probability of Class 2",
       col = "lightgrey")
  # outline = FALSE)  # hides extreme outliers for clarity

  # calculate the MEAN probability for each group
  group_means <- tapply(class2_prob, data_3step[[cov]], mean)

  # trend line
  points(group_means,
         type = "b",
         pch = 19,
         col = "red",
         lwd = 3)
}

##################################################################
# with area id

# without area id in model ---

area_summary <- data_cov %>%
  group_by(borough_name, predclass) %>%
  summarise(count = n()) %>%
  mutate(percentage = count / sum(count)) |>
  select(-count)

area_summary_wide <-
  area_summary |>
  tidyr::pivot_wider(names_from = "predclass",
                     values_from = "percentage")

# area_summary_wide[which(area_summary_wide$`3` > 0.65), ]


print(na.omit(area_summary_wide), n = 100)


