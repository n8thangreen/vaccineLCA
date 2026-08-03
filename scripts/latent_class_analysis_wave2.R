# latent class analysis with WWGV vaccine survey data
# using wave 2
# october 2025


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
library(marginaleffects)

set.seed(123)

# # assume this is the model with the reproducible order
# # so that classes are in the same order
#
# saved_start_probs_0 <- model0_3$probs.start
# saved_start_probs_cov <- model_cov$probs.start
#
# save(saved_start_probs_0, saved_start_probs_cov,
#      file = here::here("data/saved_start_probs.RData"))
# load(here::here("data/saved_start_probs.RData"))

load(here::here("../data_clean_wave2.RData"))

SAVE_MODE <- FALSE

# model formula (all variables must be factors or integers)
# no covariates
form_null <- cbind(vacc_eff, concerned, vacc_important) ~ 1

#
data_complete <- na.omit(data[, c(
  "vacc_eff", "concerned", "vacc_important",
  "Age", "Age_Group_Binary", "Gender", "social_grade", "ethnicity_grp", "ethnicity_collapsed",
  "marital_status", "marital_collapsed",
  "working_status", "working_status_grouped",
  "parent_guardian18", "parent_guardian", "children_in_household",
  "borough_name")])

data_null <- data_complete

# fit different number of classes ---

model0_1 <- poLCA(form_null, data = data_null, nclass = 1, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_2 <- poLCA(form_null, data = data_null, nclass = 2, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_3 <- poLCA(form_null, data = data_null, nclass = 3, maxiter = 10000, graphs = TRUE, nrep = 10) #probs.start = saved_start_probs_0

# check different number of latent classes
check_num_classes <- FALSE

if (check_num_classes) {
  model0_4 <- poLCA(form_null, data = data_null, nclass = 4, maxiter = 10000, graphs = TRUE, nrep = 10)
  model0_5 <- poLCA(form_null, data = data_null, nclass = 5, maxiter = 10000, graphs = TRUE, nrep = 10)
  model0_6 <- poLCA(form_null, data = data_null, nclass = 6, maxiter = 10000, graphs = TRUE, nrep = 10)
  model0_7 <- poLCA(form_null, data = data_null, nclass = 7, maxiter = 10000, graphs = TRUE, nrep = 10)

  # decide how many classes?

  model_fit <- data.frame(
    Classes = c(1, 2, 3, 4, 5, 6),
    AIC     = c(model0_1$aic,
                model0_2$aic,
                model0_3$aic,
                model0_4$aic,
                model0_5$aic,
                model0_6$aic),
    BIC     = c(model0_1$aic,
                model0_2$bic,
                model0_3$bic,
                model0_4$bic,
                model0_5$bic,
                model0_6$bic)) |>
    pivot_longer(
      cols = c(AIC, BIC),
      names_to = "Criterion",
      values_to = "Value")

  # line plot of AIC, BIC for different number of latent classes
  gg <-
    ggplot(model_fit, aes(x = Classes, y = Value, color = Criterion, group = Criterion)) +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    labs(
      x = "Number of Latent Classes",
      y = "Criterion Value") +
    scale_x_continuous(breaks = unique(model_fit$Classes)) + # ensure all class numbers are ticks
    theme_minimal() +
    theme(
      legend.position = "bottom") +
    scale_color_manual(values = c("AIC" = "darkblue", "BIC" = "darkred"))

  gg

  ggsave(plot = gg, path = "figures", filename = "nclass_plot_wave2.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")
}

# Capture the Class Definitions ---
# extract 'probs' (the definition of the classes) directly from output
# This object contains the exact probability matrices for every class
master_class_definitions <- model0_3$probs

save_data(master_class_definitions, filename = here::here("output_data/locked_class_defs.RData"))

# likelihood ratio test
poLCA.lrt(model0_3, model0_2)

if(exists("model0_4")) poLCA.lrt(model0_4, model0_3)
if(exists("model0_5")) poLCA.lrt(model0_5, model0_4)
if(exists("model0_6")) poLCA.lrt(model0_6, model0_5)
if(exists("model0_7")) poLCA.lrt(model0_7, model0_6)

lapply(model0_3$probs, round, 2)

# assign people to classes ---

data_null$posterior <- model0_3$posterior
data_null$predclass <- factor(model0_3$predclass)

save_data(data_null, filename = here::here("output_data/lca_no_covariates_wave2.RData"))

# ----------------
# pretty table
# ----------------

class_shares <- round(model0_3$P * 100, 1)

df_plot <- bind_rows(
  tidy_probs(model0_3$probs$vacc_eff, "Vaccine Efficacy", class_shares),
  tidy_probs(model0_3$probs$concerned, "Concerned", class_shares),
  tidy_probs(model0_3$probs$vacc_important, "Vaccine Importance", class_shares)
)

profiles_tab <-
  df_plot %>%
  group_by(Variable) %>%
  gt() %>%
  tab_header(
    title = "Latent Class Profile Probabilities") %>%
  fmt_number(columns = starts_with("Pr"), decimals = 3) %>%
  cols_label(
    `Pr(1)` = "Strongly Disagree",
    `Pr(2)` = "Tend to disagree",
    `Pr(4)` = "Don't know",
    `Pr(3)` = "Neither agree nor disagree",
    `Pr(5)` = "Tend to agree",
    `Pr(6)` = "Strongly Agree"
  ) %>%
  data_color(
    columns = starts_with("Pr"),
    palette = "Blues",
    domain = c(0, 1))

profiles_tab

gtsave(profiles_tab, filename = here::here("tables/profiles_tab_wave2.png"))

####################################################
# include covariates
####################################################

# check class separation ---

entropy_score <- calc_entropy(model0_3)  # 0.84 so not bad
print(paste("Entropy:", round(entropy_score, 3)))
# If this is < 0.90, consider one-step approach

###############################################
# bias-adjusted 3-step approach
# to predict class membership
# point estimate with no uncertainty

weights_df <- get_bch_weights(model0_3)

# Merge weights back to your original data
# We also keep the posterior probabilities for sanity checking
step3_data <- cbind(data_complete, weights_df)

# --- STEP 3: The Regression ---

## OPTION A: If your weights are all positive
# run a weighted multinomial regression.
# Note: must "expand" the dataset so each person appears 3 times (once per class)
# weighted by their BCH weight for that class.

# 1. Reshape to "Long" format
long_data <- step3_data %>%
  mutate(id = row_number()) %>%
  tidyr::pivot_longer(
    cols = starts_with("bch_weight_class"),
    names_to = "target_class_label",
    values_to = "bch_weight"
  ) %>%
  mutate(
    # Convert "bch_weight_class1" to just "1"
    target_class = as.factor(gsub("bch_weight_class", "", target_class_label))
  )

# 2. Run the Weighted Model
# We predict the 'target_class' using the weights
# Note: nnet::multinom allows weights
final_model <- multinom(
  target_class ~ Age + Gender + area_id,
  data = long_data,
  weights = bch_weight,
  trace = FALSE
)

summary(final_model)

## OPTION B: If have Negative Weights (Common Scenario)
# 'multinom' will error out.
# "Robust" fix is to truncate negative weights to a tiny positive number (e.g., 0.0001)
# introduces a tiny amount of bias but allows the model to run

long_data_robust <- long_data %>%
  mutate(bch_weight_robust = ifelse(bch_weight < 0, 0.00001, bch_weight))

final_model_robust <- multinom(
  target_class ~ Age + Gender + area_id,
  data = long_data_robust,
  weights = bch_weight_robust,
  trace = FALSE
)

print(final_model_robust)

# Verification:
# to check if the BCH adjustment is working:
#
# Look at the D matrix (inside the function).
# If the diagonal values are high (> 0.8), your classes are
# clean and BCH won't change much.
#
# If the diagonal is low (< 0.7), BCH weights will be large
# (and potentially negative), meaning the adjustment is working hard to fix the bias.

# --- brms instead of multinom ---

library(brms)

# 1. Clean the Weights for Stan
# Stan requires strictly positive weights.
# We replace negative weights with a tiny number (epsilon) and
# ensure the variable is numeric.
data_long_brms <- data_long %>%
  mutate(
    bch_weight_clean = ifelse(bch_weight < 0, 0.00001, bch_weight),
    target_class = as.factor(target_class),
    area_id = as.factor(area_id)
  )

# 2. Define the Formula
# syntax: outcome | weights(weight_column) ~ Fixed_Effects + Random_Effects
brms_formula <- bf(
  target_class | weights(bch_weight_clean) ~
    Age + Gender + social_grade + (1 | borough_name)
)

# 3. Run the Model
# family = categorical uses the softmax/multinomial link
fit_bch <- brm(
  formula = brms_formula,
  data = data_long_brms,
  family = categorical(link = "logit"),
  chains = 4,
  cores = 4,
  iter = 2000,
  # helps convergence with weighted data
  control = list(adapt_delta = 0.95)
)

# 4. View Results
summary(fit_bch)


#################################################
# 'classify-analyse' approach
# --- multinomial regression relative to baseline ---

# remove blank entries

data_3step <- data_null |>
  filter(marital_status != "blank") |>
         # ethnicity_grp != "Prefer not to say") |>
  droplevels() #

# missing house_tenure
form_3step <- "predclass ~ Age + Gender + social_grade + ethnicity_grp + marital_status + working_status + parent_guardian + children_in_household"

res_3step <- multinom(form_3step, data = data_3step)

print(broom::tidy(res_3step), n=1000)

###################################################
# single step with covariates

data_cov <- data_null |>
  filter(marital_status != "blank",
  ethnicity_grp != "Prefer not to say") |>
  droplevels() #

# formula
form_cov <- cbind(vacc_eff, concerned, vacc_important) ~
  Age + Gender + social_grade + ethnicity_collapsed + marital_status + working_status + parent_guardian18 + children_in_household
  # Age + Gender + social_grade + ethnicity_collapsed + marital_collapsed + working_status + parent_guardian + children_in_household

if (exists("master_class_definitions")) {
  #
  model_cov <- poLCA::poLCA(
    form_cov,
    data = data_cov,
    nclass = 3,
    verbose = FALSE,
    nrep = 10)
} else {
  # for fixed starting probs
  model_cov <- poLCA::poLCA(
    form_cov,
    data = data_cov,
    nclass = 3,
    probs.start = master_class_definitions,
    nrep = 1, # Only need 1 rep because we are giving it the "correct" answer to start with
    maxiter = 1000,
    verbose = FALSE
  )
}

print_poLCA_stars(model_cov)

data_cov$posterior <- model_cov$posterior
data_cov$predclass <- factor(model_cov$predclass)

save(data_cov, file = here::here("data/data_cov_single_step_poLCA.RData"))

# --- class table ---

# We use colMeans of the posterior because class probabilities vary per person now
class_shares <- round(colMeans(model_cov$posterior) * 100, 1)

# 2. Define Custom Names for the Classes (Order 1, 2, 3)
# class_names <- c("Believers", "Disengaged", "Skeptical")
class_names <- c("", "", "")

# 4. Extract Probabilities (Pass the 'class_names' vector here)
df_plot <- bind_rows(
  tidy_probs(model_cov$probs$vacc_eff, "Vaccine Efficacy", class_shares, class_names),
  tidy_probs(model_cov$probs$concerned, "Concerned", class_shares, class_names),
  tidy_probs(model_cov$probs$vacc_important, "Vaccine Importance", class_shares, class_names)
)

# 5. Create the GT Table
profiles_tab <-
  df_plot %>%
  group_by(Variable) %>%
  gt() %>%
  tab_header(
    title = "Latent Class Profiles"
  ) %>%
  fmt_number(columns = starts_with("Pr"), decimals = 3) %>%

  # Label the columns
  cols_label(
    `Pr(1)` = "Strongly Disagree",
    `Pr(2)` = "Tend to disagree",
    `Pr(3)` = "Don't know",
    `Pr(4)` = "Neither agree nor disagree",
    `Pr(5)` = "Tend to agree",
    `Pr(6)` = "Strongly Agree"
  ) %>%

  # Move 'Neither' before 'Don't Know'
  cols_move(
    columns = `Pr(4)`,
    after = `Pr(2)`
  ) %>%

  data_color(
    columns = starts_with("Pr"),
    palette = "Blues",
    domain = c(0, 1)
  )

profiles_tab


# --- binary logistic regression (vs everyone else) ---
# "classify-analyse" approach

# extract class membership from basic model
data_3step$predicted_class <- model0_3$predclass[data_null$marital_status != "blank"]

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
class2_prob <- model0_3$posterior[data_null$marital_status != "blank", 2]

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




##################################################

# dont eval
if (FALSE) {

  # --- average marginal effects (AME) ---

  ##TODO:

  ## classify-analyse approach

  # 1. Fit regression (Class ~ Demographics)
  # distinct_classes is hard-coded class assignment from Step 1
  model <- multinom(predicted_class ~ age + sex + income, data = data_3step)

  # 2. Calculate Average Marginal Effects
  # "variables" tells R which variable to vary.
  # "by" tells R to group the output by that variable.
  avg_predictions <- predictions(
    model,
    newdata = datagrid(age = c(20, 30, 40, 50, 60)), # Values want to test
    by = "age" # Average over everything else, but group by age
  )
  print(avg_predictions)

  ## Manual Way (Using poLCA directly) ##

  # Class Probabilities from poLCA parameters
  get_poLCA_prob <- function(model, newdata) {
    # 1. Get coefficients (matrix where cols = classes, rows = covariates)
    # Note: poLCA drops Class 1 coefs (they are 0), so we must add them back
    betas <- model$coeff
    betas <- cbind(0, betas) # Add Class 1 (Baseline = 0)

    # 2. Build the Model Matrix (handle intercept and factors automatically)
    # We use the formula from the model to ensure data matches
    X_mat <- model.matrix(model$formula, data = newdata)

    # 3. Calculate Log-Odds (Matrix Multiplication)
    logits <- X_mat %*% betas

    # 4. Convert to Probabilities (Softmax function)
    exp_logits <- exp(logits)
    probs <- exp_logits / rowSums(exp_logits)

    return(probs)
  }

  # HOW TO USE IT FOR MARGINAL EFFECTS ---

  # 1. Define the counterfactual scenario (e.g., Everyone is Age 30)
  # create a copy of your real data
  scenario_age_30 <- data_3step
  # but force everyone's age to be 30
  scenario_age_30$age <- 30

  # 2. Calculate probabilities for this scenario using the function above
  probs_30 <- get_poLCA_prob(lca_model, scenario_age_30)

  # 3. Average the probabilities (Marginalize)
  # This gives you the Average Probability of Class 2 if everyone was 30
  avg_prob_class2 <- mean(probs_30[, 2])

  print(paste("Average Probability of Class 2 at Age 30:", round(avg_prob_class2, 3)))


  #####################
  # original analysis #
  #####################

  #################################################
  # understand what type of person in each class

  # Individuals with the highest chance of being in a class
  #
  # the issue with this is that there are lots of individuals in these groups
  # and its not always clear what they have in common

  threshold <- 0.9999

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

  ######################################################
  # plots & tables

  # latex table
  gtsummary::tbl_regression(res_3step, exponentiate = TRUE) |>
    gtsummary::as_gt() |>
    gt::as_latex()

  # effect plots (averaged over non-focal covariates)
  plot(Effect(focal.predictors = "social_grade", mod = res_3step))
  plot(Effect(focal.predictors = "Gender", mod = res_3step))
  plot(Effect(focal.predictors = "Age", mod = res_3step))
  plot(Effect(focal.predictors = "ethnicity_grp", mod = res_3step))

  plot(allEffects(mod = res_3step), main = "")

  # predicted probabilities across age, social grades
  preds_cov <- ggeffects::ggpredict(res_3step, terms = c("Age [all]", "social_grade"))
  # preds_cov <- ggeffects::ggpredict(res_3step, terms = c("Age [all]", "Gender"))
  # preds_cov <- ggeffects::ggpredict(res_3step, terms = c("Age [all]", "ethnicity_grp"))

  # # ggeffects version
  # plot(preds_cov) +
  #   labs(title = "Predicted probabilities by social grade",
  #        y = "Predicted Probability", x = "Age")

  # within cluster line plot
  gg2 <-
    ggplot(preds_cov, aes(x = x, y = predicted, color = group, group = group)) +
    facet_grid(~response.level) +
    geom_line(linewidth = 1.6) +
    geom_point(size = 3) +
    ylim(0,1) +
    labs(
      x = "Age (years)",
      y = "Predicted Probability",
      color = "Social grade",
      linetype = "Social Grade") +
    theme_minimal()

  gg2

  ggsave(plot = gg2, path = "figures", filename = "pred_effect_3step_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")

  save(preds_cov, file = "output_data/lca_covariates_two_step.RData")


  ## marginal effect forest plot ---

  eff_list <- allEffects(mod = res_3step)

  eff_df <- map_dfr(eff_list, ~{

    # Extract the predictor's levels (e.g., "18-24", "25-34" for Age)
    predictor_levels <- .x$x[[1]]

    # Extract the predicted probabilities and CIs for all response levels
    # They are stored in matrices, so we convert them to data frames
    probs <- as.data.frame(.x$prob)
    lowers <- as.data.frame(.x$lower.prob)
    uppers <- as.data.frame(.x$upper.prob)

    # Combine them into one tidy data frame for this single predictor
    # The final data frame will have columns for predictor level, response level,
    # fit, lower, and upper
    data.frame(
      predictor_level = rep(predictor_levels, ncol(probs)),
      response_level = rep(colnames(probs), each = nrow(probs)),
      fit = unlist(probs),
      lower = unlist(lowers),
      upper = unlist(uppers)
    )

  }, .id = "predictor_name")


  # Create Comparison Categories
  # compare against the mean of each RESPONSE level separately
  eff_df <- eff_df |>
    group_by(response_level) |>
    mutate(
      mean_predicted_prob = mean(fit, na.rm = TRUE),
      significance = case_when(
        lower > mean_predicted_prob ~ "Significantly Above",
        upper < mean_predicted_prob ~ "Significantly Below",
        TRUE                        ~ "Overlaps Mean"
      )
    ) |>
    ungroup() |>
    mutate(response_level = case_when(
      response_level == "prob.X1" ~ "Skeptic",
      response_level == "prob.X2" ~ "Unsure",
      response_level == "prob.X3" ~ "Adherer",
    ))

  gg_eff_grid <-
    ggplot(eff_df, aes(x = predictor_level, y = fit, color = significance)) +
    geom_hline(aes(yintercept = mean_predicted_prob), linetype = "dashed", color = "grey20") +
    geom_point(size = 2.5) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, linewidth = 0.8) +
    coord_flip() +

    # Facet by both predictor AND response level for clarity
    facet_grid(
      predictor_name ~ response_level,
      scales = "free_y",
      space = "free_y"
      # labeller = "label_both"
    ) +

    scale_color_manual(values = c("Significantly Above" = "#0072B2",
                                  "Significantly Below" = "#D55E00",
                                  "Overlaps Mean" = "grey50")) +
    # labs(
    #   title = "Predicted Probabilities by Predictor and Response Level",
    #   subtitle = "Compared to the mean probability for each response level",
    #   y = "Predicted Probability (and 95% CI)",
    #   x = NULL,
    #   color = "Comparison to Mean"
    # ) +
    theme_bw() +
    ylab("") +
    theme(
      strip.text.y = element_text(angle = 0),
      legend.position = "none"
    )

  gg_eff_grid

  ggsave(plot = gg_eff_grid, path = "figures", filename = "pred_effect_grid_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")


  # stacked bar chart proportions
  gg3 <-
    ggplot(data_direct_sub, aes(x = Age, fill = as.factor(predclass))) +
    geom_bar(position = "fill") +
    scale_y_continuous(labels = scales::percent) +
    facet_grid(social_grade ~ Gender) +
    # facet_grid(~ social_grade + Gender) +
    # facet_grid(~ Gender) +
    labs(
      x = "Gender",
      y = "Percentage",
      fill = "Latent Class") +
    theme_minimal()

  gg3

  ggsave(plot = gg3, path = "figures", filename = "pred_effect_stackedbar_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")

  # bar chart
  gg4 <-
    ggplot(data_direct_sub, aes(x = Age, fill = as.factor(predclass))) +
    geom_bar(position = "dodge") +
    scale_y_continuous() +
    facet_grid(social_grade ~ Gender) +
    # facet_grid(~ Gender) +
    labs(
      x = "Gender",
      y = "Percentage",
      fill = "Latent Class") +
    theme_minimal()

  gg4

  ggsave(plot = gg4, path = "figures", filename = "pred_effect_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")

  # within cluster line plot

  # on class membership point
  preds_full <-
    data_direct_sub |>
    group_by(predclass, Age, social_grade) |>
    summarise(counts = n()) |>
    ungroup() |>
    group_by(Age, social_grade) |>
    mutate(predicted = counts/sum(counts),
           social_grade = factor(social_grade, levels = c("low", "high")))  # match colours

  gg6 <-
    ggplot(data_direct_sub,
           aes(x = Age, y = predicted, color = social_grade, group = social_grade)) +
    facet_grid(~ predclass) +
    geom_line(linewidth = 1.6) +
    geom_point(size = 3) +
    ylim(0,1) +
    labs(
      x = "Age (years)",
      y = "Predicted Probability",
      color = "Social grade",
      linetype = "Social Grade") +
    theme_minimal()

  gg6

  # using posterior probabilities
  preds_full <-
    data_direct_sub |>
    cbind(data_full$posterior) |>  # unnested column
    reshape2::melt(measure.vars = c("1","2","3")) |>
    group_by(variable, Age, social_grade) |>
    summarise(counts = sum(value)) |>
    ungroup() |>
    group_by(Age, social_grade) |>
    mutate(predicted = counts/sum(counts),
           social_grade = factor(social_grade, levels = c("low", "high")))  # match colours

  gg5 <-
    ggplot(data_direct_sub,
           aes(x = Age, y = predicted, color = social_grade, group = social_grade)) +
    facet_grid(~ variable) +
    geom_line(linewidth = 1.6) +
    geom_point(size = 3) +
    ylim(0,1) +
    labs(
      x = "Age (years)",
      y = "Predicted Probability",
      color = "Social grade",
      linetype = "Social Grade") +
    theme_minimal()

  gg5

  ggsave(plot = gg5, path = "figures", filename = "pred_effect_single_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")


  #######################
  # effect margins plots

  library(effects)
  library(margins)

  ##TODO:

  # m_effects <- margins::margins(model = model_direct_sub)
  m_effects <- effects::allEffects(mod = model_direct_recoded)

  summary(m_effects)

  plot(m_effects)



  ##TODO: ethnicity plots


  # ternary plot

  library(ggtern)

  ggdata <- as_tibble(data_direct_sub$posterior, .name_repair = "unique")

  tern_plot <-
    ggtern(data = ggdata, aes(...1, ...2, ...3)) +
    geom_mask() +
    geom_point(fill="blue", shape = 21, size = 8, alpha = 0.05) +
    theme_bw() +
    theme_showarrows() +
    theme_clockwise()

  ggsave(plot = tern_plot, path = "figures", filename = "tern_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")
}
