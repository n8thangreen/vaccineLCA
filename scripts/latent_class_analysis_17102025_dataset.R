# latent class analysis with vaccine survey data
# using the (second) october data set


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
# saved_start_probs_0 <- model0_3$probs.start
# saved_start_probs_cov <- model_cov$probs.start
# save(saved_start_probs_0, saved_start_probs_cov, file = here::here("data/saved_start_probs"))
# load(here::here("data/saved_start_probs"))

load(here::here("../data_clean_wave2.RData"))

# model formula (all variables must be factors or integers)
# no covariates
form_null <- cbind(vacc_eff, concerned, vacc_important) ~ 1

data0 <- data[, c(
  # manifest variables
  "vacc_eff", "concerned", "vacc_important",
  # covariates
  "Age", "Gender", "social_grade", "ethnicity_grp", "marital_status",
  "working_status", "parent_guardian", "children_in_household")]

# define consistent factor level order
new_order <- c(
  "Strongly disagree",
  "Tend to disagree",
  "Don't know",
  "Neither agree nor disagree",
  "Tend to agree",
  "Strongly agree")

data0 <- data0 |>
  mutate(concerned = fct_relevel(concerned, new_order),
         vacc_important = fct_relevel(vacc_important, new_order),
         vacc_eff = fct_relevel(vacc_eff, new_order))

# check NAs
sapply(data0, FUN = \(x) table(is.na(x)))

#
data_complete <- na.omit(data[, c(
  "vacc_eff", "concerned", "vacc_important",
  "Age", "Gender", "social_grade", "ethnicity_grp", "marital_status",
  "working_status", "parent_guardian", "children_in_household")])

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

  ggsave(plot = gg, path = "figures", filename = "nclass_plot_17102025.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")
}

# Capture the Class Definitions ---
# extract 'probs' (the definition of the classes) directly from output
# This object contains the exact probability matrices for every class
master_class_definitions <- model0_3$probs

save(master_class_definitions, file = "output_data/locked_class_defs.RData")


# likelihood ratio test
poLCA.lrt(model0_3, model0_2)

if(exists("model0_4")) poLCA.lrt(model0_4, model0_3)
if(exists("model0_5")) poLCA.lrt(model0_5, model0_4)
if(exists("model0_6")) poLCA.lrt(model0_6, model0_5)
if(exists("model0_7")) poLCA.lrt(model0_7, model0_6)

lapply(model0_3$probs, round, 2)

# assign people to classes
data_null$posterior <- model0_3$posterior
data_null$predclass <- model0_3$predclass

save(data_null, file = "output_data/lca_no_covariates_17102025.RData")

# ----------------
# pretty table ---

class_shares <- round(model0_3$P * 100, 1)

tidy_probs <- function(mat, var_name, shares) {
  as.data.frame(mat) %>%
    mutate(
      # Creates a label like "Class 1 (35.2%)"
      Class = paste0("Class ", row_number(), " (", shares[row_number()], "%)"),
      Variable = var_name
    ) %>%
    select(Variable, Class, everything())
}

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

gtsave(profiles_tab, filename = "tables/profiles_tab_17102025.png")


###############################################
# bias-adjusted 3-Step approach

# check class separation ---

#
calc_entropy <- function(model) {
  p <- model$posterior
  # Avoid log(0)
  entropy <- -sum(p * log(p + 1e-10))
  # Normalized entropy
  return(1 - (entropy / (nrow(p) * log(ncol(p)))))
}

entropy_score <- calc_entropy(model0_3)  # 0.84 so not bad
print(paste("Entropy:", round(entropy_score, 3)))
# If this is < 0.90, consider one-step approach


# --- multinomial regression relative to baseline ---

# helper function to print poLCA regression results with stars
print_poLCA_stars <- function(model) {
  # 1. Get coefficients and standard errors
  # poLCA drops Class 1 (reference), so Col 1 = Class 2, Col 2 = Class 3, etc.
  coeffs <- model$coeff
  se <- model$coeff.se

  for(i in 1:ncol(coeffs)) {

    # Calculate the Class Label (Column 1 is actually Class 2, etc.)
    class_num <- i + 1

    # Calculate t-values and p-values
    t_val <- coeffs[, i] / se[, i]
    p_val <- 2 * (1 - pnorm(abs(t_val)))

    # Create Significance Stars
    stars <- ifelse(p_val < 0.001, "***",
                    ifelse(p_val < 0.01, "**",
                           ifelse(p_val < 0.05, "*",
                                  ifelse(p_val < 0.1, ".", ""))))

    # clean dataframe
    results <- data.frame(
      Estimate = round(coeffs[, i], 3),
      Std.Error = round(se[, i], 3),
      t_value = round(t_val, 3),
      p_value = round(p_val, 4),
      Signif = stars
    )

    # Print Header and Table
    cat(paste0("\n=========================================\n"))
    cat(paste0("   Class ", class_num, " vs Reference (Class 1) \n"))
    cat(paste0("=========================================\n"))
    print(results)
  }
}


# deal with separation by collapsing groups
data_3step <- data0 |>
  filter(marital_status != "blank") |>
         # ethnicity_grp != "Prefer not to say") |>
  mutate(
    marital_status =
      fct_collapse(marital_status,
                   "Separated/ Divorced" = c("Separated/ Divorced", "Widowed")),
    ethnicity_grp =
      fct_collapse(ethnicity_grp,
                   "Mixed" = c("Mixed", "Other"))
  ) |>
  droplevels() #

# formula
form_cov <- cbind(vacc_eff, concerned, vacc_important) ~
  Age + Gender + social_grade + ethnicity_grp + marital_status + working_status + parent_guardian + children_in_household

# model_cov <- poLCA(
#   form_cov,
#   data = data_3step,
#   nclass = 3,
#   verbose = FALSE,
#   nrep = 10) #probs.start = saved_start_probs_cov

# for fixed starting probs
model_cov <- poLCA(
  form_cov,
  data = data_3step,
  nclass = 3,
  probs.start = master_class_definitions,
  nrep = 1, # Only need 1 rep because we are giving it the "correct" answer to start with
  maxiter = 1000,
  verbose = FALSE
)

print_poLCA_stars(model_cov)

# --- class table ---

# We use colMeans of the posterior because class probabilities vary per person now
class_shares <- round(colMeans(model_cov$posterior) * 100, 1)

# 2. Define Custom Names for the Classes (Order 1, 2, 3)
# class_names <- c("Believers", "Disengaged", "Skeptical")
class_names <- c("", "", "")

# 3. Update Helper Function to include Name AND Size
tidy_probs <- function(mat, var_name, shares, names) {
  as.data.frame(mat) %>%
    mutate(
      # Creates label like: "Class 1: Believers (39.4%)"
      Class = paste0("Class ", row_number(), ": ", names[row_number()], " (", shares[row_number()], "%)"),
      Variable = var_name
    ) %>%
    select(Variable, Class, everything())
}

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

# dont eval
if (FALSE) {

  # average marginal effects (AME) ---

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

  #####################
  # include covariates
  #####################

  data_cov <- data_null

  #####################################
  # three-step approach
  # to predict class membership
  # point estimate with no uncertainty

  data_cov$predclass <- factor(data_cov$predclass)

  # form_2step <- "predclass ~ Age + Gender + social_grade + ethnicity_grp + marital_status"
  form_2step <- "predclass ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

  ## simplify merge data groups

  # otherwise strong separation

  data_recoded <- data_cov |>
    mutate(
      house_tenure = case_when(
        house_tenure %in% c("Own outright", "Own with a mortgage", "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)") ~ "Owns",
        house_tenure %in% c("Rent from a private landlord", "Rent from my local authority", "Rent from a housing association") ~ "Rents",
        house_tenure %in% c("Neither I live with my parents, family or friends but pay some rent to them", "Neither I live rent-free with my parents, family or friends") ~ "Friends / family",
        TRUE ~ as.character(house_tenure) # keep all other levels as they are
      ),

      Age = case_when(
        Age %in% c("18-24", "25-34", "35-44") ~ "under 45",
        Age %in% c("45-54", "55+") ~ "45+",
        TRUE ~ as.character(Age)
      ),

      working_status = case_when(
        working_status %in% c("Working full time", "Working part time") ~ "Working",
        TRUE ~ as.character(working_status)
      ),

      parent_guardian = case_when(
        parent_guardian %in% c("4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years") ~ "18 and under",
        # parent_guardian %in% c("4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years") ~ "over 18",
        TRUE ~ as.character(parent_guardian)
      )
    )

  # res_2step <- multinom(form_2step, data = data_cov)
  res_2step <- multinom(form_2step, data = data_recoded)

  summary(res_2step)  # coefficients

  # latex table
  gtsummary::tbl_regression(res_2step, exponentiate = TRUE) |>
    gtsummary::as_gt() |>
    gt::as_latex()

  # effect plots (averaged over non-focal covariates)
  plot(Effect(focal.predictors = "social_grade", mod = res_2step))
  plot(Effect(focal.predictors = "Gender", mod = res_2step))
  plot(Effect(focal.predictors = "Age", mod = res_2step))
  plot(Effect(focal.predictors = "ethnicity_grp", mod = res_2step))

  plot(allEffects(mod = res_2step), main = "")

  # predicted probabilities across age, social grades
  preds_cov <- ggeffects::ggpredict(res_2step, terms = c("Age [all]", "social_grade"))
  # preds_cov <- ggeffects::ggpredict(res_2step, terms = c("Age [all]", "Gender"))
  # preds_cov <- ggeffects::ggpredict(res_2step, terms = c("Age [all]", "ethnicity_grp"))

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

  ggsave(plot = gg2, path = "figures", filename = "pred_effect_2step_plot.png",
         width = 8, height = 6, units = "in", dpi = 320, bg = "white")

  save(preds_cov, file = "output_data/lca_covariates_two_step.RData")


  ## marginal effect forest plot ---

  eff_list <- allEffects(mod = res_2step)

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


  #######################################################
  ## include covariates _directly_ in latent class model

  data_direct_sub <- data_complete

  # form_cov <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ Age + Gender + social_grade + ethnicity_grp
  form_cov <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~
    # Age + Gender + social_grade + marital_status + working_status + parent_guardian + children_in_household
    # Age + Gender + social_grade + ethnicity_grp + marital_status + working_status + parent_guardian + children_in_household
    Age + Gender + social_grade + marital_status + parent_guardian + children_in_household

  model_direct_sub <- poLCA(form_cov, data = data_direct_sub, nclass = 3, maxiter = 10000, graphs = TRUE)
  summary(model_direct_sub)

  data_direct_sub$predclass <- model_direct_sub$predclass
  data_direct_sub$posterior <- model_direct_sub$posterior

  # regression coefficients
  model_direct_sub$coeff

  save(data_direct_sub, model_direct_sub, file = "output_data/lca_covariates_direct_subformula.RData")


  ## simplify merge groups ##

  # otherwise strong separation

  data_direct_recoded <- data_complete |>
    mutate(
      house_tenure = case_when(
        house_tenure %in% c("Own outright", "Own with a mortgage", "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)") ~ "Owns",
        house_tenure %in% c("Rent from a private landlord", "Rent from my local authority", "Rent from a housing association") ~ "Rents",
        TRUE ~ as.character(house_tenure) # keep all other levels as they are
      ),

      Age = case_when(
        Age %in% c("18-24", "25-34", "35-44") ~ "under 45",  ##TODO: would this be better as 3 groups, or <55 as a group
        Age %in% c("45-54", "55+") ~ "45+",
        TRUE ~ as.character(Age)
      ),

      working_status = case_when(
        working_status %in% c("Working full time", "Working part time") ~ "Working",
        TRUE ~ as.character(working_status)
      ),

      parent_guardian = case_when(
        parent_guardian %in% c("4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years") ~ "18 and under",
        TRUE ~ as.character(parent_guardian)
      )
    )

  # form_cov <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ Age + Gender + social_grade + ethnicity_grp
  form_cov <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~
    # Age + Gender + social_grade + marital_status + house_tenure + working_status + parent_guardian + children_in_household
    # Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household
    Age + Gender + social_grade + marital_status + parent_guardian + children_in_household

  model_direct_recoded <- poLCA(form_cov, data = data_direct_recoded, nclass = 3, maxiter = 10000, graphs = TRUE)
  model_direct_recoded

  data_direct_recoded$predclass <- model_direct_recoded$predclass
  data_direct_recoded$posterior <- model_direct_recoded$posterior

  # regression coefficients
  model_direct_recoded$coeff

  save(data_direct_recoded, model_direct_recoded, file = "output_data/lca_covariates_direct_recoded.RData")

  ########
  # plots
  ########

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
