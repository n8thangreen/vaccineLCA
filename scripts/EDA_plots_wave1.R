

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
# include covariates
#####################

data_cov <- data_null

#####################################
# three-step approach
# to predict class membership
# point estimate with no uncertainty

data_cov$predclass <- factor(data_cov$predclass)

# form_2step <- "predclass ~ Age + Gender + social_grade + ethnicity_grp + marital_status"

# use simplified merge data groups
# otherwise strong separation

form_2step <- "predclass ~ Age_Group_Binary + Gender + social_grade + ethnicity_grp + marital_status +
                           house_tenure_grouped + working_status_grouped + parent_guardian18 + children_in_household"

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
plot(Effect(focal.predictors = "Age_Group_Binary", mod = res_2step))
plot(Effect(focal.predictors = "ethnicity_grp", mod = res_2step))

plot(allEffects(mod = res_2step), main = "")

# predicted probabilities across age, social grades
preds_cov <- ggeffects::ggpredict(res_2step, terms = c("Age_Group_Binary [all]", "social_grade"))
# preds_cov <- ggeffects::ggpredict(res_2step, terms = c("Age_Group_Binary [all]", "Gender"))
# preds_cov <- ggeffects::ggpredict(res_2step, terms = c("Age_Group_Binary [all]", "ethnicity_grp"))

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

ggsave(plot = gg2, path = "figures", filename = "pred_effect_2step_plot_wave1.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")

save(preds_cov, file = "output_data/lca_covariates_two_step_wave1.RData")

# --------------------------------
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

ggsave(plot = gg_eff_grid, path = "figures", filename = "pred_effect_grid_plot_wave1.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")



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

ggsave(plot = gg3, path = "figures", filename = "pred_effect_stackedbar_plot_wave1.png",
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

ggsave(plot = gg4, path = "figures", filename = "pred_effect_plot_wave1.png",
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

ggsave(plot = gg5, path = "figures", filename = "pred_effect_single_plot_wave1.png",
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

ggsave(plot = tern_plot, path = "figures", filename = "tern_plot_wave1.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")


