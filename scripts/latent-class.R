# latent class analysis with vaccine survey data

# brms mixture()? https://arxiv.org/pdf/1905.09501

library(poLCA)
library(dplyr)
library(nnet)
library(ggplot2)
library(effects)
library(tidyr)
library(poLCAExtra)

load("~/Ysabella/Vaccination data analysis/data_clean.RData")

# model formula (all variables must be factors or integers)
form0 <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ 1

data_complete <- na.omit(data[, c("vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff", "concerned", "Age", "Gender")])  #, "social_grade")])

# fit different number of classes
model0_1 <- poLCA(form0, data = data_complete, nclass = 1, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_2 <- poLCA(form0, data = data_complete, nclass = 2, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_3 <- poLCA(form0, data = data_complete, nclass = 3, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_4 <- poLCA(form0, data = data_complete, nclass = 4, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_5 <- poLCA(form0, data = data_complete, nclass = 5, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_6 <- poLCA(form0, data = data_complete, nclass = 6, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_7 <- poLCA(form0, data = data_complete, nclass = 7, maxiter = 10000, graphs = TRUE, nrep = 10)

# how many classes?

model_fit <- data.frame(
  Classes = c(1, 2, 3, 4, 5, 6),
  AIC     = c(model0_1$aic, model0_2$aic, model0_3$aic, model0_4$aic, model0_5$aic, model0_6$aic),
  BIC     = c(model0_1$aic, model0_2$bic, model0_3$bic, model0_4$bic, model0_5$bic, model0_6$bic)) |>
  pivot_longer(
    cols = c(AIC, BIC),
    names_to = "Criterion",
    values_to = "Value")

gg <-
  ggplot(model_fit, aes(x = Classes, y = Value, color = Criterion, group = Criterion)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  labs(
    # title = "Model Fit Statistics by Number of Latent Classes",
    x = "Number of Latent Classes",
    y = "Criterion Value"
  ) +
  scale_x_continuous(breaks = unique(model_fit$Classes)) + # Ensure all class numbers are ticks
  theme_minimal() + # A clean theme
  theme(
    # plot.title = element_text(hjust = 0.5, face = "bold"), # Center and bold title
    legend.position = "bottom" # Move legend to the bottom
  ) +
  scale_color_manual(values = c("AIC" = "darkblue", "BIC" = "darkred")) # Custom colors
gg

ggsave(plot = gg, path = "figures", filename = "nclass_plot.png",
       width = 8, height = 6, units = "in", dpi = 320, bg = "white")


# likelihood ratio test
poLCA.lrt(model0_3, model0_2)
poLCA.lrt(model0_4, model0_3)
poLCA.lrt(model0_5, model0_4)
poLCA.lrt(model0_6, model0_5)
poLCA.lrt(model0_7, model0_6)

model0_3$probs

# assign people to classes
data_complete$posterior <- model0_3$posterior
data_complete$predclass <- model0_3$predclass

# Individual with the Highest Chance of Being in the Class" (Actual Exemplars)

strongly_in_class1_indices <- which(data_complete$posterior[, 1] > 0.9999)
exemplar_1 <- data_complete[strongly_in_class1_indices, ]

strongly_in_class2_indices <- which(data_complete$posterior[, 2] > 0.9999)
exemplar_2 <- data_complete[strongly_in_class2_indices, ]

strongly_in_class3_indices <- which(data_complete$posterior[, 3] > 0.9999)
exemplar_3 <- data_complete[strongly_in_class3_indices, ]

# simple most frequent profile without probabilities
data_by_class <- split(x = data_complete, f = data_complete$predclass)

most_frequent_row <- lapply(
  data_by_class, FUN = function(x) {x %>%
      group_by(across(everything())) %>%
      summarise(count = n(), .groups = 'drop') %>%
      arrange(desc(count)) %>%
      slice_head(n = 1)
  })

###################
# three-step approach to predict class membership
data_complete$predclass <- factor(data_complete$predclass)

res_2step <- multinom(predclass ~ Age + Gender + social_grade, data = data_complete)
summary(res_2step)

# effect plots (averaged over covariates)
plot(Effect(focal.predictors = "social_grade", mod = res_2step))
plot(Effect(focal.predictors = "Gender", mod = res_2step))
plot(Effect(focal.predictors = "Age", mod = res_2step))

# Predicted probabilities across social grades
preds <- ggeffects::ggpredict(res_2step, terms = c("Age [all]", "social_grade"))

# ggeffects
plot(preds) +
  labs(title = "Predicted probabilities by social grade",
       y = "Predicted Probability", x = "Social Grade")

ggplot(preds, aes(x = x, y = predicted, color = group, group = group)) +
  facet_grid(~response.level) +
  geom_line(size = 1.6) +
  geom_point(size = 3) +
  labs(
    title = "Predicted Probabilities by Age and Social Grade",
    x = "Age",
    y = "Predicted Probability",
    color = "Class",
    linetype = "Social Grade"
  ) +
  theme_minimal()

###################
## include covariates directly in latent class model

form1 <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ Age + Gender + social_grade

model1_3 <- poLCA(form1, data = data_complete, nclass = 3, maxiter = 10000, graphs = TRUE)
summary(model1_3)

data_complete$predclass <- model1_3$predclass

ggplot(data_complete, aes(x = Age, fill = as.factor(predclass))) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  facet_grid(~ Gender) +
  labs(
    title = "Gender Distribution by Latent Class, Faceted by Age Group",
    x = "Gender",
    y = "Percentage",
    fill = "Latent Class"
  ) +
  theme_minimal()

ggplot(data_complete, aes(x = Age, fill = as.factor(predclass))) +
  geom_bar(position = "dodge") +
  scale_y_continuous() +
  facet_grid(~ Gender) +
  labs(
    title = "Gender Distribution by Latent Class, Faceted by Age Group",
    x = "Gender",
    y = "Percentage",
    fill = "Latent Class"
  ) +
  theme_minimal()

# # optimal number of classes
#
# models <- list()
# BICs <- c()
# for (k in 2:5) {
#   m <- poLCA(f, data = survey_data, nclass = k, maxiter = 1000, verbose = FALSE)
#   models[[k]] <- m
#   BICs[k] <- m$bic
# }
# plot(2:5, BICs[2:5], type="b", xlab="Number of Classes", ylab="BIC")

