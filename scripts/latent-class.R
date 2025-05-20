# latent class analysis with vaccine survey data

library(poLCA)
library(dplyr)
library(nnet)
library(ggplot2)
library(effects)

load("~/Ysabella/Vaccination data analysis/data_clean.RData")

# model formula (all variables must be factors or integers)
form0 <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ 1

data_complete <- na.omit(data[, c("vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff", "concerned", "Age", "Gender", "social_grade")])

# fit a 3-class model
model0_3 <- poLCA(form0, data = data_complete, nclass = 3, maxiter = 10000, graphs = TRUE)
summary(model0_3)

# response profiles
for (i in names(model0_3$probs)) {
  print(i)
  print(round(model0_3$probs[[i]], 2))
}

# assign people to classes
data_complete$posterior <- model0_3$posterior
data_complete$predclass <- model0_3$predclass

##TODO:
# # Summary stats per class
# data_complete %>%
#   group_by(predclass) %>%
#   summarise(
#     mean_age = mean(age, na.rm = TRUE),
#     prop_female = mean(gender == "Female", na.rm = TRUE),
#     prop_white = mean(ethnicity == "White", na.rm = TRUE)
#   )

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

