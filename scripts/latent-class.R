# latent class analysis

library(poLCA)
library(dplyr)
library(nnet)

load("~/Ysabella/Vaccination data analysis/data_clean.RData")

# model formula (all variables must be factors or integers)
form <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ 1

# fit a 3-class model
model_3 <- poLCA(form, data = data, nclass = 3, maxiter = 1000, graphs = TRUE)
summary(model_3)

# response profiles
for (i in names(lcmodel$probs)) {
  print(i)
  print(round(lcmodel$probs[[i]], 2))
}

# assign people to classes
data$posterior <- model_3$posterior
data$predclass <- model_3$predclass


# Summary stats per class

data %>%
  group_by(predclass) %>%
  summarise(
    mean_age = mean(age, na.rm = TRUE),
    prop_female = mean(gender == "Female", na.rm = TRUE),
    prop_white = mean(ethnicity == "White", na.rm = TRUE)
  )

# three-step approach to predict class membership
data$predclass <- factor(data$predclass)

model <- multinom(predclass ~ age + gender + education, data = data)
summary(model)

# include covariates in Model
form2 <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ house_tenure

model_32 <- poLCA(form2, data = data, nclass = 3, maxiter = 1000, graphs = TRUE)
summary(model_32)

# optimal number of classes

models <- list()
BICs <- c()
for (k in 2:5) {
  m <- poLCA(f, data = survey_data, nclass = k, maxiter = 1000, verbose = FALSE)
  models[[k]] <- m
  BICs[k] <- m$bic
}
plot(2:5, BICs[2:5], type="b", xlab="Number of Classes", ylab="BIC")

