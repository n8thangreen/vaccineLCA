# latent class analysis

library(poLCA)

load("~/Ysabella/Vaccination data analysis/data_clean.RData")

# model formula (all variables must be factors or integers)
form <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ house_tenure

# fit a 3-class model
model_3 <- poLCA(form, data = data, nclass = 3, maxiter = 1000, graphs = TRUE)
summary(model_3)

# optimal number of classes

models <- list()
BICs <- c()
for (k in 2:5) {
  m <- poLCA(f, data = survey_data, nclass = k, maxiter = 1000, verbose = FALSE)
  models[[k]] <- m
  BICs[k] <- m$bic
}
plot(2:5, BICs[2:5], type="b", xlab="Number of Classes", ylab="BIC")

