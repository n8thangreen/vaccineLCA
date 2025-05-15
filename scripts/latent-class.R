# latent class analysis

library(poLCA)

load(data)

# Define the model formula (all variables must be factors or integers)

f <- cbind(vaccine_effective, last_vaccine, side_effect_concern) ~ age + sex

# Fit a 3-class model

model_3 <- poLCA(f, data = survey_data, nclass = 3, maxiter = 1000, graphs = TRUE)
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


### latent class regression mixture model

library(mclust)
