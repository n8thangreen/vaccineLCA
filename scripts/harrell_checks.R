# Harrell checks
# see
# https://chatgpt.com/c/6841b55e-5b84-800e-a0b1-21cec2ce4b68


library(poLCA)
library(dplyr)
library(ggplot2)
library(tidyr)
library(poLCAExtra)


load("~/Ysabella/Vaccination data analysis/data_clean.RData")

form0 <- cbind(vacc_last_yr, vacc_next_yr, mmr_doses, vacc_eff, concerned) ~ 1

data_complete <- na.omit(data[, c("vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff",
                                  "concerned", "Age", "Gender", "social_grade")])
data0 <- data_complete

# fit different number of classes
model0_2 <- poLCA(form0, data = data0, nclass = 2, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_3 <- poLCA(form0, data = data0, nclass = 3, maxiter = 10000, graphs = TRUE, nrep = 10)
model0_4 <- poLCA(form0, data = data0, nclass = 4, maxiter = 10000, graphs = TRUE, nrep = 10)

####################
## Check Posterior Membership Probabilities (Compactness)

apply(model0_2$posterior, 1, max) |>
  hist(breaks = 100)

apply(model0_3$posterior, 1, max) |>
  hist(breaks = 100)

mean(apply(model0_2$posterior, 1, max) > 0.8)
mean(apply(model0_3$posterior, 1, max) > 0.8)
mean(apply(model0_4$posterior, 1, max) > 0.8)

################
## Check Cluster Compactness

library(FactoMineR)
library(entropy)

entropy_per_obs <- apply(model0_2$posterior, 1, entropy::entropy.empirical, unit = "log2")
summary(entropy_per_obs)

entropy_per_obs <- apply(model0_3$posterior, 1, entropy::entropy.empirical, unit = "log2")
summary(entropy_per_obs)

entropy_per_obs <- apply(model0_4$posterior, 1, entropy::entropy.empirical, unit = "log2")
summary(entropy_per_obs)

## Predictive Validation: Compare Clusters to Raw Predictors

data0$assigned_class <- apply(model0_3$posterior, 1, which.max)
data0$social_binary <- as.numeric(as.factor(data0$social_grade)) - 1

fit1 <- glm(social_binary ~ factor(assigned_class), data = data0, family = binomial())
fit2 <- glm(social_binary ~ vacc_last_yr + vacc_next_yr + mmr_doses + vacc_eff, data = data0, family = binomial())

# Compare AICs or use likelihood ratio test
AIC(fit1, fit2)
anova(fit1, fit2, test = "LRT")

##################
## Stability Check via Bootstrapping

library(boot)

n_boot <- 1000
n <- nrow(data0)
k <- 3

##TOD: why so many NAs?

assigned_classes <- matrix(NA, nrow = n, ncol = n_boot)
co_cluster_matrix <- matrix(0, n, n)

set.seed(2025)

#
for (b in 1:n_boot) {
  idx <- sample(1:n, replace = TRUE)
  boot_data <- data0[idx, ]

  model <- try(
    poLCA(form0, data = boot_data, nclass = k, maxiter = 1000, verbose = FALSE),
    silent = TRUE)

  if (inherits(model, "try-error")) next

  boot_pred <- model$predclass
  id_map <- idx

  # map back to original sample
  for (i in seq_along(id_map)) {
    orig_id <- id_map[i]
    assigned_classes[orig_id, b] <- boot_pred[i]
  }
}

# re-entry frequencies
# Fit reference model once to get original assignments
ref_model <- poLCA(form0, data = data0, nclass = k, maxiter = 1000)
original_class <- ref_model$predclass

reentry_rate <- numeric(length = n)

#
for (i in 1:n) {
  non_missing <- which(!is.na(assigned_classes[i, ]))
  reentry_rate[i] <- mean(assigned_classes[i, non_missing] == original_class[i])
}

hist(x = reentry_rate, main = "Subject Re-Entry Consistency",
     xlab = "Proportion Same Cluster Across Bootstraps")

# co-clustering
for (b in 1:n_boot) {
  cl <- assigned_classes[, b]
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      if (!is.na(cl[i]) && !is.na(cl[j]) && cl[i] == cl[j]) {
        co_cluster_matrix[i, j] <- co_cluster_matrix[i, j] + 1
        co_cluster_matrix[j, i] <- co_cluster_matrix[j, i] + 1
      }
    }
  }
}

co_cluster_freq <- co_cluster_matrix / n_boot

library(pheatmap)

pheatmap(co_cluster_freq, main = "Co-Clustering Frequencies")






