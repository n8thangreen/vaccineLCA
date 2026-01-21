# latent class analysis with wave 1 data set
# and only 3 manifest variable matching wave 2 data set



# ==============================================================================
# HARMONISED LATENT CLASS ANALYSIS (YEAR 1 DATA)
# ==============================================================================
# This script applies the methodology from the Oct 2025 (Year 2) analysis
# to the Year 1 dataset.
#
# Changes from original:
# 1. Manifest variables reduced to 3 (Attitude only)
# 2. Covariates grouped to match Year 2 sparsity handling
# 3. House Tenure removed (missing in Year 2)
# 4. Uses "Fixed Parameter" approach for covariate analysis

library(poLCA)
library(dplyr)
library(nnet)
library(ggplot2)
library(effects)
library(tidyr)
library(poLCAExtra)
library(purrr)
library(forcats)
library(gt)

# 1. LOAD DATA -----------------------------------------------------------------
# Ensure this points to your Year 1 clean data
load("data/data_clean.RData")

# 2. DATA PREPARATION ----------------------------------------------------------

# Define the exact factor order used in Year 2
new_order <- c(
  "Strongly disagree",
  "Tend to disagree",
  "Don't know",
  "Neither agree nor disagree",
  "Tend to agree",
  "Strongly agree"
)

# Select relevant columns and apply harmonisation logic
data_harmonised <- data |>
  select(
    # Manifest Variables (The 3 shared attitudes)
    vacc_eff, concerned, vacc_important,
    # Covariates (Shared demographics)
    Age, Gender, social_grade, ethnicity_grp, marital_status,
    working_status, parent_guardian, children_in_household
    # NOTE: 'house_tenure' is excluded as it is missing in Year 2
  ) |>

  # A. FORCE FACTOR LEVELS (Crucial for comparison)
  mutate(
    vacc_eff = factor(vacc_eff, levels = new_order),
    concerned = factor(concerned, levels = new_order),
    vacc_important = factor(vacc_important, levels = new_order)
  ) |>

  # B. APPLY COVARIATE GROUPING (Matching Year 2 logic)
  mutate(
    # Collapse Marital Status
    marital_status = fct_collapse(marital_status,
                                  "Separated/ Divorced" = c("Separated/ Divorced", "Widowed")),

    # Collapse Ethnicity
    ethnicity_grp = fct_collapse(ethnicity_grp,
                                 "Mixed" = c("Mixed", "Other")),

    # Collapse Working Status (Full/Part time -> "Working")
    working_status_grouped = case_when(
      working_status %in% c("Working full time", "Working part time") ~ "Working",
      TRUE ~ as.character(working_status)
    ),

    # Collapse Parent Age (All under 18 -> "18 and under")
    parent_guardian_grouped = case_when(
      parent_guardian %in% c("4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years") ~ "18 and under",
      TRUE ~ as.character(parent_guardian)
    ),

    # Recode Age (Optional: matches Year 2 'Age45' logic if needed, keeping standard 5 bands for now)
    Age_grouped = case_when(
      Age %in% c("18-24", "25-34", "35-44") ~ "under 45",
      Age %in% c("45-54", "55+") ~ "45+",
      TRUE ~ as.character(Age)
    )
  ) |>

  # Remove rows with NAs in the specific columns we use
  na.omit()


# 3. STEP 1: DEFINE THE CLASSES (MEASUREMENT MODEL) ----------------------------
# We fit the model using ONLY the manifest variables first.

form_null <- cbind(vacc_eff, concerned, vacc_important) ~ 1

set.seed(123) # For reproducibility
model_base <- poLCA(form_null, data = data_harmonised, nclass = 3, maxiter = 10000, nrep = 10, graphs = TRUE)

# Save the class definitions (The "Probs") to lock them
probs_start <- model_base$probs

# 4. STEP 2: ADD COVARIATES (FIXED PARAMETER APPROACH) -------------------------
# We re-run the model adding covariates, but we force the class definitions
# to stay the same using 'probs.start'.

form_cov <- cbind(vacc_eff, concerned, vacc_important) ~
  Age + Gender + social_grade + ethnicity_grp + marital_status +
  working_status_grouped + parent_guardian_grouped + children_in_household

model_cov <- poLCA(
  form_cov,
  data = data_harmonised,
  nclass = 3,
  probs.start = probs_start, # <--- THIS LOCKS THE CLASSES
  maxiter = 1000,
  nrep = 1, # Only 1 rep needed as start points are fixed
  graphs = FALSE
)

# 5. OUTPUTS AND VISUALISATION -------------------------------------------------

# A. Print Regression Coefficients (Log-Odds vs Class 1)
print_poLCA_stars <- function(model) {
  coeffs <- model$coeff
  se <- model$coeff.se
  for(i in 1:ncol(coeffs)) {
    t_val <- coeffs[, i] / se[, i]
    p_val <- 2 * (1 - pnorm(abs(t_val)))
    stars <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", ifelse(p_val < 0.05, "*", ".")))

    cat(paste0("\n--- Class ", i + 1, " vs Class 1 ---\n"))
    print(data.frame(
      Estimate = round(coeffs[, i], 3),
      SE = round(se[, i], 3),
      P_val = round(p_val, 4),
      Sig = stars
    ))
  }
}
print_poLCA_stars(model_cov)

# B. Profile Table (What do the classes look like?)
class_shares <- round(colMeans(model_cov$posterior) * 100, 1)

# Helper for GT table
tidy_probs <- function(mat, var_name, shares) {
  as.data.frame(mat) %>%
    mutate(
      Class = paste0("Class ", row_number(), " (", shares[row_number()], "%)"),
      Variable = var_name
    ) %>%
    select(Variable, Class, everything())
}

df_plot <- bind_rows(
  tidy_probs(model_cov$probs$vacc_eff, "Vaccine Efficacy", class_shares),
  tidy_probs(model_cov$probs$concerned, "Concerned", class_shares),
  tidy_probs(model_cov$probs$vacc_important, "Vaccine Importance", class_shares)
)

profiles_tab <- df_plot %>%
  group_by(Variable) %>%
  gt() %>%
  tab_header(title = "Latent Class Profiles (Year 1 Harmonised)") %>%
  fmt_number(columns = starts_with("Pr"), decimals = 3) %>%
  data_color(columns = starts_with("Pr"), palette = "Blues", domain = c(0, 1))

print(profiles_tab)

# C. Save Objects
data_harmonised$predclass <- model_cov$predclass
data_harmonised$posterior <- model_cov$posterior

save(model_cov, data_harmonised, file = "output_data/lca_harmonised_year1.RData")

