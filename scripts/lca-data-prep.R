# -------------------------------------------------------------------------
# 01_data_prep.R
# Purpose: Load, clean, recode variables, and prepare data for LCA
# -------------------------------------------------------------------------

library(dplyr)
library(forcats)
library(here)

# 1. Load Data
load(here::here("../data_clean_wave1.RData"))

# 2. Define Variable Groups
indicators <- c("vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff", "concerned")
covariates <- c("Age", "Gender", "social_grade", "ethnicity_grp", "marital_status",
                "house_tenure", "working_status", "parent_guardian", "children_in_household")

# 3. Standardize Factor Levels
new_order <- c(
  "Strongly disagree", "Tend to disagree", "Don't know",
  "Neither agree nor disagree", "Tend to agree", "Strongly agree"
)

# 4. Main Cleaning Pipeline
# We apply all recoding here so the analysis script is clean
data_prep <- data %>%
  select(all_of(c(indicators, covariates))) %>%
  na.omit() %>%
  mutate(
    # Relevel Likert scales
    concerned = fct_relevel(concerned, new_order),
    vacc_eff = fct_relevel(vacc_eff, new_order),

    # --- Recoding for Covariate Analysis (Collapsing sparse groups) ---

    # Collapse Marital Status
    marital_collapsed = fct_collapse(marital_status,
                                     "Separated/Divorced" = c("Separated/ Divorced", "Widowed")),

    # Collapse Ethnicity
    ethnicity_collapsed = fct_collapse(ethnicity_grp,
                                       "Mixed" = c("Mixed", "Other")),

    # Recode Housing Tenure
    house_tenure_grouped = case_when(
      house_tenure %in% c("Own outright", "Own with a mortgage", "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)") ~ "Owns",
      house_tenure %in% c("Rent from a private landlord", "Rent from my local authority", "Rent from a housing association") ~ "Rents",
      house_tenure %in% c("Neither I live with my parents, family or friends but pay some rent to them", "Neither I live rent-free with my parents, family or friends") ~ "Friends / family",
      TRUE ~ as.character(house_tenure)
    ),

    # Recode Age Groups
    Age_Group = case_when(
      Age %in% c("18-24", "25-34", "35-44") ~ "under 45",
      Age %in% c("45-54", "55+") ~ "45+",
      TRUE ~ as.character(Age)
    ),

    # Recode Working Status
    working_status_grouped = case_when(
      working_status %in% c("Working full time", "Working part time") ~ "Working",
      TRUE ~ as.character(working_status)
    ),

    # Recode Parent Guardian
    parent_guardian_grouped = case_when(
      parent_guardian %in% c("4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years") ~ "18 and under",
      TRUE ~ as.character(parent_guardian)
    )
  ) %>%
  droplevels()

# 5. Save Output
if(!dir.exists("intermediate_data")) dir.create("intermediate_data")
save(data_prep, indicators, covariates, new_order, file = "intermediate_data/data_prepared.RData")

message("Data preparation complete. Saved to intermediate_data/data_prepared.RData")
