# analysis script

library(readr)
library(dplyr)
library(forcats)

vaccine_survey <- read_csv("~/Ysabella/Vaccination data analysis/Vaccine Survey.csv")

data <- vaccine_survey |>
  mutate(vacc_last_yr = as.factor(`Received flu vaccine last winter`)) |>
  #
  mutate(across(c("Working full time", "Working part time", "Full time student", "Retired", "Unemployed", "Not working/ Other"),
                ~ if_else(.x == "y", cur_column(), NA_character_))) %>%
  mutate(working_status = coalesce(`Working full time`, `Working part time`, `Full time student`, `Retired`, `Unemployed`, `Not working/ Other`),
         working_status = as.factor(working_status)) |>
  #
  mutate(across(c("0", "1", "2", "3+", "Refused"),
                ~ if_else(.x == "y", cur_column(), NA_character_))) %>%
  mutate(children_in_household = coalesce(`0`, `1`, `2`, `3+`, `Refused`),
         children_in_household = as.factor(children_in_household)) |>
  #
  mutate(across(c("Not parent/ guardian", "4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years", "18 years and under", "Over 18 years"),
                ~ if_else(.x == "y", cur_column(), NA_character_))) %>%
  mutate(parent_guardian = coalesce(`Not parent/ guardian`, `4 years and under`, `5 to 11 years`, `12 to 16 years`, `17 to 18 years`, `18 years and under`, `Over 18 years`),
         parent_guardian = as.factor(parent_guardian)) |>
  #
  mutate(house_tenure = ifelse(is.na(`House Tenure`), "blank", `House Tenure`),
         house_tenure = as.factor(house_tenure)) |>
  mutate(Age = factor(Age, levels = c("18-24", "25-34", "35-44", "45-54", "55+")),  #, ordered = TRUE
         Gender = as.factor(Gender))

# other demographic variables are:
  # "Facebook", "X", "LinkedIn", "Pinterest", "Instagram", "Snapchat", "TikTok", "Facebook Messenger", "WhatsApp", "Skype"
  # "Gross household income"
  # "Gross personal income"

dat_last_yr <- data |>
filter(vacc_last_yr != "Don't know/ can't recall") %>%
  mutate(vacc_last_yr = fct_drop(vacc_last_yr),
         vacc_last_yr = as.numeric(vacc_last_yr) - 1)

fit <- glm(vacc_last_yr ~ Age + Gender, data = dat_last_yr)

fit

fit <- glm(vacc_last_yr ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_last_yr)

fit
