# separate regressions analysis script

# (e.g. a person is likely to have positive views about vaccinations if their demographics are X and Y,
#   where as those with A and B demographics are more likely to have negative views about vaccinations).
#
# Ultimately, we want to be able to see if the data helps us understand the differences in responses for
# different types of people which might help develop approaches to reach those people differently or focus particular messaging
# (e.g. white middle aged men don’t typically see campaigns,
#   but get their information mostly from radio) and how we need to shape that messaging
# (e.g. Bangladeshi young women are worried about X and Y, but not A)
#
# A lot of vaccination data is done by region (e.g. south east London) / borough or IMD and ethnicity
# so we can use those as the base categories that the data is split by.


library(readr)
library(dplyr)
library(forcats)
library(effects)
library(ggeffects)
library(ggplot2)
library(sjPlot)
library(dotwhisker)
library(broom)

vaccine_survey <- read_csv("~/Ysabella/Vaccination data analysis/Vaccine Survey.csv")

data <- vaccine_survey |>
  mutate(vacc_last_yr = as.factor(`Received flu vaccine last winter`),
         vacc_next_yr = as.factor(`Flu vaccine likelihood in next year`),
         mmr_doses = as.factor(`Oldest child received MMR doses`),
         vacc_eff = as.factor(`Vaccines are effective`),
         concerned = as.factor(`I am concerned about serious adverse effects (i.e. negative side effects or unwanted results) of vaccines`),
         vacc_important = factor(`Childhood vaccines are important for a child's health`),
         negative_hear = `Not applicable - I've only heard negative comments about one or more of these campaigns`) |>

  # combine working status to single column
  mutate(across(c("Working full time", "Working part time", "Full time student", "Retired", "Unemployed", "Not working/ Other"),
                ~ if_else(.x == "y", cur_column(), NA_character_))) %>%
  mutate(working_status = coalesce(`Working full time`, `Working part time`, `Full time student`, `Retired`, `Unemployed`, `Not working/ Other`),
         working_status = as.factor(working_status)) |>

  # combine children in household to single column
  mutate(across(c("0", "1", "2", "3+", "Refused"),
                ~ if_else(.x == "y", cur_column(), NA_character_))) %>%
  mutate(children_in_household = coalesce(`0`, `1`, `2`, `3+`, `Refused`),
         children_in_household = as.factor(children_in_household)) |>

  # combine parent or guardian to single column
  mutate(across(c("Not parent/ guardian", "4 years and under", "5 to 11 years", "12 to 16 years", "17 to 18 years", "18 years and under", "Over 18 years"),
                ~ if_else(.x == "y", cur_column(), NA_character_))) %>%
  mutate(parent_guardian = coalesce(`Not parent/ guardian`, `4 years and under`, `5 to 11 years`, `12 to 16 years`, `17 to 18 years`, `18 years and under`, `Over 18 years`),
         parent_guardian = as.factor(parent_guardian)) |>

  # add a house tenure blank label
  mutate(house_tenure = ifelse(is.na(`House Tenure`), "blank", `House Tenure`),
         house_tenure = as.factor(house_tenure)) |>
  mutate(Age = factor(Age, levels = c("18-24", "25-34", "35-44", "45-54", "55+")),  #, ordered = TRUE
         Gender = as.factor(Gender))

# other demographic variables are:
# "Facebook", "X", "LinkedIn", "Pinterest", "Instagram", "Snapchat", "TikTok", "Facebook Messenger", "WhatsApp", "Skype"
# "Gross household income"
# "Gross personal income"

### vaccinated last year

dat_last_yr <- data |>
  filter(vacc_last_yr != "Don't know/ can't recall") %>%
  mutate(vacc_last_yr = fct_drop(vacc_last_yr),
         vacc_last_yr = as.numeric(vacc_last_yr) - 1)

fit <- glm(vacc_last_yr ~ Age + Gender, data = dat_last_yr)

fit

fit <- glm(vacc_last_yr ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_last_yr)

fit

plot(allEffects(fit))

fit %>%
  tidy(conf.int = TRUE) %>%
  dwplot() +
  theme_minimal() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_flip() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

### vaccinated next year

dat_next_yr <- data |>
  filter(vacc_next_yr != "Don't know/ unsure") %>%
  mutate(vacc_next_yr = case_when(
    vacc_next_yr %in% c("Fairly likely", "Very likely") ~ 1,
    vacc_next_yr %in% c("Not at all likely", "Not very likely") ~ 0
  ))

fit <- glm(vacc_next_yr ~ Age + Gender, data = dat_next_yr)

fit

fit <- glm(vacc_next_yr ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_next_yr)

fit

plot(allEffects(fit))

fit %>%
  tidy(conf.int = TRUE) %>%
  dwplot() +
  theme_minimal() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_flip() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

### MMR doses

dat_mmr <- data |>
  filter(!mmr_doses %in% c("Don't know/ unsure",
                              "Not applicable - My oldest child is still not old enough to get the MMR vaccine")) |>
  mutate(mmr_doses = fct_drop(mmr_doses),
         mmr_doses = as.numeric(mmr_doses) - 1)

fit <- glm(mmr_doses ~ Age + Gender, data = dat_mmr)

fit

fit <- glm(mmr_doses ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_mmr)

fit

plot(allEffects(fit))

fit %>%
  tidy(conf.int = TRUE) %>%
  dwplot() +
  theme_minimal() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_flip() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

### vaccine effective

dat_vacc_eff <- data |>
  filter(vacc_eff != "Neither agree nor disagree") |>
  mutate(vacc_eff = case_when(
    vacc_eff %in% c("Strongly agree", "Tend to agree") ~ 1,
    vacc_eff %in% c("Strongly disagree", "Tend to disagree") ~ 0
  ))

fit <- glm(vacc_eff ~ Age + Gender, data = dat_vacc_eff)

fit

fit <- glm(vacc_eff ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_vacc_eff)

fit

plot(allEffects(fit))
# plot_model(fit, type = "est", show.values = TRUE) +
#   ylim(-0.1, 0.1)

fit %>%
  tidy(conf.int = TRUE) %>%
  dwplot() +
  theme_minimal() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_flip() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

### concerned about negative side effects

dat_vacc_imp <- data |>
  filter(vacc_important != "Neither agree nor disagree") |>
  mutate(vacc_important = case_when(
    vacc_important %in% c("Strongly agree", "Tend to agree") ~ 1,
    vacc_important %in% c("Strongly disagree", "Tend to disagree") ~ 0
  ))

fit <- glm(vacc_important ~ Age + Gender, data = dat_vacc_imp)

fit

fit <- glm(vacc_important ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_vacc_imp)

fit

plot(allEffects(fit))
# plot(ggpredict(fit, terms = "working_status"))

fit %>%
  tidy(conf.int = TRUE) %>%
  dwplot() +
  theme_minimal() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_flip() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

### heard (positive) about campaign

dat_heard <- data |>
  dplyr::filter(is.na(negative_hear)) |>
  mutate(campaign_hear = ifelse(is.na(`Not applicable - I've not heard anything about any of these campaigns`), 1, 0))

fit <- glm(campaign_hear ~ Age + Gender, data = dat_heard)

fit

fit <- glm(campaign_hear ~ working_status + children_in_household + parent_guardian + house_tenure, data = dat_heard)

fit

plot(allEffects(fit))

fit %>%
  tidy(conf.int = TRUE) %>%
  dwplot() +
  theme_minimal() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_flip() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

