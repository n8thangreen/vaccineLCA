# separate regression waves 1 and 2 combined
# to explore temporal changes

##TODO:


dat_wave1 <- load("data/dat_wave1.rds")
dat_wave2 <- load("data/dat_wave2.rds")

d1 <- dat_wave1 %>%
  mutate(dataset_year = "2024") %>%
  select(dataset_year, vaccine_eff, concerned, vaccine_important,
         Age, Gender, social_grade, ethnicity_grp, marital_status,
         working_status2, parent_guardian18, children_in_household, weight)

d2 <- dat_wave2 %>%
  mutate(dataset_year = "2025") %>%
  select(dataset_year, vaccine_eff, concerned, vaccine_important,
         Age, Gender, social_grade, ethnicity_grp, marital_status,
         working_status2, parent_guardian18, children_in_household, weight)

combined_data <- bind_rows(d1, d2)

# Example: Has the effect of being 'Concerned' changed?
fit_combined <- glm(
  concerned ~ dataset_year * (Age + Gender + social_grade + ethnicity_grp + working_status2),
  data = combined_data,
  family = binomial,
  weights = weight
)

# If the interaction term (e.g., dataset_year2025:Age55+) is significant,
# it means the attitude of that group has significantly shifted between years.

fit_vacc_eff <- glm(
  vacc_eff ~ dataset_year * (Age + Gender + social_grade + ethnicity_grp + working_status2),
  data = combined_data,
  family = binomial,
  weights = weight
)

fit_vacc_important <- glm(
  vacc_important ~ dataset_year * (Age + Gender + social_grade + ethnicity_grp + working_status2),
  data = combined_data,
  family = binomial,
  weights = weight
)

