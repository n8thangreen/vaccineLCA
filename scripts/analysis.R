# analysis script

library(readr)
library(dplyr)

vaccine_survey <- read_csv("~/Ysabella/Vaccination data analysis/Vaccine Survey.csv")

data <- vaccine_survey |>
  mutate(vacc_last_yr = as.numeric(as.factor(`Received flu vaccine last winter`)))


glm(vacc_last_yr ~ Age + Gender, data = data)

