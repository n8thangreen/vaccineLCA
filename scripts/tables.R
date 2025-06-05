# tables


library(gtsummary)

# df <- read.csv("your_data.csv")

table1 <- df %>%
  mutate(across(everything(), as.factor)) %>%
  tbl_summary(
    by = social_grade,  # stratify by cluster
    statistic = list(all_categorical() ~ "{n} ({p}%)"),
    digits = all_continuous() ~ 1,
    missing = "no"
  ) %>%
  add_overall() %>%
  bold_labels()

table1






