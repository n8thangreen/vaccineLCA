# tables


library(gtsummary)

# df <- read.csv("your_data.csv")

table1 <- data0 %>%
  mutate(across(everything(), as.factor)) %>%
  tbl_summary(
    by = predclass,  # stratify by cluster
    statistic = list(all_categorical() ~ "{n} ({p}%)"),
    digits = all_continuous() ~ 1,
    missing = "no"
  ) %>%
  add_overall() %>%
  bold_labels()

table1

latex_code <- as_kable(table1, format = "latex")

writeLines(latex_code, "tables/summary_table.tex")






