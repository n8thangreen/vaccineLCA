# summary tables for the paper


library(gtsummary)
library(dplyr)
library(stringr)


set_gtsummary_theme(theme_gtsummary_compact())

load("~/Ysabella/Vaccination data analysis/data_clean.RData")


#############
# demographics - questions

column_vars <- c("vacc_last_yr", "vacc_next_yr", "mmr_doses", "vacc_eff", "concerned")
row_vars <- c("Age", "Gender", "social_grade", "marital_status", "house_tenure",
              "working_status", "parent_guardian", "children_in_household")

data_complete <- na.omit(data[, c(column_vars, row_vars)])

# Create a list of summary tables, one for each column variable
# We remove the "Overall" stat from each before merging
list_of_tables <- lapply(column_vars, function(col) {
  data_complete %>%
    tbl_summary(
      by = all_of(col),
      include = all_of(row_vars)
    ) |>
    modify_header(
      all_stat_cols() ~ "{level} \nN = {n}"
      # all_stat_cols() ~ "{level}<br>N = {n}"
    )
})

# overall summary table
tbl_overall <- data_complete %>%
  tbl_summary(include = all_of(row_vars))

# Merge all the tables together into one
final_table <- tbl_merge(
  tbls = c(list_of_tables, list(tbl_overall)),
  tab_spanner = c(column_vars, "Overall")
)

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/summary_table.tex")

for (i in 1:length(list_of_tables)) {
  latex_code <- as_gt(list_of_tables[[i]]) %>%
    gt::as_latex()

  writeLines(as.character(latex_code), glue::glue("tables/summary_table_{column_vars[i]}.tex"))
}

# # kable version alternative
# latex_code <- as_kable(final_table, format = "latex")
# writeLines(latex_code, "tables/summary_table.tex")
#
# separate tables
# for (i in 1:length(list_of_tables)) {
#   latex_code <- as_kable(list_of_tables[[i]], format = "latex")
#   writeLines(latex_code, glue::glue("tables/summary_table_{column_vars[i]}.tex"))
# }

################
# demographics - classes

load("output_data/lca_with_covariates.RData")

column_vars <- "predclass"
row_vars <- c("Age", "Gender", "social_grade", "marital_status", "house_tenure",
              "working_status", "parent_guardian", "children_in_household")

data_complete <- na.omit(data_full[, c(column_vars, row_vars)]) |>
  mutate(house_tenure =
           case_match(
             house_tenure,
             "Neither I live rent-free with my parents, family or friends" ~ "Rent-free",
             "Neither I live with my parents, family or friends but pay some rent to them" ~ "Family/ friends but pay rent",
             "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)" ~
             "Shared ownership scheme",
             .default = house_tenure)) |>
  rename_with(~ str_to_sentence(str_replace_all(., "_", " ")))

table1 <- data_complete %>%
  mutate(across(everything(), as.factor)) %>%
  tbl_summary(
    by = Predclass,  # stratify by cluster
    statistic = list(all_categorical() ~ "{n} ({p}%)"),
    digits = all_continuous() ~ 1,
    missing = "no"
  ) %>%
  add_overall() %>%
  bold_labels()

table1

latex_code <- as_gt(table1) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/results_table.tex")

