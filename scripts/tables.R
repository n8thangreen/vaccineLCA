# summary tables for the paper


library(gtsummary)
library(gt)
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
tbl_overall <- data_complete |>
  tbl_summary(include = all_of(row_vars))

# Merge all the tables together into one
final_table <- tbl_merge(
  tbls = c(list_of_tables, list(tbl_overall)),
  tab_spanner = c(column_vars, "Overall")
)

latex_code <- as_gt(final_table) |>
  gt::as_latex()

writeLines(as.character(latex_code), "tables/summary_table.tex")

for (i in 1:length(list_of_tables)) {
  latex_code <- as_gt(list_of_tables[[i]]) |>
    gt::as_latex()

  writeLines(as.character(latex_code),
             glue::glue("tables/summary_table_{column_vars[i]}.tex"))
}

latex_code <- as_gt(tbl_overall) |>
  gt::as_latex()

writeLines(as.character(latex_code), "tables/summary_table_overall.tex")

# # kable version alternative
# latex_code <- as_kable(final_table, format = "latex")
# writeLines(latex_code, "tables/summary_table.tex")
#
# separate tables
# for (i in 1:length(list_of_tables)) {
#   latex_code <- as_kable(list_of_tables[[i]], format = "latex")
#   writeLines(latex_code, glue::glue("tables/summary_table_{column_vars[i]}.tex"))
# }


#######################
# separate regressions
#######################

# data frames for each outcome questions response
load(here::here("data/separate_outcome_data.RData"))

## vaccination last year

form_full <-
  "vacc_last_yr ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

dat_last_yr$social_grade <- as.factor(dat_last_yr$social_grade)
dat_last_yr$marital_status <- as.factor(dat_last_yr$marital_status)

fit <- glm(form_full,
           data = dat_last_yr,
           family = binomial(link = "logit"))

# BUILD LABELS
list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_last_yr$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_last_yr$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_last_yr$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_last_yr$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_last_yr$marital_status)[1], ")"),
  house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_last_yr$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_last_yr$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_last_yr$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_last_yr$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) |>
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_vacc_last_yr.tex")

## vaccination next year

form_full <-
  "vacc_next_yr ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

dat_next_yr$social_grade <- as.factor(dat_next_yr$social_grade)
dat_next_yr$marital_status <- as.factor(dat_next_yr$marital_status)

fit <- glm(form_full,
           data = dat_next_yr,
           family = binomial(link = "logit"))

list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_next_yr$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_next_yr$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_next_yr$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_next_yr$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_next_yr$marital_status)[1], ")"),
  house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_next_yr$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_next_yr$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_next_yr$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_next_yr$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_vacc_next_yr.tex")

## mmr_doses

form_full <-
  "mmr_doses ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

dat_mmr <- dat_mmr |>
  mutate(social_grade = as.factor(social_grade),
         marital_status = as.factor(marital_status))

fit <-
  dat_mmr |>
  dplyr::filter(ethnicity_grp != "Other") |>
  glm(form_full, data = _,
      family = binomial(link = "logit"))

list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_mmr$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_mmr$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_mmr$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_mmr$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_mmr$marital_status)[1], ")"),
  house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_mmr$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_mmr$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_mmr$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_mmr$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_mmr_doses.tex")

## vaccines effective

form_full <-
  # removed "house_tenure"
  "vacc_eff ~ Age + Gender + social_grade + ethnicity_grp + marital_status + working_status + parent_guardian + children_in_household"

dat_vacc_eff <- dat_vacc_eff |>
  mutate(social_grade = as.factor(social_grade),
         marital_status = as.factor(marital_status))

fit <-
  dat_vacc_eff |>
  dplyr::filter(ethnicity_grp != "Prefer not to say") |>
  glm(form_full, data = _, family = binomial(link = "logit"))

list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_vacc_eff$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_vacc_eff$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_vacc_eff$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_vacc_eff$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_vacc_eff$marital_status)[1], ")"),
  # house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_vacc_eff$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_vacc_eff$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_vacc_eff$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_vacc_eff$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_vacc_eff.tex")

## vaccination concerned

form_full <-
  "concerned ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

dat_concerned$social_grade <- as.factor(dat_concerned$social_grade)
dat_concerned$marital_status <- as.factor(dat_concerned$marital_status)

fit <- glm(form_full,
           data = dat_concerned,
           family = binomial(link = "logit"))

list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_concerned$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_concerned$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_concerned$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_concerned$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_concerned$marital_status)[1], ")"),
  house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_concerned$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_concerned$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_concerned$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_concerned$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_vacc_concerned.tex")

## vaccination important

form_full <-
  "vacc_important ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

dat_vacc_imp$social_grade <- as.factor(dat_vacc_imp$social_grade)
dat_vacc_imp$marital_status <- as.factor(dat_vacc_imp$marital_status)

fit <- glm(form_full,
           data = dat_vacc_imp,
           family = binomial(link = "logit"))

list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_vacc_imp$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_vacc_imp$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_vacc_imp$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_vacc_imp$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_vacc_imp$marital_status)[1], ")"),
  house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_vacc_imp$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_vacc_imp$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_vacc_imp$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_vacc_imp$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_vacc_important.tex")

## campaign hear

form_full <-
  "campaign_hear ~ Age + Gender + social_grade + ethnicity_grp + marital_status + house_tenure + working_status + parent_guardian + children_in_household"

dat_hear$social_grade <- as.factor(dat_hear$social_grade)
dat_hear$marital_status <- as.factor(dat_hear$marital_status)

fit <- glm(form_full,
           data = dat_hear,
           family = binomial(link = "logit"))

list_of_labels <- list(
  Age ~ paste0("Age (ref: ", levels(dat_hear$Age)[1], ")"),
  Gender ~ paste0("Gender (ref: ", levels(dat_hear$Gender)[1], ")"),
  social_grade ~ paste0("Social Grade (ref: ", levels(dat_hear$social_grade)[1], ")"),
  ethnicity_grp ~ paste0("Ethnicity (ref: ", levels(dat_hear$ethnicity_grp)[1], ")"),
  marital_status ~ paste0("Marital Status (ref: ", levels(dat_hear$marital_status)[1], ")"),
  house_tenure ~ paste0("Housing Tenure (ref: ", levels(dat_hear$house_tenure)[1], ")"),
  working_status ~ paste0("Working Status (ref: ", levels(dat_hear$working_status)[1], ")"),
  parent_guardian ~ paste0("Parent/Guardian of Child Aged (ref: ", levels(dat_hear$parent_guardian)[1], ")"),
  children_in_household ~ paste0("Children in Household (ref: ", levels(dat_hear$children_in_household)[1], ")")
)

final_table <- tbl_regression(
  fit,
  exponentiate = TRUE,
  label = list_of_labels
) |>
  # filter out reference rows
  modify_table_body(~.x %>% dplyr::filter(reference_row == FALSE | header_row == TRUE))

final_table

latex_code <- as_gt(final_table) %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regn_table_campaign_hear.tex")

##############
# LCA results
##############

#########################
# demographics - by classes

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

#########################
# LCA regression results
#
# logistic model and class indicator as outcome
# class 1 baseline


# create the tidy data frame

lca_model <- model1_3

# Extract and calculate statistics
coeffs <- lca_model$coeff
ses <- lca_model$coeff.se
p_values <- 2 * pnorm(abs(coeffs / ses), lower.tail = FALSE)
odds_ratios <- exp(coeffs)
ci_lower <- exp(coeffs - 1.96 * ses)
ci_upper <- exp(coeffs + 1.96 * ses)
covariate_names <- rownames(coeffs)
class_comparisons <- c("class2", "class3")

df_split <- tibble(label = covariate_names) %>%
  mutate(
    # Create the 'variable' column by detecting the stem at the start of the label
    variable = case_when(
      label == "(Intercept)"                   ~ "(Intercept)",
      str_starts(label, "marital_status")      ~ "marital_status",
      str_starts(label, "house_tenure")        ~ "house_tenure",
      str_starts(label, "working_status")      ~ "working_status",
      str_starts(label, "parent_guardian")     ~ "parent_guardian",
      str_starts(label, "children_in_household") ~ "children_in_household",
      str_starts(label, "social_grade")        ~ "social_grade",
      str_starts(label, "Age")                 ~ "Age",
      str_starts(label, "Gender")              ~ "Gender"
    ),
    # Create the 'level' column by removing the variable stem from the original label
    level = if_else(
      variable == "(Intercept)",
      NA_character_, # Assign NA to the Intercept's level
      str_remove(label, fixed(variable))
    )
  )

# Create the organized data frame
table_list <- list()

for (i in 1:ncol(coeffs)) {
  comparison_df <- data.frame(
    Variable = df_split$variable,
    Level = df_split$level,
    OR = odds_ratios[, i],
    CI_Lower = ci_lower[, i],
    CI_Upper = ci_upper[, i],
    p.value = p_values[, i]
  )
  table_list[[class_comparisons[i]]] <- comparison_df
}

final_table_df <-
  bind_rows(table_list, .id = "Comparison") %>%
  mutate(Comparison = gsub("Pr\\(class ", "Class ", Comparison)) %>%
  mutate(Comparison = gsub("\\)", "", Comparison)) %>%
  mutate(Comparison = gsub("\\| Pr\\(class 1\\)", "vs. Class 1 (Reference)", Comparison)) |>
  mutate(Level =
           case_match(
             Level,
             "Neither I live rent-free with my parents, family or friends" ~ "Rent-free",
             "Neither I live with my parents, family or friends but pay some rent to them" ~ "Family/ friends but pay rent",
             "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)" ~
               "Shared ownership scheme",
             .default = Level))

# custom function to format p-values to TWO decimal places for a gt table
format_p_value_2dp <- function(p_value) {
  # The logic for adding stars remains the same
  stars <- dplyr::case_when(
    p_value < 0.001 ~ "***",
    p_value < 0.01  ~ "**",
    p_value < 0.05  ~ "*",
    TRUE            ~ ""
  )

  # Format the number, showing <.01 for p-values less than 0.01
  p_formatted <- dplyr::if_else(
    p_value < 0.01, # The new threshold
    "<.01",         # The new "less than" string
    # Change accuracy to 0.01 for 2 decimal places
    scales::pvalue(p_value, accuracy = 0.01, add_p = FALSE)
  )

  # Combine the formatted p-value and the stars
  paste0(p_formatted, stars)
}

gt_table <- final_table_df %>%
  gt(groupname_col = "Comparison") %>%

  fmt_number(
    columns = c(OR, CI_Lower, CI_Upper),
    decimals = 2
  ) %>%

  fmt(
    columns = OR,
    fns = ~ sprintf("%.2e", .)
  ) %>%

  fmt(
    columns = c(CI_Lower, CI_Upper),
    fns = ~ sprintf("%.2e", .)
  ) %>%

  cols_merge(
    columns = c(CI_Lower, CI_Upper),
    pattern = "{1} - {2}"
  ) %>%

  # Apply scientific notation formatting for the p-value column
  fmt(
    columns = p.value,
    fns = function(p_value) {
      # Format the number in scientific notation with 2 decimal places
      p_formatted <- sprintf("%.2e", p_value)

      # Get significance stars (this logic is unchanged)
      stars <- case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        TRUE            ~ ""
      )

      # Combine the formatted number and the stars
      paste0(p_formatted, stars)
    }
  ) %>%

  gt::cols_label(
    Variable = "Predictor",
    OR = "OR",
    CI_Lower = "95% CI",
    p.value = "p-value"
  ) %>%

  gt::tab_spanner(
    label = "Model Estimates",
    columns = c(OR, CI_Lower, p.value)
  ) %>%
  gt::tab_source_note(
    source_note = md("OR = Odds Ratio; CI = Confidence Interval. Significance levels: *p* &le; 0.05; **p** &le; 0.01; ***p*** &le; 0.001.")
  )

gt_table

latex_code <- gt_table %>%
  gt::as_latex()

writeLines(as.character(latex_code), "tables/regression_table.tex")

## separate tables by cluster

# cluster 1 vs 2

gt_table1 <- table_list[[1]] %>%

  # clean text
  mutate(Level =
           case_match(
             Level,
             "Neither I live rent-free with my parents, family or friends" ~ "Rent-free",
             "Neither I live with my parents, family or friends but pay some rent to them" ~ "Family/ friends but pay rent",
             "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)" ~
               "Shared ownership scheme",
             .default = Level),
         Variable = gsub(pattern = "_", replacement = " ", Variable)) |>

  gt(groupname_col = "Comparison") %>%

  fmt_number(
    columns = c(OR, CI_Lower, CI_Upper),
    decimals = 2
  ) %>%

  fmt(
    columns = OR,
    fns = ~ sprintf("%.2e", .)
  ) %>%

  fmt(
    columns = c(CI_Lower, CI_Upper),
    fns = ~ sprintf("%.2e", .)
  ) %>%

  cols_merge(
    columns = c(CI_Lower, CI_Upper),
    pattern = "{1} - {2}"
  ) %>%

  # Apply scientific notation formatting for the p-value column
  fmt(
    columns = p.value,
    fns = function(p_value) {
      # Format the number in scientific notation with 2 decimal places
      p_formatted <- sprintf("%.2e", p_value)

      # Get significance stars (this logic is unchanged)
      stars <- case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        TRUE            ~ ""
      )

      # Combine the formatted number and the stars
      paste0(p_formatted, stars)
    }
  ) %>%

  cols_label(
    Variable = "Predictor",
    OR = "OR",
    CI_Lower = "95% CI",
    p.value = "p-value"
  ) %>%

  tab_spanner(
    label = "Model Estimates",
    columns = c(OR, CI_Lower, p.value)
  ) %>%
  tab_source_note(
    source_note = md("OR = Odds Ratio; CI = Confidence Interval. Significance levels: *p* &le; 0.05; **p** &le; 0.01; ***p*** &le; 0.001.")
  )

gt_table1

latex_code1 <- gt_table1 %>%
  gt::as_latex()

writeLines(as.character(latex_code1), "tables/regression_table1.tex")

# cluster 1 vs 3

gt_table2 <- table_list[[2]] %>%

  # clean text
  mutate(Level =
           case_match(
             Level,
             "Neither I live rent-free with my parents, family or friends" ~ "Rent-free",
             "Neither I live with my parents, family or friends but pay some rent to them" ~ "Family/ friends but pay rent",
             "Own (part-own) through shared ownership scheme (i.e. pay part mortgage, part rent)" ~
               "Shared ownership scheme",
             .default = Level),
         Variable = gsub(pattern = "_", replacement = " ", Variable)) |>

  gt(groupname_col = "Comparison") %>%

  fmt_number(
    columns = c(OR, CI_Lower, CI_Upper),
    decimals = 2
  ) %>%

  fmt(
    columns = OR,
    fns = ~ sprintf("%.2e", .)
  ) %>%

  fmt(
    columns = c(CI_Lower, CI_Upper),
    fns = ~ sprintf("%.2e", .)
  ) %>%

  cols_merge(
    columns = c(CI_Lower, CI_Upper),
    pattern = "{1} - {2}"
  ) %>%

  # Apply scientific notation formatting for the p-value column
  fmt(
    columns = p.value,
    fns = function(p_value) {
      # Format the number in scientific notation with 2 decimal places
      p_formatted <- sprintf("%.2e", p_value)

      # Get significance stars (this logic is unchanged)
      stars <- case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        TRUE            ~ ""
      )

      # Combine the formatted number and the stars
      paste0(p_formatted, stars)
    }
  ) %>%

  cols_label(
    Variable = "Predictor",
    OR = "OR",
    CI_Lower = "95% CI",
    p.value = "p-value"
  ) %>%

  tab_spanner(
    label = "Model Estimates",
    columns = c(OR, CI_Lower, p.value)
  ) %>%
  tab_source_note(
    source_note = md("OR = Odds Ratio; CI = Confidence Interval. Significance levels: *p* &le; 0.05; **p** &le; 0.01; ***p*** &le; 0.001.")
  )

gt_table2

latex_code2 <- gt_table2 %>%
  gt::as_latex()

writeLines(as.character(latex_code2), "tables/regression_table2.tex")

##########################
# manifest variable table

# load("output_data/lca_with_covariates.RData")  # data_full

probs <- model1_3$probs
probs_se <- model1_3$probs.se

tidy_probs <- lapply(names(probs), function(var) {
  response_labels <- levels(data_complete[[var]])

  prob_df <- as.data.frame(probs[[var]])
  se_df <- as.data.frame(probs_se[[var]])
  colnames(se_df) <- gsub(pattern = "V", "", colnames(se_df))
  # colnames(prob_df) <- paste0("Pr(", colnames(prob_df), ")")
  colnames(se_df) <- paste0("SE(", colnames(se_df), ")")

  tidy_df <- bind_cols(Class = 1:nrow(prob_df), prob_df, se_df) %>%
    mutate(Variable = var) %>%
    select(Variable, Class, everything())

  # Combine probabilities and SEs into a single column
  tidy_df %>%
    pivot_longer(cols = -c(Variable, Class),
                 names_to = c(".value", "Response"),
                 names_pattern = "(.*)\\((.*)\\)") |>
    mutate(Response = response_labels[as.numeric(Response)])
}) %>%
  bind_rows() %>%
  mutate(Value = paste0(sprintf("%.3f", `Pr`), " (", sprintf("%.3f", `SE`), ")")) %>%
  select(Variable, Response, Class, Value) %>%
  pivot_wider(names_from = Class, values_from = Value, names_prefix = "Class ")

# Extract and format class sizes
class_sizes <- data.frame(
  Variable = "Class Size",
  Response = "",
  "Class 1" = paste0(sprintf("%.3f", model1_3$P[1]), " (", sprintf("%.3f", model1_3$P.se[1]), ")"),
  "Class 2" = paste0(sprintf("%.3f", model1_3$P[2]), " (", sprintf("%.3f", model1_3$P.se[2]), ")"),
  "Class 3" = paste0(sprintf("%.3f", model1_3$P[3]), " (", sprintf("%.3f", model1_3$P.se[3]), ")"),
  check.names = FALSE
)

final_table_df <- bind_rows(tidy_probs, class_sizes)

library(gt)

gt_table3 <- gt(final_table_df) %>%
  cols_label(
    Variable = "Manifest Variable",
    Response = "Response Category"
  ) %>%
  tab_spanner(
    label = "Latent Classes",
    columns = starts_with("Class")
  )

gt_table3

latex_code3 <- gt_table3 %>%
  gt::as_latex()

writeLines(as.character(latex_code3), "tables/manifest_table.tex")

