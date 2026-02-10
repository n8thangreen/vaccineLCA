# functions
# helper functions for LCA analysis, plotting, and tables

# Calculate Entropy (Model Separation)
#
calc_entropy <- function(model) {
  p <- model$posterior
  # Avoid log(0)
  entropy <- -sum(p * log(p + 1e-10))
  # Normalized entropy (1 = perfect separation, 0 = no separation)
  return(1 - (entropy / (nrow(p) * log(ncol(p)))))
}

# Print poLCA Regression Results with Stars
#
print_poLCA_stars <- function(model) {
  coeffs <- model$coeff
  se <- model$coeff.se

  for(i in 1:ncol(coeffs)) {
    class_num <- i + 1
    t_val <- coeffs[, i] / se[, i]
    p_val <- 2 * (1 - pnorm(abs(t_val)))

    stars <- ifelse(p_val < 0.001, "***",
                    ifelse(p_val < 0.01, "**",
                           ifelse(p_val < 0.05, "*",
                                  ifelse(p_val < 0.1, ".", ""))))

    results <- data.frame(
      Estimate = round(coeffs[, i], 3),
      Std.Error = round(se[, i], 3),
      t_value = round(t_val, 3),
      p_value = round(p_val, 4),
      Signif = stars
    )

    cat(paste0("\n=========================================\n"))
    cat(paste0("   Class ", class_num, " vs Reference (Class 1) \n"))
    cat(paste0("=========================================\n"))
    print(results)
  }
}

# Get Mode (Most Frequent Value)
#
get_mode <- function(x) {
  x <- x[!is.na(x)]
  names(which.max(table(x)))
}

# Tidy Probabilities for Plotting/Tables
#
tidy_probs <- function(mat, var_name, shares, names = NULL) {
  if(is.null(names)) names <- rep("", length(shares))

  as.data.frame(mat) %>%
    mutate(
      # Creates label like: "Class 1: Label (39.4%)"
      Class = paste0("Class ", row_number(), ": ", names[row_number()], " (", shares[row_number()], "%)"),
      Variable = var_name
    ) %>%
    select(Variable, Class, everything())
}

# Generate Publication-Ready Profile Table
#
create_profile_table <- function(model, var_labels, class_names = NULL) {

  class_shares <- round(model$P * 100, 1)
  if(is.null(class_names)) class_names <- rep("", length(class_shares))

  # Bind rows for all variables
  df_list <- list()
  for(var in names(var_labels)) {
    df_list[[var]] <- tidy_probs(model$probs[[var]], var_labels[[var]], class_shares, class_names)
  }
  df_plot <- bind_rows(df_list)

  # Create GT Table
  df_plot %>%
    group_by(Variable) %>%
    gt() %>%
    tab_header(title = "Latent Class Profile Probabilities") %>%
    fmt_number(columns = starts_with("Pr"), decimals = 3) %>%
    cols_label(
      `Pr(1)` = "Strongly Disagree",
      `Pr(2)` = "Tend to disagree",
      `Pr(3)` = "Don't know",
      `Pr(4)` = "Neither agree nor disagree",
      `Pr(5)` = "Tend to agree",
      `Pr(6)` = "Strongly Agree"
    ) %>%
    # Adjust column order if needed (e.g., move 'Neither' before 'Don't know')
    cols_move(columns = `Pr(4)`, after = `Pr(2)`) %>%
    data_color(columns = starts_with("Pr"), palette = "Blues", domain = c(0, 1))
}

#' so dont always overwrite
#'
save_data <- function(data, filename) {
  if (SAVE_MODE) {
    if (grepl("\\.rds$", filename, ignore.case = TRUE)) {
      saveRDS(data, filename)
    } else if (grepl("\\.RData$", file = filename, ignore.case = TRUE)) {
      save(data, filename)
    } else {
      write.csv(data, filename, row.names = FALSE)
    }
    message("✅ Saved: ", filename)
  } else {
    message("⚠️ Skipped: ", filename)
  }
}
