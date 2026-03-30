# which wave?

res <- NULL
for (i in 1:100) {
  # Added size = 1 to only pick one cluster per row
  sclust <- apply(model0_3$posterior, 1, FUN = function(x) sample(x = 1:3, size = 1, prob = x))

  # Removed t() so it correctly binds columns, creating an N x 10 matrix
  res <- cbind(res, sclust)
}

tab_res <- bind_rows(apply(res, 1, table))

write_csv(as.data.frame(res), file = "output_data/posterior_cluster_sample_wave2.csv")

library(dplyr)
library(readr)

# Convert the 1D tables to standard numeric columns
tab_res_clean <- tab_res %>%
  mutate(across(everything(), as.numeric))

write_csv(tab_res_clean, file = "output_data/posterior_cluster_tables_wave2.csv")
