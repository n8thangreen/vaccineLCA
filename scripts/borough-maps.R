# london borough maps

library(dplyr)
library(stringr)
library(sf)
library(patchwork)

london_sf <- st_read(here::here("inst/london-topojson.json"), quiet = TRUE)

# clean names for joining
london_sf <- london_sf %>%
  mutate(borough_clean = str_replace_all(id, "&", "and"))

map_data <- london_sf %>%
  left_join(area_summary_wide, by = c("borough_clean" = "borough_name"))

p1 <- ggplot(map_data) +
  geom_sf(aes(fill = `1`), color = "white", size = 0.2) +
  scale_fill_viridis_c(option = "magma",
                       name = "Probability",
                       na.value = "grey90") +
  labs(title = "Class 1") +
  theme_void()

p2 <- ggplot(map_data) +
  geom_sf(aes(fill = `2`), color = "white", size = 0.2) +
  scale_fill_viridis_c(option = "magma",
                       name = "Probability",
                       na.value = "grey90") +
  labs(title = "Class 2") +
  theme_void()

p3 <- ggplot(map_data) +
  geom_sf(aes(fill = `3`), color = "white", size = 0.2) +
  scale_fill_viridis_c(option = "magma",
                       name = "Probability",
                       na.value = "grey90") +
  labs(title = "Class 3") +
  theme_void()

# stacked plots ---

stacked_plot <- (p1 / p2 / p3) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "London Boroughs by Class")

stacked_plot

ggsave(here::here("figures/london_boroughs_classes_stacked.png"),
       plot = stacked_plot,
       width = 8,
       height = 12,
       dpi = 300,
       bg = "white")

# single legend plot ---

map_data <- london_sf %>%
  left_join(area_summary, by = c("borough_clean" = "borough_name"))

single_plot <-
  ggplot(map_data) +
  geom_sf(aes(fill = percentage), color = "white", size = 0.2) +
  # Force the scale to be strictly 0 to 1
  scale_fill_viridis_c(option = "magma",
                       name = "Probability",
                       na.value = "grey90",
                       limits = c(0, 1)) +
  facet_wrap(vars(predclass), nrow = 3) +
  labs(title = "London Boroughs by Class") +
  theme_void() +
  theme(legend.position = "right")

single_plot

ggsave(here::here("figures/london_boroughs_classes_single.png"),
       plot = single_plot,
       width = 8,
       height = 12,
       dpi = 300,
       bg = "white")
