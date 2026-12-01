# Supplementary Figure 9b: Pre-filtering component size distribution (8,000-node cell-calling threshold)

library(here)
library(jsonlite)
library(tidyverse)

here::i_am("scripts/prefilter_umi_distribution.R")
dir.create(here("results/pbmc_results"), recursive = TRUE, showWarnings = FALSE)

# Read Pixelator graph/annotate summary JSON files from data/
files <- list.files(here("data"), pattern = "\\.json$", full.names = FALSE)
stopifnot("No JSON summary files found in data/" = length(files) > 0)

json_data <- files %>%
  set_names() %>%
  lapply(function(x) jsonlite::fromJSON(here("data", x)))

plot_data <- json_data %>%
  map(. %>%
    { .$pre_filtering_component_sizes } %>%
    unlist() %>%
    enframe("n_umi", "number_of_cells")) %>%
  bind_rows(.id = "file") %>%
  mutate(n_umi = as.numeric(n_umi))

p_prefilter <- plot_data %>%
  arrange(-n_umi) %>%
  group_by(file) %>%
  mutate(cumsum = cumsum(number_of_cells)) %>%
  ggplot(aes(x = cumsum, y = n_umi, color = file)) +
  geom_step(orientation = "y") +
  geom_hline(yintercept = 8000, linetype = "dashed", color = "red") +
  scale_x_log10() +
  scale_y_log10() +
  theme_bw() +
  labs(x = "Cumulative Number of Cells", y = "Number of UMIs", color = "Sample")

ggsave(
  here("results/pbmc_results/umi_distribution_before_filtering.pdf"),
  p_prefilter,
  width = 6,
  height = 3.5
)
