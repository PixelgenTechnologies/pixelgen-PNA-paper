# Supplementary Figure 1a, b & Supplementary Figure 9a:
# PBMC molecule rank plot, node degree distribution, and cell-size histogram

library(Seurat)
library(here)
library(pixelatorR)
library(ggplot2)
library(dplyr)
library(tidygraph)

here::i_am("scripts/pbmc_molecule_rank_and_degree.R")
dir.create(here("pbmc/output"), recursive = TRUE, showWarnings = FALSE)

pg_data <- ReadPNA_Seurat(here(
    "pbmc/data_untracked/PNA062_unstim_PBMCs_1000cells_S02_S2.layout.pxl"
))

molecule_rank_plot <- MoleculeRankPlot(pg_data) +
    theme_bw() +
    theme(aspect.ratio = 1) +
    labs(title = "PBMC")
ggsave(
    here("pbmc/output/molecule_rank_plot.pdf"),
    molecule_rank_plot,
    width = 4,
    height = 4
)

## Degree distribution plot
set.seed(112)
sample_cells <- sample(colnames(pg_data), size = 100)
pg_data_sampled <- subset(pg_data, cells = sample_cells)

# Load cell graphs
pg_data_sampled <- LoadCellGraphs(pg_data_sampled)
cg_list <- CellGraphs(pg_data_sampled)

# Compute linker scores
calculate_degree <- function(cg) {
    cg@cellgraph |>
        activate(nodes) |>
        mutate(degree = centrality_degree()) |>
        as_tibble()
}

degree_list <- lapply(cg_list, calculate_degree)
degree_df <- bind_rows(degree_list, .id = "sample")

median_degree <- median(degree_df$degree)

degree_distribution <- degree_df |>
    group_by(degree) |>
    summarise(count = n()) |>
    mutate(percentage = count / sum(count) * 100) |>
    ggplot(aes(x = degree, y = percentage)) +
    geom_bar(stat = "identity", fill = "#69b3a2", alpha = 0.7) +
    geom_vline(xintercept = median_degree, linetype = "dashed") +
    theme_bw() +
    theme(aspect.ratio = 1) +
    labs(
        x = "Degree",
        y = "Percentage of total (%)",
        title = "Degree Distribution (100 PBMC cells)"
    ) +
    annotate(
        "text",
        x = median_degree,
        y = Inf,
        label = sprintf("Median = %.2f", median_degree),
        vjust = 2,
        hjust = -0.1,
        size = 5,
        color = "black"
    )
degree_distribution

ggsave(
    here("pbmc/output/degree_distribution.pdf"),
    degree_distribution,
    width = 4,
    height = 4
)

## Suppl Fig 1B: Cell size distribution
median_n_umi <- median(pg_data$n_umi)
cell_size_distribution <- pg_data[[]] %>%
  filter(n_umi > 10000) %>%
  ggplot(aes(x = n_umi)) +
  geom_histogram(bins = 40, fill = "#69b3a2", colour = NA) +
  geom_vline(xintercept = median_n_umi, linetype = "dashed") +
  scale_x_log10(
    breaks = c(3e4, 5e4, 1e5),
    labels = scales::label_scientific()
  ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(
    x = "Number of unique protein molecules",
    y = "Number of cells",
    title = "Cell size distribution"
  ) +
  annotate(
    "text",
    x = median_n_umi,
    y = Inf,
    label = paste0("Median: ", round(median_n_umi)),
    vjust = 2,
    hjust = -0.1,
    size = 4
  )
cell_size_distribution
ggsave(
  here("pbmc/output/cell_size_distribution.pdf"),
  cell_size_distribution,
  width = 4,
  height = 4
)
