# pixelgen-PNA-paper

Reproducible analysis code accompanying the Proximity Network Assay (PNA) *Nature Methods* article:

> **Cells as single-molecule protein proximity networks**  
> Filip Karlsson, Michele Simonetti, Christina Galonska, Max Karlsson, Hanna van Ooijen, Divya Thiagarajan, Tomasz Kallas, Maud Schweitzer, Ludvig Larsson, Vincent van Hoef, Pouria Tajvar, Johan Dahlberg, Florian De Temmerman, Louise Leijonancker, Vanessa Trombin, Sylvain Geny, Rikard Forlin, Erika Negrini, Beijing Wu, Liu Xi, Stefan Petkov, Lovisa Franzén, Jessica Bunz, Christine Moge, Henrik Everberg, Petter Brodin, Alvaro Martinez Barrio & Simon Fredriksson  
> *Nature Methods* (2026) — [https://doi.org/10.1038/s41592-026-03318-0](https://doi.org/10.1038/s41592-026-03318-0)

PNA reconstructs single-cell, single-molecule 3D spatial proximity networks of 155 plasma-membrane proteins from DNA-barcoded antibodies and next-generation sequencing without optical imaging.

---

## Figure-to-script index

All paths inside the scripts are anchored to the repository root via `here::i_am()`. Shared plotting palettes and spatial helpers (`patch_detection()`, `local_G()` smoothing, component overlap) live in [`scripts/theme.R`](scripts/theme.R) and [`scripts/utility.R`](scripts/utility.R).

### Main figures

| Figure | Panels reproduced | Script |
| --- | --- | --- |
| **Figure 1** | **1c** & **Supplementary Video 1** (3D rotating single-cell network; **1a, b** are schematic) | [`roche/sop_roche_illumina.qmd`](roche/sop_roche_illumina.qmd) (`## Spinning cell`) |
| **Figure 2** | **2a–c, e** (Raji colocalization heatmap, CD19/CD20 network, self-clustering scores, 3D layouts; **2d** is IF microscopy) | [`raji/scripts/figure2.qmd`](raji/scripts/figure2.qmd) |
| **Figure 3** | **3a–c** (PBMC 30-population UMAP, lineage proportions, canonical marker CLR boxplots) | [`scripts/pbmc_analysis.qmd`](scripts/pbmc_analysis.qmd) |
| **Figure 4** | **4b–g** (FMC63 positive/negative networks, coculture UMAP, 3D trogocytic patch layouts, proximity heatmaps, patch counts by CD8 state; **4a** is schematic, **4h** conjugate 3D render is not scripted) | [`car_t/scripts/figure4.qmd`](car_t/scripts/figure4.qmd) |
| **Figure 5** | **5a–e** (SLE vs healthy PBMC UMAP, composition, B-cell proximity heatmap, CD180 & CD21 abundance/proximity Wilcoxon tests) | [`scripts/brodin_analysis.qmd`](scripts/brodin_analysis.qmd) |

### Extended Data figures

| Figure | Panels reproduced | Script |
| --- | --- | --- |
| **Extended Data Fig. 1** | **1b** (WGA/PNA membrane fluorescence intensity profile; **1a, c** are microscopy images) | [`scripts/microscopy figures.qmd`](scripts/microscopy%20figures.qmd) |
| **Extended Data Fig. 2** | **2a–f** (MPX vs PNA sample-size stability, BioGRID benchmark, known pairs by cell type, degree distribution, 3D layouts, spatial units) | [`scripts/mpx_vs_pna_figures.qmd`](scripts/mpx_vs_pna_figures.qmd) |
| **Extended Data Fig. 3** | Hierarchical PBMC gating dendrogram | [`scripts/pbmc_analysis.qmd`](scripts/pbmc_analysis.qmd) |
| **Extended Data Fig. 4** | **4a–e** (Illumina SBS vs Roche SBX paired single-cell overlap, UMAP, composition, CLR abundance, CD4 T colocalization heatmaps) | [`roche/sop_roche_illumina.qmd`](roche/sop_roche_illumina.qmd) |

### Supplementary figures & tables

| Figure | Panels reproduced | Script |
| --- | --- | --- |
| **Supplementary Fig. 1** | **1a, b** (PBMC node degree distribution & cell-size histogram) | [`scripts/pbmc_molecule_rank_and_degree.R`](scripts/pbmc_molecule_rank_and_degree.R) |
| **Supplementary Fig. 2** & **Table 1** | **2a, b** (Proximity score stability across 50–1,000 Monte Carlo permutations) | [`raji/scripts/score_stability.R`](raji/scripts/score_stability.R) |
| **Supplementary Fig. 3** | **3d** (CD81 clustering outlier QC across UMI count, *k*-core, and reads; **3a–c** are IF microscopy) | [`raji/scripts/figure2.qmd`](raji/scripts/figure2.qmd) |
| **Supplementary Fig. 4** & **Table 2** | Marker abundance across annotated PBMC populations | [`scripts/pbmc_analysis.qmd`](scripts/pbmc_analysis.qmd) |
| **Supplementary Fig. 5** | **5a** (panel detection heatmap across PBMC subsets) & **5d** (PNA vs flow cytometry correlation, *r* = 0.99) | [`scripts/pbmc_analysis.qmd`](scripts/pbmc_analysis.qmd), [`scripts/flow figures.qmd`](scripts/flow%20figures.qmd) |
| **Supplementary Fig. 6** & **Table 3** | **6a–d** (FMC63 colocalization heatmap, CD8 coculture abundance heatmaps, 0–3 patch examples, 100/200/400-node patch threshold sensitivity) | [`car_t/scripts/figure4.qmd`](car_t/scripts/figure4.qmd) |
| **Supplementary Fig. 7** | Resting vs 24 h cocultured CAR-T proximity heatmaps | [`car_t/scripts/figure4.qmd`](car_t/scripts/figure4.qmd) |
| **Supplementary Fig. 8** | Resting vs PHA-stimulated PBMC `CD3e+ CD19-` T-cell B-cell marker acquisition & self-clustering | [`scripts/pha_stimulation.qmd`](scripts/pha_stimulation.qmd) |
| **Supplementary Fig. 9** | **9a** (molecule rank plot), **9b** (pre-filtering 8,000-node curve), **9c** (input vs recovered cell counts) | [`scripts/pbmc_molecule_rank_and_degree.R`](scripts/pbmc_molecule_rank_and_degree.R), [`scripts/prefilter_umi_distribution.R`](scripts/prefilter_umi_distribution.R), [`scripts/pbmc_analysis.qmd`](scripts/pbmc_analysis.qmd) |

---

## Requirements

Primary sequencing FASTQ files were processed with [`nf-core/pixelator`](https://github.com/nf-core/pixelator) to generate `.pxl` files. Downstream R analyses use public packages only:

- [`pixelatorR`](https://github.com/PixelgenTechnologies/pixelatorR) (>= 0.18.3; tested up to 0.27.0) and [`pixelatorES`](https://github.com/PixelgenTechnologies/pixelatores) (>= 0.6.0)
- `Seurat` (v5.2.1), `harmony`, `anndata` (for SLE `.h5ad` import)
- `tidyverse`, `here`, `glue`, `patchwork`, `ggplotify`, `ComplexHeatmap`, `ggbeeswarm`, `ggpubr`, `ggraph`, `tidygraph`, `ggrastr`, `rearrr`, `pcaMethods`, `pbapply`, `jsonlite`

---

## Data setup

Public FASTQ, processed `.pxl`, and microscopy datasets are available from:

- **Pixelgen dataset portal:** [https://software.pixelgen.com/datasets/pna-methods-paper](https://software.pixelgen.com/datasets/pna-methods-paper)
- **Article Source Data & Supplementary Data:** linked at [https://doi.org/10.1038/s41592-026-03318-0](https://doi.org/10.1038/s41592-026-03318-0)

### Tracked metadata & lookup files (included in `data/`)

- `data/sample_metadata.csv` — sample identifiers, `.pxl` filenames, conditions, and dataset tags
- `data/annotation_hierarchy.csv` & `data/annotation_markers.csv` — PBMC hierarchical gating definitions (Fig. 3, Extended Data Fig. 3)
- `data/CAR_markers_to_plot_250407.csv` — T-cell marker list for CAR-T abundance heatmaps (Supplementary Fig. 6b)
- `data/proxiome-immuno-155-v2-roche.csv` — Proxiome Immuno 155 panel UniProt lookup for BioGRID benchmarking (Extended Data Fig. 2b; BioGRID v5.0.254 is downloaded automatically)

### Expected local paths for downloaded `.pxl` and external files

Place downloaded files at the following paths relative to the repository root:

- **Raji (`raji/scripts/figure2.qmd`, `raji/scripts/score_stability.R`):**
  - `raji/data_untracked/PNA062_Raji_1000cells_S06_S6.analysis.pxl`
  - `raji/data_untracked/PNA062_Raji_1000cells_S06_S6_1017.layout.pxl` (precomputed 3D layouts for Fig. 2e)
- **Resting & PHA PBMCs (`scripts/pbmc_analysis.qmd`, `scripts/pha_stimulation.qmd`, `scripts/pbmc_molecule_rank_and_degree.R`):**
  - `data/PNA062_unstim_PBMCs_1000cells_S02_S2.layout.pxl` (and `pbmc/data_untracked/PNA062_unstim_PBMCs_1000cells_S02_S2.layout.pxl` for `pbmc_molecule_rank_and_degree.R`)
  - `data/PNA064_Sample_1_S1.layout.pxl`, `data/PNA064_Sample_2_S2.layout.pxl`, `data/PNA064_Sample_3_S3.layout.pxl`, `data/PNA064_Sample_5_S5.layout.pxl`
- **CAR-T coculture (`car_t/scripts/figure4.qmd`):**
  - `car_t/data/denoised/analysis/PNA065_*.layout.pxl` and `PNA066_*.layout.pxl` (patch statistics `.rds` files under `car_t/data/` are computed and cached automatically on first run)
- **MPX vs PNA (`scripts/mpx_vs_pna_figures.qmd`):**
  - `output/mpx_vs_pna/data/Sample01_V1_PBMC_r1.layout.dataset.pxl`
  - `output/mpx_vs_pna/data/Sample02_V1_PBMC_r2.layout.dataset.pxl`
  - `output/mpx_vs_pna/data/PNA062_PHA_PBMCs_1000cells_S04_S4.layout.pxl`
- **SLE (`scripts/brodin_analysis.qmd`):**
  - `data/BrodinLab_pixelgen_data_forpublication/h5ad_clustering_to_pixelgen/adata_counts_all_to_pixelgen.h5ad`
  - `data/BrodinLab_pixelgen_data_forpublication/h5ad_clustering_to_pixelgen/metadata_to_pixelgen.csv`
  - `data/BrodinLab_pixelgen_data_forpublication/h5ad_clustering_to_pixelgen/B_clustering.csv`
- **Illumina SBS vs Roche SBX (`roche/sop_roche_illumina.qmd`):**
  - `data/roche_metadata.csv` and paired `S1_SBX` / `S2_ILL` `.pxl` files under `data/`
- **Auxiliary summary inputs:**
  - `data/Flow validation.csv` (`scripts/flow figures.qmd`, Supplementary Data 1)
  - `data/microscopy_data_Values.csv` (`scripts/microscopy figures.qmd`)
  - Pixelator `*.json` pre-filtering summaries in `data/` (`scripts/prefilter_umi_distribution.R`)

---

## License

This project is licensed under the [GPL-2.0 License](LICENSE).
