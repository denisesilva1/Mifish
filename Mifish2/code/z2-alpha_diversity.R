# ============================================================
# Alpha diversity (MiFish rarefied phyloseq) + boxplots
# ============================================================

# -----------------------------
# Libraries
# -----------------------------
library(phyloseq)
library(tidyverse)  # ggplot2, dplyr, tidyr, readr, tibble, stringr
library(vegan)
library(picante)
library(cowplot)    # optional (only if you later combine plots)
library(RColorBrewer)     # optional (only if you later combine plots)

# -----------------------------
# Paths
# -----------------------------
in_rds   <- "./data/physeq_21_22_23_24_rare.rds"
out_dir  <- "./data"
plot_dir <- "./plots"

if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# -----------------------------
# Load phyloseq
# -----------------------------
ps_rare <- readr::read_rds(in_rds)

meta_df <- as(sample_data(ps_rare), "data.frame") %>%
  rownames_to_column("SampleID")  # keep IDs explicit

# OTU matrix: samples x taxa (required for vegan/picante functions)
otu_mat <- as(otu_table(ps_rare), "matrix")
if (taxa_are_rows(ps_rare)) otu_mat <- t(otu_mat)

# Optional safety: drop zero-read samples (rare, but can happen)
keep_samp <- rowSums(otu_mat) > 0
otu_mat   <- otu_mat[keep_samp, , drop = FALSE]
meta_df   <- meta_df %>% filter(SampleID %in% rownames(otu_mat))

# -----------------------------
# Alpha diversity metrics
# -----------------------------

# Richness + Chao1 (vegan)
rich_df <- vegan::estimateR(otu_mat) %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>%
  select(SampleID, S.obs, S.chao1)

# Shannon (vegan)
shannon_df <- tibble(
  SampleID = rownames(otu_mat),
  shannon  = vegan::diversity(otu_mat, index = "shannon")
)

# Faith's PD (picante)
pd_df <- picante::pd(
  samp = otu_mat,
  tree = phy_tree(ps_rare),
  include.root = FALSE
) %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>%
  select(SampleID, PD)

# Combine + compute evenness + attach metadata
alpha_div <- meta_df %>%
  dplyr::left_join(rich_df,    by = "SampleID") %>%
  dplyr::left_join(shannon_df, by = "SampleID") %>%
  dplyr::left_join(pd_df,      by = "SampleID") %>%
  dplyr::mutate(
    evenness = shannon / log(S.obs),
    Fish_Species_Richness        = S.obs,
    Fish_Chao1_Diversity         = S.chao1,
    Fish_Shannon_Diversity       = shannon,
    Fish_Phylogenetic_Diversity  = PD,
    Fish_Evenness                = evenness
  ) %>%
  dplyr::relocate(Site, Year, Habitat, SampleID) %>%
  dplyr::filter(!is.na(Latitude)) %>%
  tibble::as_tibble()

# -----------------------------
# Save outputs
# -----------------------------
readr::write_rds(alpha_div,
                 file = file.path(out_dir, "ati-alpha-div-metrics-fish_21_22_23_24.rds"),
                 compress = "xz"
)

readr::write_csv(alpha_div,
                 file = file.path(out_dir, "ati-alpha-div-metrics-fish_21_22_23_24.csv")
)

# -----------------------------
# Plot helpers
# -----------------------------
habitat_colors <- RColorBrewer::brewer.pal(5, "Set1")

my_theme <- function() {
  theme_bw() +
    theme(
      axis.line = element_line(colour = "gray"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      panel.background = element_blank()
    )
}

plot_metric_by_habitat <- function(df, metric_col, ylab_text, filename,
                                   width_cm = 24, height_cm = 18, dpi = 600) {
  p <- ggplot(df, aes(x = Habitat, y = .data[[metric_col]], fill = Habitat)) +
    geom_boxplot() +
    my_theme() +
    labs(x = "Habitat", y = ylab_text) +
    scale_fill_manual(values = habitat_colors) +
    guides(fill = guide_legend()) +
    facet_wrap(~Year)
  
  ggsave(
    filename = file.path(plot_dir, filename),
    plot = p,
    dpi = dpi,
    width = width_cm,
    height = height_cm,
    units = "cm"
  )
  
  p
}

# -----------------------------
# Make & save plots
# -----------------------------
plot_metric_by_habitat(alpha_div, "Fish_Shannon_Diversity",
                       "Shannon Diversity - Fish",
                       "Fish_Shannon_Diversity_habitat_21_22_23_24.png"
)

plot_metric_by_habitat(alpha_div, "Fish_Phylogenetic_Diversity",
                       "Phylogenetic Diversity - Fish",
                       "Fish_Phylogenetic_Diversity_21_22_23_24.png"
)

plot_metric_by_habitat(alpha_div, "Fish_Species_Richness",
                       "Observed Richness - Fish",
                       "Fish_Species_Richness_21_22_23_24.png"
)

plot_metric_by_habitat(alpha_div, "Fish_Chao1_Diversity",
                       "Chao1 - Fish",
                       "Fish_Chao1_Diversity_21_22_23_24.png"
)

plot_metric_by_habitat(alpha_div, "Fish_Evenness",
                       "Evenness - Fish",
                       "Fish_Evenness_21_22_23_24.png"
)

