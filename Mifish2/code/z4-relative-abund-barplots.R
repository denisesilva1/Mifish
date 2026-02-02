# ============================================================
# Relative abundance barplots (top N taxa) by Habitat x Year
# ============================================================

suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)     # ggplot2, dplyr, tidyr, readr, tibble, stringr
  library(RColorBrewer)
  library(ggh4x)         # facet_wrap2
})

# -----------------------------
# Parameters
# -----------------------------
#taxa_level <- "Family" 
taxa_level <- "Species" 
topn <- 50

ps_rds   <- "./data/physeq_21_22_23_24_nonrare.rds"
out_dir  <- "./data/relative_abundance"
plot_dir <- "./plots"

dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Color palette (extended to topn)
pal <- brewer.pal(12, "Paired")
pal <- colorRampPalette(pal)(topn)

# If your Habitat column is coded as 1..5 (character/numeric), map to names:
habitat_map <- c(
  "1" = "Bay",
  "2" = "Fringing Reef",
  "3" = "Mid-Lagoon",
  "4" = "Reef Crest",
  "5" = "Reef Pass"
)

# -----------------------------
# Load phyloseq
# -----------------------------
ps <- readr::read_rds(ps_rds)

# Make sure metadata exists and build grouping variable explicitly
meta <- as(sample_data(ps), "data.frame") %>%
  rownames_to_column("SampleID") %>%
  mutate(
    Habitat = as.character(Habitat),
    Habitat = dplyr::recode(Habitat, !!!habitat_map, .default = Habitat),
    Year    = as.character(Year),
    hab_year = paste0(Habitat, "_", Year)
  )

# Put the updated metadata back into the phyloseq object
sample_data(ps) <- sample_data(meta %>% column_to_rownames("SampleID"))

# -----------------------------
# Create relative abundance table
# -----------------------------
# Merge by hab_year, aggregate to taxa_level, convert to %
relabund <- ps %>%
  merge_samples("hab_year") %>%
  tax_glom(taxrank = taxa_level) %>%
  transform_sample_counts(\(x) (x / sum(x)) * 100) %>%
  psmelt() %>%
  as_tibble() %>%
  # psmelt carries sample variables; we recover Year/Habitat from hab_year
  mutate(
    hab_year = as.character(Sample),
    Habitat  = str_split_fixed(hab_year, "_", 2)[, 1],
    Year     = str_split_fixed(hab_year, "_", 2)[, 2]
  ) %>%
  select(Year, Habitat, Taxa = all_of(taxa_level), Abundance) %>%
  filter(!is.na(Habitat), !is.na(Year), !is.na(Taxa))

# -----------------------------
# Identify top N taxa by mean abundance
# -----------------------------
top_taxa <- relabund %>%
  group_by(Taxa) %>%
  summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Abundance)) %>%
  slice_head(n = topn) %>%
  pull(Taxa)

# Save top taxa list
readr::write_rds(
  top_taxa,
  file.path(out_dir, paste0("top", topn, "_", taxa_level, ".rds")),
  compress = "xz"
)

# Keep only top taxa (matches your original behavior)
tax_top <- relabund %>%
  filter(Taxa %in% top_taxa)

# OPTIONAL (common in papers): bucket everything else into "Other"
# Uncomment to enable:
# tax_top <- relabund %>%
#   mutate(Taxa = if_else(Taxa %in% top_taxa, Taxa, "Other")) %>%
#   group_by(Year, Habitat, Taxa) %>%
#   summarise(Abundance = sum(Abundance), .groups = "drop")

# Ensure a stable legend order (top taxa first)
tax_top <- tax_top %>%
  mutate(Taxa = factor(Taxa, levels = top_taxa))

# -----------------------------
# Plot
# -----------------------------
p_rel_abund <- ggplot(tax_top, aes(x = Habitat, y = Abundance, fill = Taxa)) +
  geom_col() +
  coord_flip() +
  ggh4x::facet_wrap2(
    ~ Year,
    ncol = 1,
    axes = "y",
    remove_labels = "y",
    scale = "free_y"
  ) +
  scale_fill_manual(values = pal, name = taxa_level) +
  guides(fill = guide_legend(ncol = 10)) +
  labs(x = "Habitat", y = "Relative Abundance (%)") +
  theme_bw() +
  theme(
    legend.position = 'bottom',
    axis.text = element_text(face = "bold", size = 11.5),
    axis.title = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 10)
  )

p_rel_abund

# -----------------------------
# Save
# -----------------------------
plot_file <- file.path(
  plot_dir,
  paste0("fish_relabund_", taxa_level, "_top", topn, "_21_22_23_24.png")
)

ggsave(
  filename = plot_file,
  plot = p_rel_abund,
  height = 500,
  width  = 1150,
  units  = "mm",
  scale  = 0.5,
  dpi    = 1000
)
