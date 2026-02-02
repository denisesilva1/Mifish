# ============================================================
# Set 3: PCoA ordination (Bray + Jaccard PA) + RGB maps
# ============================================================

set.seed(123)

# -----------------------------
# Libraries
# -----------------------------
library(phyloseq)
library(tidyverse)   # ggplot2, dplyr, tidyr, readr, purrr, tibble, stringr
library(microViz)    # for tax_transform()
library(sf)
library(RColorBrewer)
library(ggplot2)

# -----------------------------
# Parameters & paths
# -----------------------------
#taxa_level <- "Family"  
taxa_level <- "Species"

# Inputs (update these to match your new pipeline locations if needed)
ps_rds    <- "./data/physeq_21_22_23_24_rare.rds"   # <- your new rarefied phyloseq
moorea_shp <- "./project-data/map-data/moorea.shp"

# Outputs
plot_dir <- "./plots"
map_dir  <- "./maps"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(map_dir,  recursive = TRUE, showWarnings = FALSE)

# Palettes (update to your preferred habitat palette)
habitat_colors <- brewer.pal(5, "Set1")

# Map theme
mytheme <- theme(
  legend.position = "bottom",
  axis.title = element_blank(),
  legend.text = element_text(size = 12),
  legend.title = element_text(size = 12)
)

# -----------------------------
# Helper: map 3D PCoA coords to RGB hex
# (same intent as your original pcoa.colors(), but a bit safer)
# -----------------------------
pcoa_rgb_hex <- function(mat3) {
  stopifnot(is.matrix(mat3), ncol(mat3) == 3)
  
  min0 <- min(mat3, na.rm = TRUE)
  rn0  <- diff(range(mat3, na.rm = TRUE))
  
  scale_to_hex <- function(x) {
    # protect against rn0 == 0
    if (rn0 == 0) return(rep("00", length(x)))
    format.hexmode(round((x - min0) / rn0 * 255))
  }
  
  hex_channels <- apply(mat3, 2, scale_to_hex)          # n x 3 of "00".."FF"
  apply(hex_channels, 1, \(x) paste0("#", paste(x, collapse = "")))
}

# -----------------------------
# Helper: run ordination + make plot + make RGB map
# -----------------------------
get_site_scores_3d <- function(ord) {
  if (!is.null(ord$vectors)) {
    sc <- as.matrix(ord$vectors)
    if (ncol(sc) < 3) stop("PCoA returned <3 axes; can't build RGB map.")
    return(sc[, 1:3, drop = FALSE])
  }
  stop("This ordination object does not have $vectors. ",
       "If you used a non-PCoA method, we need a different extractor.")
}


run_pcoa_and_map <- function(ps,
                             distance,
                             ord_method = "PCoA",
                             color_var = "Habitat",
                             shape_var = "Island_shore",
                             facet_var = "Year",
                             label_prefix,
                             width_plot = 8,
                             height_plot = 7,
                             width_map = 6.5,
                             height_map = 5,
                             dpi = 600) {
  
  # Ordinate
  ord <- phyloseq::ordinate(ps, method = ord_method, distance = distance)
  scores <- as.data.frame(ord$vectors[, 1:2])
  colnames(scores) <- c("PCoA1", "PCoA2")
  scores$SampleID <- rownames(scores)
  
  meta <- as.data.frame(sample_data(ps))
  meta$SampleID <- rownames(meta)
  
  df <- left_join(scores, meta, by = "SampleID")
  
  centroids <- df %>%
    group_by(Year, Habitat) %>%
    summarize(PCoA1 = mean(PCoA1, na.rm = TRUE),
              PCoA2 = mean(PCoA2, na.rm = TRUE),
              .groups = "drop")
  
  # --- PCoA scatter (ordination plot) ---
  p_ord <- ggplot(df, aes(PCoA1, PCoA2, color = Habitat)) +
    geom_point(alpha = 0.55, size = 2) +
    stat_ellipse(aes(group = Habitat, color = Habitat),
                 type = "norm", level = 0.68, linewidth = 1.1) +
    geom_point(data = centroids,
               aes(PCoA1, PCoA2, color = Habitat),
               shape = 3, size = 8, stroke = 1.6) +
    facet_wrap(~Year, nrow = 2) +
    scale_color_manual(values = habitat_colors) +
    scale_fill_manual(values = habitat_colors) +
    labs(x = "PCoA 1", y = "PCoA 2", color = "Habitat") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          panel.grid.minor = element_blank())
  
  plot_file <- file.path(plot_dir, paste0(label_prefix, "_pcoa_", distance, ".png"))
  ggsave(plot_file, p_ord, width = width_plot, height = height_plot)
  
  # --- Build sf points with RGB from first 3 axes ---
  site_scores <- site_scores3 <- get_site_scores_3d(ord)
  if (ncol(site_scores) < 3) {
    stop("Ordination returned fewer than 3 axes; cannot build RGB map.")
  }
  
  # Pull metadata
  meta_df <- as(sample_data(ps), "data.frame") %>%
    rownames_to_column("SampleID")
  
  # Combine (match by sample order in ordination scores)
  pts_df <- meta_df %>%
    filter(SampleID %in% rownames(site_scores)) %>%
    mutate(
      PCoA1 = site_scores[SampleID, 1],
      PCoA2 = site_scores[SampleID, 2],
      PCoA3 = site_scores[SampleID, 3]
    ) %>%
    filter(!is.na(Longitude), !is.na(Latitude))
  
  pts_df <- pts_df %>%
    mutate(erich.hex = pcoa_rgb_hex(as.matrix(select(., PCoA1, PCoA2, PCoA3)))) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  
  # Map layers
  moorea <- st_read(moorea_shp, quiet = TRUE)
  
  p_map <- ggplot() +
    geom_sf(data = moorea, fill = "white", color = "black") +
    geom_sf(data = pts_df, aes(color = erich.hex), size = 3, alpha = 0.75, show.legend = FALSE) +
    scale_colour_identity() +
    theme_bw() + mytheme +
    facet_wrap(as.formula(paste0("~", facet_var)), ncol = 2)
  
  map_file <- file.path(map_dir, paste0(label_prefix, "_pcoa_", distance, "_RGB.png"))
  ggsave(map_file, p_map, width = width_map, height = height_map, dpi = dpi)
  
  invisible(list(ord = ord, p_ord = p_ord, p_map = p_map,
                 plot_file = plot_file, map_file = map_file))
}

# -----------------------------
# Load phyloseq + aggregate to taxa_level
# -----------------------------
ps <- readr::read_rds(ps_rds)

# Aggregate to chosen taxonomic level
ps_glom <- tax_glom(ps, taxrank = taxa_level)

# Drop samples with zero total reads (Happens when glom to family level for 1 site)
ps_glom <- prune_samples(sample_sums(ps_glom) > 0, ps_glom)
zero_ids <- sample_names(ps_glom)[sample_sums(ps_glom) == 0]
length(zero_ids)
zero_ids

# -----------------------------
# 1) Bray-Curtis (abundance)
# -----------------------------
run_pcoa_and_map(
  ps = ps_glom,
  distance = "bray",
  label_prefix = paste0("fish_", taxa_level, "_", "21_22_23_24")
)

# -----------------------------
# 2) Jaccard (presence/absence)
# -----------------------------
ps_pa <- tax_transform(ps_glom, trans = "binary")

run_pcoa_and_map(
  ps = ps_pa,
  distance = "jaccard",
  label_prefix = paste0("pres_abs_", taxa_level, "_", "21_22_23_24")
)
