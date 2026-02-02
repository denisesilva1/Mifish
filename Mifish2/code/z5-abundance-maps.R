# ============================================================
# Relative read abundance (%) maps for TOP N taxa
# - Top taxa list comes from pooled hab_year analysis (saved earlier)
# - Mapping uses within-sample relative abundance:
#     reads_taxon / total_reads_sample * 100
# - If multiple replicates per Site-Year exist, we average them so each
#   Site-Year contributes equally (no depth-weighting surprises).
# ============================================================

suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(sf)
  library(RColorBrewer)
  library(colorspace)
})

# -----------------------------
# Parameters & paths
# -----------------------------
ps_rds     <- "./data/physeq_21_22_23_24_nonrare.rds"
moorea_shp <- "./project-data/map-data/moorea.shp"

topn <- 50
#taxa_level <- "Species" 
taxa_level <- "Family"   

abund_dir <- "./data/relative_abundance"      # where top taxa rds is stored
map_dir <- file.path("./maps",
  paste0(taxa_level, "_relative_abundance"))
dir.create(abund_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(map_dir,   recursive = TRUE, showWarnings = FALSE)

top_rds <- file.path(abund_dir, paste0("top", topn, "_", taxa_level, ".rds"))

# -----------------------------
# Load base layers + data
# -----------------------------
ps <- readr::read_rds(ps_rds)
moorea <- sf::st_read(moorea_shp, quiet = TRUE)

top_names <- readr::read_rds(top_rds) %>% sort()

# Palette (one per taxon, stable order)
pal_base <- brewer.pal(12, "Paired")
pal <- colorRampPalette(pal_base)(length(top_names))
pal_dark  <- colorspace::darken(pal, 0.85)
pal_light <- colorspace::lighten(pal, 0.99)

# -----------------------------
# 1) Within-sample relative abundance (%)
# -----------------------------
relabund <- ps %>%
  tax_glom(taxrank = taxa_level) %>%
  transform_sample_counts(\(x) (x / sum(x)) * 100) %>%
  psmelt() %>%
  as_tibble() %>%
  transmute(
    SampleID  = as.character(Sample),
    Site      = as.character(Site),
    Year      = as.character(Year),
    Habitat   = as.character(Habitat),
    Latitude  = suppressWarnings(as.numeric(Latitude)),
    Longitude = suppressWarnings(as.numeric(Longitude)),
    Taxa      = .data[[taxa_level]],
    Abundance = as.numeric(Abundance)
  ) %>%
  filter(!is.na(Latitude), !is.na(Longitude), !is.na(Taxa)) %>%
  filter(Taxa %in% top_names)

# -----------------------------
# 2) Collapse to Site-Year 
#    (Average across replicates so each Site-Year is equally weighted)
# -----------------------------
relabund_siteyear <- relabund %>%
  group_by(Site, Year, Habitat, Latitude, Longitude, Taxa) %>%
  summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop")

# Convert to sf points
tax_top_sf <- relabund_siteyear %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

# Match CRS to map layer if needed
if (sf::st_crs(tax_top_sf) != sf::st_crs(moorea)) {
  tax_top_sf <- sf::st_transform(tax_top_sf, sf::st_crs(moorea))
}

# -----------------------------
# Plot theme helpers
# -----------------------------
mytheme <- theme(
  legend.position = "bottom",
  axis.title = element_blank(),
  legend.text = element_text(size = 12),
  legend.title = element_text(size = 12)
)

midpoint_for_taxon <- function(df) {
  rng <- range(df$Abundance, na.rm = TRUE)
  mn <- rng[1]; mx <- rng[2]
  if (!is.finite(mn) || !is.finite(mx) || mn == mx) return(mn)
  mn + (mx - mn) / 3
}

plot_taxon_map <- function(taxon, i) {
  tmp <- tax_top_sf %>% filter(Taxa == taxon)
  if (nrow(tmp) == 0) return(invisible(NULL))
  
  mid <- midpoint_for_taxon(tmp)
  
  p <- ggplot() +
    geom_sf(data = moorea, fill = "white", color = "black") +
    geom_sf(data = tmp, aes(color = Abundance), size = 2) +
    scale_color_gradient2(
      name = taxon,
      low = pal_light[i],
      mid = pal[i],
      high = pal_dark[i],
      midpoint = mid
    ) +
    guides(color = guide_colourbar(barwidth = 15)) +
    facet_wrap(~Year, ncol = 2) +
    theme_bw() + mytheme
  
  out_file <- file.path(
    map_dir,
    paste0("relabund_", taxa_level, "_", taxon, "_21_22_23_24.png")
  )
  
  ggsave(out_file, p, width = 8, height = 7, dpi = 600)
  invisible(p)
}

# -----------------------------
# 3) Make maps for each top taxon
# -----------------------------
purrr::walk2(top_names, seq_along(top_names), plot_taxon_map)

# (Optional) Save the mapped site-year table for reuse
readr::write_rds(
  relabund_siteyear,
  file.path(abund_dir, paste0("siteyear_relabund_", taxa_level, "_top", topn, "_21_22_23_24.rds")),
  compress = "xz"
)
