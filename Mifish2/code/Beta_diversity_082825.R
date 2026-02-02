## Set seed ----
set.seed(123)

## Load libraries ----
library(phyloseq)
library(microViz)
library(ggplot2)
library(ggpubr)
library(cowplot)
library(dplyr)
library(RColorBrewer)
library(sf)
library(scales)
library(vegan)

## Functions ----
pcoa.colors <- function(pcoa){
  min0 <- min(pcoa)
  rn0 <- diff(range(pcoa))
  scale.to.color <- function(x, min0, rn0){
    format.hexmode(round((x-min0)/rn0*255))
  }
  sc.out <- apply(pcoa, 2, scale.to.color, min0 = min0, rn0 = rn0)
  col0 <- apply(sc.out, 1, function(x) paste0("#", paste(x, collapse = "")))
  return(col0)
}

## Geospatial layers ----
moorea <- st_read('./project-data/map-data/moorea.shp')

## Theme ----
mytheme <- theme(legend.position="bottom",
                 axis.title.x = element_blank(),
                 axis.title.y = element_blank(),
                 legend.text=element_text(size=12),
                 legend.title=element_text(size=12))

## Parameters ----
#taxa_level <- "Family" 
taxa_level <- "Genus"   
dis <- "bray"

## Load phyloseq ----
physeq.nonrare <- readRDS("./data/physeq_norare_21_22_23-24.rds") %>%
  tax_glom(taxrank = taxa_level)

## Ordination: Bray PCoA ----
data.nonrare <- as(sample_data(physeq.nonrare), "data.frame")

# (novo) preparar objeto sem vazios e em abundância relativa
ps <- physeq.nonrare
ps <- prune_samples(sample_sums(ps) > 0, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))

# checagem rápida (opcional)
mat <- as(otu_table(ps_rel), "matrix")
if (taxa_are_rows(ps_rel)) mat <- t(mat)
stopifnot(all(is.finite(mat)), all(mat >= 0))

# ordinação com Bray em ps_rel
ord <- ordinate(ps_rel, method = "PCoA", distance = dis)

# use ps_rel também no plot
p1 <- plot_ordination(ps_rel, ord,
                      color = "Habitat",
                      shape = "Island_shore") +
  geom_point(size = 4, aes(shape = Island_shore)) +
  scale_color_manual(values = brewer.pal(6, "Set1")) +
  facet_wrap(~Year) +
  theme_bw()

ggsave(paste0('./plots/', taxa_level, '_pcoa_', dis, '_12S_21.22.23.24.png'),
       plot = p1, width = 10, height = 3)


## Map RGB from 3 PCoA axes ----

# Metadados do MESMO objeto usado na PCoA
meta <- as(sample_data(ps_rel), "data.frame")
meta$SampleID <- rownames(meta)

# Garante uma coluna 'Site' (se não existir, usa o próprio ID)
if (!"Site" %in% colnames(meta)) {
  meta$Site <- meta$SampleID
}

# Scores (eixos) da PCoA alinhados por SampleID
scores <- as.data.frame(ord$vectors[, 1:3, drop = FALSE])
scores$SampleID <- rownames(scores)
names(scores)[1:3] <- c("PCoA1","PCoA2","PCoA3")

# Inner join garante alinhamento 1:1 (só amostras presentes nos dois)
df <- dplyr::inner_join(meta, scores, by = "SampleID") %>%
  dplyr::filter(!is.na(Longitude), !is.na(Latitude)) %>%
  dplyr::mutate(hex = pcoa.colors(dplyr::select(., PCoA1, PCoA2, PCoA3))) %>%
  sf::st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

# (opcional) ver quem ficou de fora
# setdiff(rownames(meta), rownames(ord$vectors))

p2 <- ggplot() +
  geom_sf(data = moorea, fill = 'white', color = 'black') +
  geom_sf(data = df, aes(color = hex), size = 3, show.legend = FALSE, alpha = 0.75) +
  scale_colour_identity() +
  theme_bw() + mytheme +
  facet_wrap(~Year, ncol = 2) +
  labs(title = "PCoA RGB – Genus level")

ggsave(paste0('./maps/fish_', taxa_level,
              '_PCoA_', dis, '_RGB_21.22.23.24.png'),
       plot = p2, width = 14, height = 8, dpi = 1000)
