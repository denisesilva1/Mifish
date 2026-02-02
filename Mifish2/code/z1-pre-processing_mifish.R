# ============================================================
# MiFish 2021–2024: QIIME2 -> phyloseq -> cleaning -> rarefaction
# Domain is dropped (phyloseq typically uses Kingdom..Species)
# ============================================================

# -----------------------------
# Libraries
# -----------------------------
library(qiime2R)
library(phyloseq)
library(tidyverse)   # dplyr, tidyr, ggplot2, readr, stringr, tibble
library(data.table)  # fread
library(decontam)
library(microbiome)
library(vegan)

# -----------------------------
# Paths & parameters
# -----------------------------
in_dir  <- "./mifish_21_22_23_24_inputfiles"
out_dir <- "./data"

tax_qza   <- file.path(in_dir, "mifish_21_22_23_24-tax.qza")
table_qza <- file.path(in_dir, "mifish_21_22_23_24-table.qza")
tree_qza  <- file.path(in_dir, "mifish_21_22_23_24-rooted-tree.qza")
meta_csv  <- file.path(in_dir, "metadata_mifish_21_22_23_24.csv")

tax_tsv   <- file.path(in_dir, "tax_mifish_21_22_23_24_cleaned.tsv")

samples_to_remove <- c("8A_23", "155A_23", "OPU_1-A", "CG1_23", "Gump_23")

min_reads_rarefy <- 1500
rng_seed <- 1020

# -----------------------------
# Helpers
# -----------------------------

# Drop samples by ID
drop_samples <- function(ps, drop_ids) {
  prune_samples(!(sample_names(ps) %in% drop_ids), ps)
}

# Drop taxa by Kingdom values (no NSE scoping issues)
drop_taxa_by_kingdom <- function(ps, kingdoms_to_drop = c("Unassigned", "Bacteria")) {
  tt <- as(tax_table(ps), "matrix")
  
  if (!("Kingdom" %in% colnames(tt))) {
    stop("No 'Kingdom' column found in tax_table(ps). Columns are: ",
         paste(colnames(tt), collapse = ", "))
  }
  
  keep_taxa <- !(tt[, "Kingdom"] %in% kingdoms_to_drop)
  prune_taxa(keep_taxa, ps)
}


# Library size plot
plot_library_size <- function(ps, title) {
  df <- as(sample_data(ps), "data.frame") %>%
    rownames_to_column("SampleID") %>%
    mutate(LibrarySize = sample_sums(ps)) %>%
    arrange(LibrarySize) %>%
    mutate(Index = row_number())
  
  ggplot(df, aes(Index, LibrarySize)) +
    geom_point() +
    theme_bw() +
    labs(title = title, x = NULL, y = "Reads")
}

# Clean QIIME2 taxonomy:
# - Drop Domain positionally (first token before the first ';')
# - Split remaining into Kingdom..Species
# - Strip rank prefixes like k_, p_, c_, ...
clean_taxonomy_drop_domain <- function(tax_df) {
  tax_df %>%
    mutate(
      Taxon = as.character(Taxon),
      # drop Domain rank (first token)
      Taxon = sub("^[^;]+;", "", Taxon)
    ) %>%
    tidyr::separate(
      Taxon,
      into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
      sep = ";",
      fill = "right"
    ) %>%
    mutate(across(
      Kingdom:Species,
      ~ stringr::str_trim(stringr::str_remove(.x, "^[a-z]_"))
    )) %>%
    select(-Confidence)
}

# -----------------------------
# 1) Load & clean taxonomy
# -----------------------------
tax_raw <- read_qza(tax_qza)$data

tax_clean <- clean_taxonomy_drop_domain(tax_raw)

# Save cleaned taxonomy table (optional but useful for debugging/reuse)
readr::write_tsv(tax_clean, tax_tsv)

# Build phyloseq taxonomy object
tax_mat <- tax_clean %>%
  column_to_rownames("Feature.ID") %>%
  as.matrix()

tax_ps <- phyloseq::tax_table(tax_mat)

# -----------------------------
# 2) Load feature table, tree, metadata
# -----------------------------
feature_table <- read_qza(table_qza)$data
tree <- read_qza(tree_qza)$data

meta <- fread(meta_csv, sep = ",", quote = "") %>%
  as.data.frame() %>%
  tibble::as_tibble()

# First column = sample IDs -> rownames (common QIIME2 pattern)
meta <- meta %>%
  tibble::column_to_rownames(var = names(meta)[1])

# Normalize sample type column name if needed
# (supports sample_type or Sample_type or SAMPLE_TYPE, etc.)
if (!("sample_type" %in% colnames(meta))) {
  st_col <- names(meta)[tolower(names(meta)) == "sample_type"]
  if (length(st_col) == 1) {
    colnames(meta)[colnames(meta) == st_col] <- "sample_type"
  }
}

meta_ps <- sample_data(meta)

# -----------------------------
# 3) Create phyloseq object
# -----------------------------
ps <- phyloseq(
  otu_table(feature_table, taxa_are_rows = TRUE),
  tax_ps,
  phy_tree(tree),
  meta_ps
)

ps
# Expect ~14387 taxa and ~790 samples (your numbers may vary slightly)

# -----------------------------
# 4) Remove specific samples + obvious non-target taxa
# -----------------------------
# Check sample read totals (optional)
reads_df <- tibble(
  SampleID = sample_names(ps),
  Reads = sample_sums(ps)
) %>% arrange(desc(Reads))

print(reads_df %>% filter(SampleID %in% samples_to_remove))

ps <- ps %>%
  drop_samples(samples_to_remove) %>%
  drop_taxa_by_kingdom(c("Unassigned", "Bacteria"))

ps

# -----------------------------
# 5) Library size BEFORE decontam/singletons
# -----------------------------
print(plot_library_size(ps, "Library size BEFORE removal of contaminants & singletons"))

# -----------------------------
# 6) Remove singletons
# -----------------------------
ps <- prune_taxa(taxa_sums(ps) > 1, ps)

# -----------------------------
# 7) Decontamination (prevalence)
# -----------------------------
sd <- as(sample_data(ps), "data.frame") %>%
  mutate(sample_type = tolower(trimws(sample_type)))

# Identify negative controls
is_neg <- sd$sample_type == "negative control"

contam_prev <- isContaminant(
  ps,
  method = "prevalence",
  neg = is_neg,
  threshold = 0.5
)

contam_taxa <- rownames(contam_prev)[contam_prev$contaminant]
ps <- prune_taxa(!(taxa_names(ps) %in% contam_taxa), ps)

# Remove negative + positive controls
sd2 <- as(sample_data(ps), "data.frame") %>%
  mutate(sample_type = tolower(trimws(sample_type)))

neg_ids <- rownames(sd2)[sd2$sample_type == "negative control"]
pos_ids <- rownames(sd2)[sd2$sample_type == "positive control"]

ps <- drop_samples(ps, c(neg_ids, pos_ids))

ps

# -----------------------------
# 8) Library size AFTER decontam/singletons
# -----------------------------
print(plot_library_size(ps, "Library size AFTER removal of contaminants & singletons"))

# Save cleaned phyloseq
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
saveRDS(ps, file.path(out_dir, "physeq.rds"))

print(microbiome::summarize_phyloseq(ps))

# -----------------------------
# 9) Save non-rarefied + create rarefied object
# -----------------------------
readr::write_rds(ps, file.path(out_dir, "physeq_21_22_23_24_nonrare.rds"),
                 compress = 'xz')

# Rarefaction curve (vegan)
otu_mat <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)
vegan::rarecurve(otu_mat, step = 50, label = FALSE)
abline(v = min_reads_rarefy)

# Rarefy
ps_rare <- rarefy_even_depth(
  ps,
  sample.size = min_reads_rarefy,
  rngseed = rng_seed
)

readr::write_rds(ps_rare, file.path(out_dir, "physeq_21_22_23_24_rare.rds"),
                 compress = 'xz')

# -----------------------------
# 10) Export OTU + taxonomy (raw and rarefied)
# -----------------------------
otu_raw  <- as(otu_table(ps), "matrix")
tax_raw2 <- as(tax_table(ps), "matrix")

otu_rare <- as(otu_table(ps_rare), "matrix")
tax_rare <- as(tax_table(ps_rare), "matrix")

write.csv(otu_raw,  file.path(out_dir, "mifish_21_22_23_24-asv-table.csv"), row.names = FALSE)
write.csv(tax_raw2, file.path(out_dir, "mifish_21_22_23_24-tax-table.csv"), row.names = FALSE)

# NOTE: these now correctly use the rarefied objects
write.csv(otu_rare, file.path(out_dir, "mifish_21_22_23_24-rarefied-asv-table.csv"), row.names = FALSE)
write.csv(tax_rare, file.path(out_dir, "mifish_21_22_23_24-rarefied-tax-table.csv"), row.names = FALSE)

# -----------------------------
# 11) Outliers (do this BEFORE rarefaction if you want read-depth outliers)
# -----------------------------
reads <- sample_sums(ps)

ggplot(tibble(Reads = reads), aes(x = "", y = Reads)) +
  geom_boxplot() +
  geom_jitter(width = 0.1, alpha = 0.5) +
  ylab("Number of Reads") +
  theme_minimal()

q1 <- quantile(reads, 0.25)
q3 <- quantile(reads, 0.75)
iqr <- q3 - q1

upper_limit <- q3 + 1.5 * iqr
lower_limit <- q1 - 1.5 * iqr

outliers <- reads[reads > upper_limit | reads < lower_limit]
print(outliers)

reads_df <- tibble(Reads = sample_sums(ps)) %>%
  filter(Reads > 0)

ggplot(reads_df, aes(x = "", y = Reads)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.4) +
  scale_y_log10() +
  ylab("Reads per sample (log10)") +
  xlab(NULL) +
  theme_minimal()


