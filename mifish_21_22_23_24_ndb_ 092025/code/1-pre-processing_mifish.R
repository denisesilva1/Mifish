
# #load libraries ---------------------------------------------------------

if ("package:ggtree" %in% search()) detach("package:ggtree", unload = TRUE, character.only = TRUE)
if ("package:tidytree" %in% search()) detach("package:tidytree", unload = TRUE, character.only = TRUE)
if ("package:treeio" %in% search()) detach("package:treeio", unload = TRUE, character.only = TRUE)



library(qiime2R)
library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(gridExtra)
library(vegan)
library(decontam)
library(data.table)




# Fix the taxanomic order -------------------------------------------------
tax_mifish_21_22_23_24 <- read_qza('./mifish_21_22_23_24_inputfiles/mifish_21_22_23_24-tax.qza')$data

head(tax_mifish_21_22_23_24)

#Check the column names
colnames(tax_mifish_21_22_23_24)

str(tax_mifish_21_22_23_24)

#Remove "d_Eukaryota;" from Taxon column
tax_mifish_21_22_23_24$Taxon <- gsub("^d_Eukaryota;", "", tax_mifish_21_22_23_24$Taxon)

# Check the removal
head(tax_mifish_21_22_23_24)

# Separate Taxonomic Levels into Distinct Columns
tax_mifish_21_22_23_24_cleaned <- tax_mifish_21_22_23_24 %>%
  separate(Taxon, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species),
                ~ gsub("^[a-z]_", "", .))) %>%
  select(-Confidence) %>%
  mutate(across(everything(), ~ str_trim(.)))

#Check the table after separation
head(tax_mifish_21_22_23_24_cleaned)

write.table(tax_mifish_21_22_23_24_cleaned,
            file = "./mifish_21_22_23_24_inputfiles/tax_mifish_21_22_23_24_cleaned.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

list.files("./mifish_21_22_23_24_inputfiles/")


# Prepare the Phyloseq Object ---------------------------------------------
# Load the Feature Table (OTU/ASV)
feature_table <- read_qza('./mifish_21_22_23_24_inputfiles/mifish_21_22_23_24-table.qza')$data

# Load the phylogenetic tree
tree <- read_qza('./mifish_21_22_23_24_inputfiles/mifish_21_22_23_24-rooted-tree.qza')$data

# Load the metadata
metadata <- fread("./mifish_21_22_23_24_inputfiles/metadata_mifish_21_22_23_24.csv",
                  sep = ",", quote = "")

# Convert to data.frame
metadata <- as.data.frame(metadata)

# Use the first column as rownames (Sample IDs)
rownames(metadata) <- metadata[,1]

# Remove the first column since it's now the rownames
metadata <- metadata[,-1]

# Convert to phyloseq sample_data
metadata <- sample_data(metadata)

# Check
dim(metadata) #Number of samples and variables
head(rownames(metadata)) #First sample-ids

#Load the Taxonomy Table Directly from the .TSV File

tax_table <- fread("./mifish_21_22_23_24_inputfiles/tax_mifish_21_22_23_24_cleaned.tsv", sep = "\t", header = TRUE)

#Transform the Taxonomy Table into Phyloseq Format
tax_matrix <- as.matrix(tax_table[, -1])  # Remove the column Feature.ID
rownames(tax_matrix) <- tax_table$Feature.ID
tax <- tax_table(tax_matrix)

#Create the Phyloseq Object
physeq <- phyloseq(otu_table(feature_table, taxa_are_rows = TRUE),
                   tax,
                   phy_tree(tree),
                   sample_data(metadata))

physeq
#14387 taxa and 790 samples

#////////////////////////////////////////////

# Create dataframe with all samples and their total reads
reads_df <- data.frame(
  SampleID = sample_names(physeq),
  Reads = sample_sums(physeq)
) %>%
  arrange(desc(Reads))

# View the first few samples
head(reads_df)

# Define the list of samples you want to remove
samples_to_remove <- c("8A_23", "155A_23", "OPU_1-A")

# Check if these samples exist in your dataset
reads_df %>% filter(SampleID %in% samples_to_remove)

# Create a new phyloseq object without those samples
physeq_filtered <- prune_samples(!(sample_names(physeq) %in% samples_to_remove), physeq)
#14387 taxa and 788 samples


# Filter the phyloseq object ----------------------------------------------

#Remove unassigned reads 
physeq_filtered <- subset_taxa(physeq_filtered, Kingdom != "Unassigned") #14387 taxa and 790 samples
physeq_filtered <- subset_taxa(physeq_filtered, Kingdom != "Bacteria") #14387 taxa and 790 samples


#///////////////////////////////////////////////

# Calculate total reads per taxon (ASV)
# taxa_read_sums <- taxa_sums(physeq_filtered)
# 
# # Identify singletons (ASVs appearing only once across all samples)
# singleton_taxa <- names(taxa_read_sums[taxa_read_sums == 1])
# 
# # Check how many singletons there are
# length(singleton_taxa)
# 
# # View the first few singletons
# head(singleton_taxa)
# 
# # Extract taxonomy table
# tax_table_df <- as.data.frame(tax_table(physeq_filtered))
# 
# # Show the taxonomy for the singleton ASVs
# singleton_taxonomy <- tax_table_df[rownames(tax_table_df) %in% singleton_taxa, ]
# 
# # View a preview
# head(singleton_taxonomy)
# 
# #Convert OTU table to data frame
# otu_df <- as.data.frame(otu_table(physeq_filtered))
# 
# # Transpose if taxa are columns (this ensures rows = taxa, columns = samples)
# if(!taxa_are_rows(physeq_filtered)) otu_df <- t(otu_df)
# 
# # Subset the OTU table to include only the singleton ASVs
# singleton_abund <- otu_df[rownames(otu_df) %in% singleton_taxa, ]
# 
# # For each singleton ASV, identify the samples where it has a count > 0
# singleton_presence <- apply(singleton_abund, 1, function(x) colnames(singleton_abund)[x > 0])
# 
# # Convert the list to a tidy data frame
# singleton_map <- data.frame(
#   ASV = names(singleton_presence),
#   Sample = unlist(singleton_presence)
# )
# 
# singleton_full_info <- cbind(
#   singleton_taxonomy[rownames(singleton_taxonomy) %in% singleton_map$ASV, ],
#   Sample = singleton_map$Sample[match(rownames(singleton_taxonomy), singleton_map$ASV)]
# )

#///////////////////////////////////////////////////////////////////////////

# Library size BEFORE removal contaminants ----------------
sample.data <- as(sample_data(physeq_filtered), "data.frame")
sample.data$LibrarySize <- sample_sums(physeq_filtered)
sample.data <- sample.data[order(sample.data$LibrarySize),]
sample.data$Index <- seq(nrow(sample.data))

dev.off()

#visualize library size 
ggplot() +
  geom_point(data = sample.data, 
             aes(x=Index, y=LibrarySize)) +
  theme_bw() +
  ggtitle("Library size BEFORE removal contaminants and singletons")


#Remove singletons
physeq_filtered <- prune_taxa(taxa_sums(physeq_filtered) > 1, physeq_filtered) #14305 taxa and 788 samples  (82 singletons were removed)

# Decontamination ----------------------------------------------------
# Remove contaminants and negative controls 
# Extract sample data directly from physeq
sd <- as.data.frame(sample_data(physeq_filtered))
sd$sample_type <- tolower(trimws(sd$sample_type))

# Identify negative controls
is.neg <- sd$sample_type == "negative control"

# Run decontam
contam_prev <- isContaminant(physeq_filtered, method = "prevalence",
                             neg = is.neg, threshold = 0.5)

contam_taxa <- rownames(contam_prev)[contam_prev$contaminant]
physeq_filtered <- prune_taxa(!taxa_names(physeq_filtered) %in% contam_taxa, physeq_filtered) #14305 taxa and 788 samples (no contamination taxa)

# Remove negative and positive controls
physeq_filtered <- prune_samples(!is.neg, physeq_filtered) #14334 taxa and 772 samples
positive_samples <- rownames(sd)[sd$sample_type == "positive control"]
physeq_filtered <- prune_samples(!(sample_names(physeq_filtered) %in% positive_samples), physeq_filtered) #14334 taxa and 767 samples

#Library size AFTER removal contaminants and singletons ----------------
sample.data <- as(sample_data(physeq_filtered), "data.frame")
sample.data$LibrarySize <- sample_sums(physeq_filtered)
sample.data <- sample.data[order(sample.data$LibrarySize),]
sample.data$Index <- seq(nrow(sample.data))

ggplot() +
  geom_point(data = sample.data, aes(x=Index, y=LibrarySize)) +
  theme_bw() +
  ggtitle("Library size AFTER removal contaminants and singletons")

# Save cleaned phyloseq
saveRDS(physeq_filtered, "./data/physeq.rds")

# Summarize
print(microbiome::summarize_phyloseq(physeq_filtered))

#Total reads = 13143719
# Max. number of reads = 87304
#Avg reads/sample = 17091.9622886866
#Min No. of reads = 0
#Sparsity = 0.998445410559124


# Make two finalized phyloseq objects, one non-rarefied and one rarified -------
#Phyloseq non-rarefied
write_rds(physeq_filtered, file = "./data/physeq_21_22_23_24_nonrare.rds")

#Make a rarefied phyloseq object for alpha diversity analyses
otu <- otu_table(physeq_filtered)
class(otu) <- "matrix"
otu <- t(otu)
rarecurve(otu, step=50, label = F)
abline(v = 5000, col = 'red')

summary(rowSums(otu_table(physeq_filtered)))

#Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#0.0    196.0    416.5    917.0    893.0 304145.0 

sample_sums(physeq_filtered) 

physeq_rare <- 
  rarefy_even_depth(physeq_filtered, 
                    sample.size = 5000, 
                    rngseed = 1020) #Set seed to be reproducible


write_rds(physeq_rare, file = "./data/physeq_21_22_23_24_rare.rds")


##Export the raw otu and taxonomy file for use in downstream analyses
otu <- otu_table(physeq_filtered)
tax <- tax_table(physeq_filtered)
otu.rare <- otu_table(physeq_rare)
tax.rare <- tax_table(physeq_rare)
write.csv(otu, "./data/mifish_21_22_23_24-asv-table.csv", row.names = F)
write.csv(tax, "./data/mifish_21_22_23_24-tax-table.csv", row.names = F)
write.csv(otu, "./data/mifish_21_22_23_24-rarefied-asv-table.csv", row.names = F)
write.csv(tax, "./data/mifish_21_22_23_24-rarefied-tax-table.csv", row.names = F)


# Identify outliers -------------------------------------------------------

ggplot(data.frame(Reads = sample_sums(physeq_rare)), aes(x = "", y = Reads)) +
  geom_boxplot() +
  geom_jitter(width = 0.1, alpha = 0.5) +
  ylab("Number of Reads") +
  theme_minimal()

reads <- sample_sums(physeq_rare)

# Calculation of Quartiles and Interquartile Range (IQR)
q1 <- quantile(reads, 0.25)
q3 <- quantile(reads, 0.75)
iqr <- q3 - q1

# Limits to identify outliers
upper_limit <- q3 + 1.5 * iqr
lower_limit <- q1 - 1.5 * iqr

# Identify which samples are outliers 
outliers <- reads[reads > upper_limit | reads < lower_limit]
print(outliers) # any outliers

