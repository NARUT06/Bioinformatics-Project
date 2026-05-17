############################################################
# TeamXX_Bioinformatics_Project.R (Corrected)
############################################################

library(ggplot2)
library(pwalign)
library(Biostrings)
library(pheatmap)

############################################################
# Problem 1: Transcriptomic Pipeline & Quality Control
############################################################

# Create raw count matrix
set.seed(123)
genes <- paste0("Gene", 1:5000)
samples <- paste0("Sample", 1:6)
counts <- matrix(sample(0:1000, 5000*6, replace=TRUE), nrow=5000, dimnames=list(genes, samples))

# Noise filtration
counts <- counts[rowSums(counts) >= 15, ]

# Introduce missing values
na_indices <- matrix(sample(length(counts), 5), ncol=1)
counts[na_indices] <- NA

# Replace NA with mean of replicates in same group
group <- rep(c("Control","Treated"), each=3)
for (i in 1:nrow(counts)) {
  for (j in 1:ncol(counts)) {
    if (is.na(counts[i,j])) {
      counts[i,j] <- mean(counts[i, group == group[j] & !is.na(counts[i,])])
    }
  }
}

# CPM normalization
total_reads <- colSums(counts)
cpm <- sweep(counts, 2, total_reads, "/") * 1e6

# Boxplots
par(mfrow=c(1,2))
boxplot(log2(counts+1), main="Raw counts (log2)", las=2)
boxplot(cpm, main="CPM normalized counts", las=2)

# Heatmap of top 50 genes
top_genes <- rownames(cpm)[1:50]
heatmap_data <- log2(cpm[top_genes, ] + 1)

# Replace any remaining NAs with 0 to prevent pheatmap errors
heatmap_data[is.na(heatmap_data)] <- 0

# Ensure annotation matches number of columns
annotation <- data.frame(Group=factor(group))
rownames(annotation) <- colnames(heatmap_data)

pheatmap(heatmap_data,
         cluster_rows=TRUE,
         cluster_cols=TRUE,
         annotation_col=annotation,
         main="Heatmap of top 50 genes (log2 CPM)")

############################################################
# Problem 2: Viral Variant & Sequence Integrity
############################################################

############################################################
# Problem 2: Viral Variant & Sequence Integrity
############################################################

WT_DNA <- "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
Variant_DNA <- "ATGGCCATTGTAATGAGCCGCTGAAAGGGTGCCCGATAG"

# Global alignment between WT and Variant
WT_seq <- DNAString(WT_DNA)
Var_seq <- DNAString(Variant_DNA)
alignment <- pairwiseAlignment(WT_seq, Var_seq, type = "global")
print(alignment) # Print alignment result and score

# Transcription: Convert WT DNA to RNA
WT_RNA <- chartr("T", "U", WT_DNA)
print(WT_RNA)

# Translation: Translate Variant DNA into amino acid sequence
Variant_AA <- translate(DNAString(Variant_DNA))
print(Variant_AA)

# GC Content: Calculate GC percentage for WT sequence
GC_content <- (nchar(gsub("[^GC]", "", WT_DNA)) / nchar(WT_DNA)) * 100 # Remove non-GC chars and measure what's left
print(paste("GC Content:", GC_content, "%"))

# Mutation report: Check for INTERNAL stop codon only (not the final stop)
aa_seq <- as.character(Variant_AA)
internal_aa <- strsplit(substr(aa_seq, 1, nchar(aa_seq) - 1), "")[[1]] # Exclude last codon before checking
if (any(internal_aa == "*")) {
  print("Truncated Protein Detected")
} else {
  print("Full Length Protein")
}

############################################################
# Problem 3: Proteomics Sparsity & Fold-Change Analysis
############################################################

proteins <- paste0("Protein", 1:800)
samples <- paste0("Sample", 1:6)
set.seed(456)
ms_data <- matrix(runif(800*6, 0, 1e5), nrow=800, dimnames=list(proteins, samples))
ms_data[sample(length(ms_data), 50)] <- NA

group <- rep(c("A","B"), each=3)

keep_proteins <- apply(ms_data, 1, function(x) {
  any(sum(!is.na(x[group=="A"])) >= 2, sum(!is.na(x[group=="B"])) >= 2)
})
ms_data <- ms_data[keep_proteins, ]

min_val <- min(ms_data, na.rm=TRUE)
ms_data[is.na(ms_data)] <- min_val / 5

ms_scaled <- t(scale(t(ms_data)))
FC <- rowMeans(ms_data[, group=="B"]) / rowMeans(ms_data[, group=="A"])

df <- data.frame(
  Protein = rownames(ms_data),
  GroupA = rowMeans(ms_data[, group=="A"]),
  GroupB = rowMeans(ms_data[, group=="B"]),
  FoldChange = FC
)

ggplot(df, aes(x=GroupA, y=GroupB, color=FoldChange)) +
  geom_point() +
  scale_color_gradient(low="blue", high="red") +
  theme_minimal() +
  labs(title="Proteomics Fold Change Scatter Plot",
       x="Group A mean intensity",
       y="Group B mean intensity",
       color="Fold Change")

top_fc <- head(df[order(-df$FoldChange), ], 10)
ggplot(top_fc, aes(x=reorder(Protein, FoldChange), y=FoldChange)) +
  geom_bar(stat="identity", fill="steelblue") +
  coord_flip() +
  labs(title="Top 10 Proteins by Fold Change",
       x="Protein",
       y="Fold Change") +
  theme_minimal()

############################################################
# End of Project Script
############################################################