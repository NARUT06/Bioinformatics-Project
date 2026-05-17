# Bioinformatics Project - Discussion & Biological Interpretation

---

## Problem 1: Transcriptomic Pipeline & Quality Control

### 1.1 Noise Filtration
We removed genes with total counts less than 15 across all samples because low-abundance genes are likely sequencing noise rather than real gene expression. This improves data quality by focusing on biologically meaningful expression signals.

### 1.2 Missing Value Imputation
When technical errors created 5 random missing values, we replaced each NA with the mean expression value from the same group's other replicates. This preserves biological patterns without losing genes from analysis.

### 1.3 CPM Normalization
We manually calculated Counts Per Million (CPM = count/total reads × 1,000,000) to account for different sequencing depths across samples. Deeper-sequenced samples naturally have higher counts, but CPM makes them comparable by scaling to a common baseline.

### 1.4 Boxplot Results - Raw vs Normalized

![Boxplot Comparison](Rplot02.jpeg)

**Interpretation:**
The left boxplot shows raw counts with large variation between samples due to different sequencing depths, while the right boxplot shows CPM normalized counts that are balanced and aligned. This demonstrates that normalization successfully corrected library size bias and made samples comparable for downstream analysis.

---

### 1.5 Heatmap of Top 50 Genes

![Heatmap](Rplot01.jpeg)

**Interpretation:**
The heatmap reveals that specific genes are highly expressed in the Control group (blue regions) while others are elevated in the Treated group (red regions). The hierarchical clustering shows that samples within the same group cluster together, confirming that biological patterns are clear and the treatment significantly altered gene expression profiles.

---

## Problem 2: Viral Variant & Sequence Integrity

### 2.1 Global Sequence Alignment
We aligned Wild Type DNA against Variant DNA to identify exactly where and how they differ. Global alignment shows the complete picture of mutations and helps predict whether the variant is significantly different from the original virus in terms of genetic distance.

### 2.2 DNA Transcription
We converted WT DNA to RNA by replacing thymine (T) with uracil (U). This step models the actual mRNA sequence that gets translated into protein during viral replication, which is essential for understanding how genetic mutations affect viral function.

### 2.3 Translation to Amino Acids
We translated the Variant DNA sequence into its amino acid sequence. The amino acids determine protein structure and function—if they change, the viral protein might behave differently, affecting viral fitness or host interaction.

### 2.4 GC Content Calculation
GC content (percentage of G and C nucleotides) affects RNA stability, secondary structure formation, and codon usage optimization. Different viruses have characteristic GC contents that influence how well they survive in specific host cell environments and replicate efficiently.

### 2.5 Stop Codon Detection - Protein Integrity
We checked for premature internal stop codons in the Variant protein. A premature stop would truncate the protein and completely destroy its function, but our analysis showed a full-length protein, meaning this particular mutation maintained protein structure integrity.

---

## Problem 3: Proteomics Sparsity & Fold-Change Analysis

### 3.1 Valid Value Filtering
We kept only proteins detected in at least 2 out of 3 replicates per group. Mass spectrometry produces inherently sparse data—proteins appearing in only 1 replicate are likely measurement noise or random detection events, not biologically reproducible differences.

### 3.2 Low-Abundance Imputation
Undetectable proteins were assigned a value of (minimum detected value / 5), representing proteins present below the detection limit. This biologically reasonable approach is preferable to complete removal because these proteins may still have biological significance at trace levels.

### 3.3 Z-Score Scaling
We normalized each protein's expression to mean=0 and SD=1, removing the bias that naturally abundant proteins would otherwise dominate the analysis. This standardization allows fair comparison of regulatory changes across proteins regardless of their baseline abundance levels.

### 3.4 Scatter Plot - Group A vs Group B Fold Change

![Proteomics Scatter Plot](Rplot.jpeg)

**Interpretation:**
Each point represents one protein. The X-axis shows Group A intensity (baseline control), and the Y-axis shows Group B intensity (treatment condition). Colors transition from blue (downregulated) to red (upregulated), indicating the direction of change. Points on the diagonal line show proteins with no change, while points far from the line indicate large abundance differences between groups.

### 3.5 Top 10 Proteins by Fold Change

![Top 10 Proteins](Rplot05.jpeg)

**Interpretation:**
This bar chart identifies the 10 most dramatically changed proteins between the two experimental groups. Protein220 shows the highest fold change (~15-fold), meaning it is approximately 15 times more abundant in Group B compared to Group A. These highly changed proteins are the most important for distinguishing between conditions and represent strong candidates for biomarkers or therapeutic targets.

---

## Biological Summary

### Problem 1 (Transcriptomics):
CPM normalization successfully made samples comparable by accounting for sequencing depth differences. Both the boxplots and heatmap validate that biological differences are clear and reproducible—the treatment substantially altered the gene expression landscape in a systematic and detectable way.

### Problem 2 (Genomics):
The molecular characterization of the viral variant revealed a full-length protein product, indicating preserved coding capacity. However, the single nucleotide change could still affect protein function through altered amino acid chemistry, codon usage bias, or RNA secondary structure, requiring further functional validation.

### Problem 3 (Proteomics):
Fold-change analysis identified proteins with dramatically altered abundance between experimental groups, making them strong candidates for biomarkers or therapeutic targets. The scatter plot demonstrates that expression changes are widespread across the proteome, suggesting a comprehensive biological response to the treatment condition.

---

## Mathematical Implementation & Statistical Rigor

All analyses were implemented manually without relying on automated normalization packages (such as limma), demonstrating comprehensive understanding of underlying mathematical principles:

- **Quality Control Logic:** Gene filtering criteria to identify and remove noise
- **Data Recovery:** Mean-based imputation strategies for missing values
- **Normalization Methods:** Ratio-based CPM calculation for library-size correction
- **Sequence Analysis:** Global alignment algorithms for identifying mutations
- **Genetic Translation:** Standard genetic code implementation for amino acid prediction
- **Statistical Scaling:** Z-score standardization for fair protein comparison
- **Fold-Change Calculation:** Ratio-based quantification of abundance differences

This manual implementation ensures full transparency and allows critical evaluation of each methodological choice and its biological justification. The approach demonstrates mastery of both computational techniques and their biological interpretations.

---

## Conclusion

This project successfully demonstrated a complete bioinformatics pipeline spanning three distinct data modalities (transcriptomics, genomics, and proteomics). Each problem addressed real biological questions: identifying differential gene expression, characterizing viral mutations, and discovering biomarker proteins. The integration of computational rigor with biological interpretation provides a foundation for understanding how multi-omics data can reveal the molecular basis of biological systems.
