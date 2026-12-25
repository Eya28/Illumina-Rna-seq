---
title: "Bulk RNA-seq Differential Expression and Pathway Enrichment Pipeline"
format: html
editor: visual
---

## Library loading


```{r}
# installation of packages after the problem
load_or_install <- function(pkgs_cran = character(), pkgs_bioc = character()) {
  # CRAN
  cran_missing <- pkgs_cran[!vapply(pkgs_cran, requireNamespace, logical(1), quietly = TRUE)]
  if (length(cran_missing)) {
    install.packages(cran_missing, dependencies = TRUE)
  }

  # Bioconductor
  bioc_missing <- pkgs_bioc[!vapply(pkgs_bioc, requireNamespace, logical(1), quietly = TRUE)]
  if (length(bioc_missing)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(bioc_missing, ask = FALSE, update = FALSE)
  }

  invisible(list(cran_missing = cran_missing, bioc_missing = bioc_missing))
}

## Minimal for the current tasks
needed_cran <- c("pheatmap", "tidyverse")          
needed_bioc <- c("DESeq2", "apeglm", "AnnotationDbi", "org.Hs.eg.db", "biomaRt")

load_or_install(pkgs_cran = needed_cran, pkgs_bioc = needed_bioc)


library(DESeq2)
library(pheatmap)
library(tidyverse)      
library(apeglm)         
library(AnnotationDbi)
library(org.Hs.eg.db)
library(biomaRt)

```



## Input file locations

```{r}
bam_dir <- "path/to/BAM_files"   # <-- set to the folder containing your .bam files
gtf_file <- "path/to/gencode.v49.annotation.gtf.gz"   # <-- set to your GTF annotation   
out_dir  <- "path/to/output"   # <-- set to your output folder
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
```

## Clean names

```{r}
bam_files <- list.files(bam_dir, pattern="\\.bam$", full.names=TRUE)
stopifnot(length(bam_files) > 0)

# Expected raw file naming: <LINE>_<CONDITION>_<replicate>.bam
# (a date prefix and/or aligner suffix such as "star_map_sort" is tolerated and stripped)
clean_name <- function(x){
  x <- basename(x)
  x <- sub("\\.bam$", "", x)
  x <- sub("^\\d{4}-", "", x) 
  x <- gsub("[-_ ]?star[-_ ]?map_sort$", "", x, ignore.case = TRUE)
  x <- gsub("[[:space:]]+", "_", x)  
  x <- gsub("-", "_", x)
  x <- gsub("\\.+", "_", x) 
  x <- gsub("__+", "_", x)
  x
}
sample_id <- vapply(bam_files, clean_name, character(1))
stopifnot(length(unique(sample_id)) == length(sample_id))

#just to check if names are well written
check_names <- data.frame(
  original = basename(bam_files),
  cleaned  = sample_id,
  stringsAsFactors = FALSE
)
View(check_names)
```

## Metadata

```{r}
extract_meta <- 
  function(s){
  # Expected sample naming convention (after clean_name):
  #   <LINE>_<CONDITION>_<replicate>, e.g. LINE_A_CONDITION_A_1
  cell_line <- sub("_.*$", "", s)
  genotype  <- ifelse(grepl("CONDITION_A", s, ignore.case=TRUE), "CONDITION_A",
                      ifelse(grepl("CONDITION_B", s, ignore.case=TRUE), "CONDITION_B", "OTHER"))
  rep <- sub(".*_([0-9]+[a-zA-Z]?)$", "\\1", s)
  if(rep == s) rep <- NA_character_
  data.frame(sample_id=s, cell_line, genotype, replicate=rep, stringsAsFactors=FALSE)
}
meta <- do.call(rbind, lapply(sample_id, extract_meta))
row.names(meta) <- meta$sample_id

print(meta)
dim(meta)
```

## Read counting and filtering

```{r}
# just to know if it's stranded or not 
for (strand in 0:2) {
  fc_test <- featureCounts(
    files = bam_files,
    annot.ext = gtf_file,
    isGTFAnnotationFile = TRUE,
    isPairedEnd = FALSE,     # toi = single-end
    strandSpecific = strand,
    nthreads = 4
  )
  cat("strandSpecific =", strand,
      " -> assigned reads:", sum(fc_test$counts), "\n")
}

#which DNA strand the read originally came from? 
#strandSpecific = 0  -> assigned reads: 169984696 
#strandSpecific = 1  -> assigned reads: 26011032
#strandSpecific = 2  -> assigned reads: 169507276 
#RNA-Seq n’est pas directionnel → non-stranded strandSpecific = 0)
```

```{r}
is_paired <- FALSE
strand_mode <- 0

fc <- featureCounts(files=bam_files,
                    annot.ext=gtf_file,
                    isGTFAnnotationFile=TRUE,
                    GTF.featureType="exon",
                    GTF.attrType="gene_id",
                    isPairedEnd=is_paired,
                    strandSpecific=strand_mode,
                    nthreads = max(1, parallel::detectCores()-1))

counts <- fc$counts
colnames(counts) <- sample_id
counts <- as.matrix(counts)
storage.mode(counts) <- "integer"
gene_sums <- rowSums(counts)



-----------------------------------------------------------------------------------------------
# to calculate the cut-off point of reads per gene to avoid noise: 
# Calculate total reads per gene across all samples
#gene_sums <- rowSums(counts)
#summary(gene_sums)


# Add a log10 scale version 
#hist(log10(gene_sums + 1), 
   #  breaks = 100, 
    # main = "log10(Total reads per gene)",
   #  xlab = "log10(reads + 1)",
     #col = "orange",
    # border = "white")
#filter out genes with fewer than 10 total reads across all samples, because:Below that, counts are dominated by noise.Above that, we are capturing real expression.




-------------------------------------------------------------------------------------
                     # Calculate total reads per gene across all samples to know the value of the cut-off:
#gene_sums <- rowSums(counts)

# Define thresholds you want to compare
#utoffs <- c(0, 5, 10, 20, 50, 100) 

# Calculate how many genes remain after each cutoff
#enes_kept <- sapply(cutoffs, function(x) sum(gene_sums >= x))

# Combine results in a data frame#
#utoff_summary <- data.frame(
#cutoff = cutoffs,
#Genes_Kept = genes_kept,
#Genes_Removed = length(gene_sums) - genes_kept) 
---------------------------------------------------------------------------------------



keep <- gene_sums >= 10
counts <- counts[keep, , drop = FALSE]

all_ok <- all(rowSums(counts) >= 10)
cat("All rows now have total >= 10 ? ", all_ok, "\n")
write.csv(counts, file.path(out_dir,"gene_counts_final.csv"))

# initial number of genes: 78691, after filtering: 63500 (diff: 15191)  

meta <- meta[colnames(counts), ] #each column of the count matrix matches the correct metadata row before DESeq2.
all(rownames(meta) == colnames(counts))

```

## Comparison 1: CONDITION_B vs CONDITION_A (six cell lines)

```{r}
group_a_lines  <- c("LINE_A","LINE_B","LINE_C")
group_b_lines <- c("LINE_D","LINE_E","LINE_F")

# only the samples I want: CONDITION_A from group_a_lines, CONDITION_B from group_b_lines
sel_wt  <- meta$cell_line %in% group_a_lines  & meta$genotype == "CONDITION_A"
sel_mut <- meta$cell_line %in% group_b_lines & meta$genotype == "CONDITION_B"
sel <- sel_wt | sel_mut

counts_g1 <- counts[, sel]
meta_g1   <- droplevels(meta[sel, ])

# sanity checks
stopifnot(identical(colnames(counts_g1), rownames(meta_g1)))
table(meta_g1$cell_line, meta_g1$genotype)  

meta_g1$group <- ifelse(meta_g1$genotype == "CONDITION_A", "CONDITION_A", "CONDITION_B")
meta_g1$group <- factor(meta_g1$group, levels = c("CONDITION_A","CONDITION_B"))




# DESeq2 dataset
dds_g1 <- DESeqDataSetFromMatrix(
  countData = counts_g1,
  colData   = meta_g1,
  design    = ~ group
)


# CONDITION_A the reference 
dds_g1$group <- relevel(dds_g1$group, ref = "CONDITION_A")

# DE
dds_g1 <- DESeq(dds_g1)

res_g1 <- results(dds_g1, contrast = c("group","CONDITION_B","CONDITION_A"), alpha = 0.10)
#res_g1 <- lfcShrink(dds_g1, coef = "group_CONDITION_B_vs_CONDITION_A", type = "apeglm")
res_g1 <- na.omit(res_g1) # to remove missing values  
summary(res_g1)


```

### Gene ID to symbol conversion

```{r}
res_g1.df <- as.data.frame(res_g1)
res_g1.df$ensembl_clean <- sub("\\..*$", "", rownames(res_g1.df))

#Map with org.Hs.eg.db  
res_g1.df$symbol_org <- mapIds(
  org.Hs.eg.db,
  keys     = res_g1.df$ensembl_clean,
  column   = "SYMBOL",
  keytype  = "ENSEMBL",
  multiVals = "first"
)

#biomaRt for extra coverage
ids  <- unique(res_g1.df$ensembl_clean)
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
bm <- getBM(
  attributes = c("ensembl_gene_id","hgnc_symbol","gene_biotype","description"),
  filters    = "ensembl_gene_id",
  values     = ids,
  mart       = mart
)

#the final label
res_g1.df <- res_g1.df %>%
  mutate(ensembl_gene_id = ensembl_clean) %>%
  left_join(bm, by = "ensembl_gene_id") %>%
  mutate(symbol_final = coalesce(symbol_org, na_if(hgnc_symbol, ""), ensembl_clean))


head(res_g1.df)
write.csv(as.data.frame(res_g1.df), "DESeq2_CONDITION_B_vs_CONDITION_A_results(Group1_1)_final.csv")

```

### MA plot

```{r}
MA1 <- plotMA(res_g1, ylim = c(-7, 7),
      alpha = 0.05, 
  main = "MA Plot: CONDITION_B vs CONDITION_A (FDR < 0.05)")
MA1
```

```{r}
theme_paper <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30)
    )
}

# 2) Common point style
point_size  <- 3.5
point_alpha <- 0.8


alpha_ma <- 0.05   # FDR threshold

ma_df <- as.data.frame(res_g1) %>%
  mutate(
    # Avoid log10(0)
    baseMean = ifelse(baseMean == 0, NA, baseMean),
    sig = case_when(
      !is.na(padj) & padj < alpha_ma ~ "FDR < 0.05",
      TRUE                           ~ "ns"
    )
  )


(p_MA <- ggplot(ma_df, aes(x = baseMean, y = log2FoldChange, colour = sig)) +
  geom_point(size = point_size, alpha = point_alpha, na.rm = TRUE) +
  scale_x_log10() +
  coord_cartesian(ylim = c(-7, 7)) +   # like ylim = c(-7, 7) in plotMA, but keeps all points
  scale_colour_manual(
    values = c("ns" = "grey80", "FDR < 0.05" = "#d73027"),
    name   = ""
  ) +
  labs(
    x = "Mean of normalized counts",
    y = "log2 fold change",
    title = "MA Plot: CONDITION_B vs CONDITION_A (FDR < 0.05)"
  ) +
  theme_paper()+ theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)  # center title
  )
)


ggsave(
  filename = "MA_CONDITION_B_vs_CONDITION_A_square2.tiff",
  plot = p_MA,
  width = 9,     # inches  (= 19.5 cm)
  height = 7.7,    # inches
  units = "in",
  dpi = 600,
  compression = "lzw"
)


```

### Volcano plot

```{r}
padj_cutoff <- 0.05    
lfc_cutoff  <- 1       

volc <- res_g1.df
volc <- volc[is.finite(volc$padj) & is.finite(volc$log2FoldChange), ]


volc$status <- "Not significant"
volc$status[volc$padj < padj_cutoff & volc$log2FoldChange >=  lfc_cutoff] <- "Upregulated"
volc$status[volc$padj < padj_cutoff & volc$log2FoldChange <= -lfc_cutoff] <- "Downregulated"
volc$status <- factor(volc$status, levels = c("Downregulated","Not significant","Upregulated"))

# few genes to label (most significant with large effects, top 15)
lab <- subset(volc, padj < 0.05 & abs(log2FoldChange) >= 2)
lab <- head(lab[order(lab$padj), ], 20)

Volcano1 <- ggplot(volc, aes(x = log2FoldChange, y = -log10(padj), color = status)) +
  geom_point(size = 1, alpha = 0.7) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("Downregulated" = "#2F80ED",   # blue
                                "Not significant" = "grey80",
                                "Upregulated" = "#EB5757")) +  # red
  labs(title = "Volcano plot — CONDITION_B vs CONDITION_A",
       subtitle = "Thresholds: FDR < 0.05, |log2 Fold Change| ≥ 1",
       x = "log2 Fold Change (CONDITION_B − CONDITION_A)",
       y = "-log10 Adjusted p-value (FDR)", 
       color = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        plot.title = element_text(face = "bold"),
        axis.title = element_text(face = "bold")) +
  geom_text_repel( data = lab,
    aes(label = symbol_final),
    size = 3.2,
    show.legend = FALSE, 
    max.overlaps = 20,
    box.padding = 0.35,
    point.padding = 0.25,         # pushes labels off the points
    min.segment.length = 0,       # always draw a segment
    segment.size = 0.4,
    segment.color = "grey50",
    segment.curvature = 0.1,      # optional: a slight bend
    segment.ncp = 3,
    segment.angle = 20,
    vjust = -0.5,           # décalage vertical
  check_overlap = TRUE,
    arrow = arrow(length = unit(0.015, "npc"), type = "closed", ends = "last"))

Volcano1

ggsave("Volcano_CONDITION_B_vs_CONDITION_A_final_.tiff", plot = Volcano1,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")





```

```{r}

theme_volcano <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.position = "none", # remove legend (prevents squishing)
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1)

    )
}


#try 2
Volcano1 <- ggplot(volc, aes(x = log2FoldChange,
                             y = -log10(padj),
                             color = status)) +
  geom_point(size = 3, alpha = 0.8, na.rm = TRUE) +

  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
             linetype = "dotted", color = "grey50", linewidth = 2.8) +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dotted", color = "grey50", linewidth = 2.8) +

  ggrepel::geom_text_repel(
    data  = lab,
    aes(label = symbol_final),
    size  = 7.5,                      # good for big paper figures
    max.overlaps      = Inf,        # don't silently drop labels
    box.padding       = 0.5,
    point.padding     = 0.3,
    min.segment.length= 0,
    segment.size      = 0.6,
    segment.color     = "grey40",
    show.legend       = FALSE
  ) +

  scale_color_manual(values = c("Downregulated"   = "#2F80ED",
                                "Not significant" = "grey80",
                                "Upregulated"     = "#EB5757")) +

  labs(
    x        = "log2 FC ",
    y        = "-log10 p-value "
  ) +
  theme_volcano()


ggsave(
  filename = "volcano_g1_final_1.tiff",
  plot = Volcano1,
  width = 9,     # inches  (= 19.5 cm)
  height = 7.7,    # inches
  units = "in",
  dpi = 600,
  compression = "lzw"
)

```

### PCA

```{r}
# Variance-stabilized data
vsd <- vst(dds_g1, blind = FALSE)
mat <- assay(vsd)

# PCA on transposed matrix (samples as rows)
mat <- mat[rowVars(mat) > 0, ] # just to remove genes with zero variance across samples
pca_result <- prcomp(t(mat), center = TRUE, scale. = TRUE)
summary(pca_result)




# Elbow Plot
scree_data <- data.frame(
  PC = 1:length(pca_result$sdev),
  VarianceExplained = (pca_result$sdev^2) / sum(pca_result$sdev^2)
)

p_scree <- ggplot(scree_data, aes(x = PC, y = VarianceExplained)) +
  geom_point(size = 3) +
  geom_line() +
  geom_vline(xintercept = 2, linetype = "dashed", color = "grey40") +
  labs(title = "Elbow Plot",
       x = "Principal Component",
       y = "Proportion of Variance") +
  theme_classic(base_size = 13)
p_scree

cb_cols  <- c(CONDITION_A = "#1B7F3B", CONDITION_B = "#0B3C89")
cb_fills <- c(CONDITION_A = "#1B7F3B", CONDITION_B = "#0B3C89")

# PCA Visualization
(scores <- as.data.frame(pca_result$x[, 1:2]))
scores$sample <- colnames(mat)
scores$condition <- colData(dds_g1)[scores$sample, "group"]

  
var_expl <- (pca_result$sdev^2) / sum(pca_result$sdev^2)
pc1_lab <- paste0("PC1 (", round(100 * var_expl[1], 1), "%)")
pc2_lab <- paste0("PC2 (", round(100 * var_expl[2], 1), "%)")






p_pca <- ggplot(scores, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 2, alpha = 0.5) +
  stat_ellipse(aes(fill = condition),
             type = "norm", level = 0.95,
             geom = "polygon", alpha = 0.15,linewidth = 0.6, linetype = "dashed")+
scale_color_manual(values = cb_cols) +
scale_fill_manual(values = cb_fills, guide = "none") +
  #ggrepel::geom_text_repel(size = 3, show.legend = FALSE, max.overlaps = 15)+
  labs(
    title = "PCA: clustering of conditions",
    x = pc1_lab,
    y = pc2_lab,
    color = "Condition"
  ) +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "right", legend.key = element_rect(fill = NA, color = NA))
p_pca




#color by cell line instead of condition
scores$cell_line <- sub("_.*", "", scores$sample)




#clustering_by_cell_type <- 
ggplot(scores, aes(PC1, PC2, color = cell_line)) +
  geom_point(size = 5, alpha = 0.8) +                             
  stat_ellipse(aes(fill = cell_line), type = "norm", level = 0.95,  
               geom = "polygon", alpha = 0.18, color = NA) +
  stat_ellipse(type = "norm", level = 0.95,                         
               linewidth = 0.5, linetype = "dashed") +
  labs(
    title = "PCA: clustering of cell lines",
    x = pc1_lab,
    y = pc2_lab,
    color = "Cell line"
  ) +
  theme_classic(base_size = 30) +
  theme(
    legend.position = "right",
    legend.key = element_rect(fill = NA, color = NA),               
    panel.background = element_blank(),                             
    plot.background = element_blank(),                             
    axis.title      = element_text(size = 30),
    axis.text       = element_text(size = 30),
    legend.title    = element_text(size = 30),
    legend.text     = element_text(size = 30)) +
  guides(fill = "none")                                             

clustering_by_cell_type

```

```{r}
ggsave("Elbow_plot1*.tiff", p_scree,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
ggsave("PCA_CONDITION_B_vs_CONDITION_A1*.tiff", p_pca,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
ggsave("cell_line_clustering_final.tiff", clustering_by_cell_type,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
```

```{r}

theme_pca <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30),
       panel.border = element_rect(colour = "black", fill = NA, linewidth = 3.5)

    )
}

(PCA_plot <- ggplot(scores, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 5, alpha = 0.8) +
  stat_ellipse(
    aes(fill = condition),
    type = "norm", level = 0.95,
    geom = "polygon",
    alpha = 0.15,
    linewidth = 1.0,
    linetype = "dashed"
  ) +
scale_color_manual(values = cb_cols,
                     labels = c("CONDITION_A", "CONDITION_B" = "CONDITION_B")) +
  scale_fill_manual(values = cb_fills,
                    guide = "none",
                    labels = c("CONDITION_A", "CONDITION_B" = "CONDITION_B")) +
  labs(
    x = pc1_lab,
    y = pc2_lab,
    color = "Condition"
  ) +

  theme_pca())

ggsave(
  filename = "PCA_g1_final_1.tiff",
  plot = PCA_plot,
  width = 9,     # inches  (= 19.5 cm)
  height = 7.7,    # inches
  units = "in",
  dpi = 600,
  compression = "lzw"
)
```

```{r}
#final one 
theme_pca <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30),
       panel.border = element_rect(colour = "black", fill = NA, linewidth = 3.5)

    )
}


#by cell line 



scores$cell_line <- sub("_.*", "", scores$sample)
cell_levels <- sort(unique(scores$cell_line))  

cell_colors <- setNames(
  viridis(length(cell_levels), option = "D"),
  cell_levels
)

PCA_cell <- ggplot(scores, aes(x = PC1, y = PC2, color = cell_line)) +
  geom_point(size = 5, alpha = 0.8) +
  
  stat_ellipse(
    aes(fill = cell_line),
    type = "norm", level = 0.95,
    geom = "polygon",
    alpha = 0.15,
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  
  scale_color_manual(values = cell_colors) +
  scale_fill_manual(values = cell_colors, guide = "none") +
  
  labs(
    title = "PCA — Clustering by Cell Line",
    x = pc1_lab,
    y = pc2_lab,
    color = "Cell line"
  ) +
  theme_pca()   

ggsave(
  filename = "PCA_g1_cell_line_2_1.tiff",
  plot = PCA_cell,
  width = 9,    
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)
```

### Heatmap

```{r}
#100 genes with the highest variance across all samples. This is unsupervised feature selection: The only criterion is “which genes fluctuate the most across all samples?”

vsd_mat <- assay(vsd)
topVarGenes <- order(rowVars(vsd_mat), decreasing = TRUE)[1:100]


annotation_col <- data.frame(
  genotype = colData(dds_g1)$genotype,
  cell_line = colData(dds_g1)$cell_line
)
rownames(annotation_col) <- colnames(vsd_mat)
annotation_col$genotype <- factor(annotation_col$genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))

library(RColorBrewer)

geno_levels <- levels(annotation_col$genotype)  # no NA here
geno_colors <- setNames(
  brewer.pal(n = length(geno_levels), "Set1")[seq_along(geno_levels)],
  geno_levels
)


cell_colors <- setNames(
  brewer.pal(n = length(unique(annotation_col$cell_line)), "Set2"),
  unique(annotation_col$cell_line)
)

annotation_colors <- list(
  genotype = geno_colors,
  cell_line = cell_colors
)


colnames(annotation_col)[2] <- "Cell line"
colnames(annotation_col)[1] <- "Genotype"


# order samples: first CONDITION_B, then CONDITION_A
ord <- order(annotation_col$genotype)

# apply ordering to matrix and annotation
mat_heat <- vsd_mat[topVarGenes, ord]
annotation_col <- annotation_col[ord, ]


tiff("heatmap_top100_final.tiff",
     width = 20, height = 10, units = "in",
     res = 600, compression = "lzw")

(pheatmap(
  mat_heat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,  # keep our genotype ordering
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_colnames = TRUE,
  show_rownames = FALSE,
  color = colorRampPalette(c("#104e8b", "#e8e8e8", "#b22222"))(100),
  fontsize_col = 9,
  cellwidth = 22,
  cellheight= 5,
  annotation_height = c(6, 6),
  main = "Top 100 Most Variable Genes" ))

dev.off()

```

```{r}
# THE COLOR BLIND ONE 


annotation_col <- data.frame(
  genotype  = colData(dds_g1)$genotype,
  cell_line = colData(dds_g1)$cell_line
)

rownames(annotation_col) <- colnames(vsd_mat)
annotation_col$genotype <- factor(annotation_col$genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))


library(viridisLite)

# levels
geno_levels  <- levels(annotation_col$genotype)
cell_levels  <- sort(unique(annotation_col$cell_line))

# genotype colors (2 colors)
geno_colors <- setNames(
  viridis(length(geno_levels), option = "C"),
  geno_levels
)

# cell line colors (one color per cell line)
cell_colors <- setNames(
  viridis(length(cell_levels), option = "D"),
  cell_levels
)

#Match names with annotation_col column names: 
colnames(annotation_col)[2] <- "Cell line"
colnames(annotation_col)[1] <- "Genotype"

annotation_colors <- list(
  Genotype  = geno_colors,
  `Cell line` = cell_colors
)

# Order samples and subset matrix as before: 
ord          <- order(annotation_col$Genotype)   # first CONDITION_B, then CONDITION_A
mat_heat     <- vsd_mat[topVarGenes, ord]
annotation_col <- annotation_col[ord, ]


tiff("heatmap_top100_final2.tiff",
     width = 20, height = 10, units = "in",
     res = 600, compression = "lzw")

(pheatmap(
  mat_heat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,     # keep our genotype ordering
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  color = colorRampPalette(viridisLite::plasma(200))(100),
  show_colnames = TRUE,
  show_rownames = FALSE,
  fontsize_col = 9,
  angle_col = 45,           
  cellwidth = 22,
  cellheight = 5,
  annotation_height = c(6, 6),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Top 100 Most Variable Genes"
))

dev.off()

```

```{r}
# THE FINAL ONE

res_sig <- res_g1.df[!is.na(res_g1.df$padj), ]

res_sig <- res_sig[res_sig$padj < 0.05 & abs(res_sig$log2FoldChange) > 1, ]

res_sig <- res_sig[order(res_sig$padj), ]

topGenes_de <- head(res_sig$ensembl_clean, 100)

vsd <- vst(dds_g1, blind = FALSE)
vsd_mat <- assay(vsd)
rownames(vsd_mat) <- sub("\\..*$", "", rownames(vsd_mat))
mat_de <- vsd_mat[topGenes_de, ]

symbol_map <- res_sig$symbol_final[match(topGenes_de, res_sig$ensembl_clean)]
rownames(mat_de) <- symbol_map

annotation_col <- data.frame(
  genotype  = colData(dds_g1)$genotype,
  cell_line = colData(dds_g1)$cell_line
)

rownames(annotation_col) <- colnames(vsd_mat)

library(viridisLite)

geno_levels <- levels(annotation_col$genotype)
cell_levels <- sort(unique(annotation_col$cell_line))
#cell_levels <- sort(unique(scores$cell_line))  

#geno_colors <- setNames(
  #viridis(length(geno_levels), option = "C"),
#geno_levels)

#cell_colors <- setNames(
# viridis(length(cell_levels), option = "D"),
 #cell_levels)

geno_colors <- c(
  "CONDITION_B" = "#0B3C89",  
  "CONDITION_A"      = "#1B7F3B"   
)

## 3. Colors for Cell line (viridis, no yellow, color-blind friendly)
cell_colors <- setNames(
  viridis(length(cell_levels), option = "D"),  # or "C" if you prefer
  cell_levels
)



# nice labels in the legend
colnames(annotation_col)[2] <- "Cell line"
colnames(annotation_col)[1] <- "Genotype"

annotation_colors <- list(
  Genotype   = geno_colors,
  `Cell line` = cell_colors
)

ord <- order(annotation_col$Genotype)
mat_de <- mat_de[, ord]
annotation_col <- annotation_col[ord, ]
annotation_col$Genotype <- factor(annotation_col$Genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))
annotation_col$`Cell line` <- factor(annotation_col$`Cell line`) #


HP5 <- pheatmap(
  mat_de,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_colnames = TRUE,
  show_rownames = FALSE,
  fontsize_col = 9,
  fontsize_row = 4,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 5,

  annotation_height = c(15, 15),   

  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Top 100 Differentially Expressed Genes",
  legend_labels = "Z-score"
)





tiff("heatmap_CONDITION_A_vs_CONDITION_B_G1_final.tiff",
     width = 20, height = 10, units = "in",
     res = 400, compression = "lzw")

print(HP5)

dev.off()



```



```{r}
#gene_panel heatmap
library(readxl)

library(readxl)

gene_panel_GeneSet <- read_excel(
  "gene_sets/gene_panel_GeneSet.xlsx",
  skip = 1
)

View(gene_panel_GeneSet)


panel_genes <- unique(gene_panel_GeneSet$`Approved symbol`)
panel_genes <- panel_genes[!is.na(panel_genes)]
length(panel_genes)

-----------------

map_tbl <- res_g1.df[
  !is.na(res_g1.df$symbol_final) &
  !grepl("^ENSG", res_g1.df$symbol_final),
  c("ensembl_clean", "symbol_final")
]

(map_tbl <- unique(map_tbl))

panel_ens <- map_tbl$ensembl_clean[
  match(panel_genes, map_tbl$symbol_final)
]

panel_ens <- panel_ens[!is.na(panel_ens)]

length(panel_genes)      
length(panel_ens)        

setdiff(panel_genes, map_tbl$symbol_final) #so all the 70 are present ! 
----------------------------
  
## Subset to gene_panel and set rownames to symbols
mat_panel <- vsd_mat[panel_ens, , drop = FALSE]
rownames(mat_panel) <- map_tbl$symbol_final[match(rownames(mat_panel), map_tbl$ensembl_clean)]
rownames(mat_panel) <- make.unique(rownames(mat_panel))

rownames(annotation_col) <- colnames(mat_panel)

HP_panel_g1 <- pheatmap(
  mat_panel,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize_col = 9,
  fontsize_row = 7,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 10,
  annotation_height = c(15, 15),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Gene panel expression (patient-derived cancer)",
  legend_labels = "Z-score"
)

tiff("heatmap_gene_panel_group1.tiff",
     width = 20, height = 14, units = "in",
     res = 400, compression = "lzw")
print(HP_panel_g1)
dev.off()

```
















THE COLOR BLIND ONE pheatmap( mat_de, scale = "row", \# row-wise z-score (classic for DE heatmaps) cluster_rows = TRUE, cluster_cols = FALSE, \# keep CONDITION_B then CONDITION_A ordering annotation_col = annotation_col, annotation_colors = annotation_colors,

\# heatmap colors: bright, color-blind friendly color = colorRampPalette(viridisLite::plasma(200))(100),

show_colnames = TRUE, show_rownames = FALSE, \# change to TRUE if you want gene symbols fontsize_col = 9, fontsize_row = 4, angle_col = 45, cellwidth = 22, cellheight = 5, annotation_height = c(6, 6), treeheight_row = 60, treeheight_col = 40, border_color = NA, main = "Top 100 Differentially Expressed Genes" )

### GSEA analysis

```{r}
gseaDat_1 <- res_g1.df
gseaDat_clean_1 <- gseaDat_1 %>%
  filter(!is.na(pvalue),
         !is.na(log2FoldChange),
         !is.na(ensembl_gene_id),
         ensembl_gene_id != "")

# ranking metric: -log10(pvalue) * sign(log2FoldChange)
gseaDat_clean_1 <- gseaDat_clean_1 %>%
  mutate(rank_metric = -log10(pvalue) * sign(log2FoldChange))

# build named vector: values = rank_metric, names = Ensembl IDs
ranks_raw_1 <- gseaDat_clean_1$rank_metric
names(ranks_raw_1) <- gseaDat_clean_1$ensembl_gene_id

# if the same ENSG appears multiple times (different transcripts),
# keep the one with the largest |rank|
ranks_1 <- tapply(ranks_raw_1, names(ranks_raw_1),
                function(x) x[which.max(abs(x))])
ranks_1 <- sort(ranks_1, decreasing = TRUE)

length(ranks_1) #47016 unique Ensembl genes in this ranked list (after merging duplicates by Ensembl ID).
head(ranks_1)





msig_h_1 <- msigdbr(species = "Homo sapiens", category = "H")

pathwaysH_1 <- split(msig_h_1$ensembl_gene, msig_h_1$gs_name)

length(pathwaysH_1) #50 curated biological pathways
names(pathwaysH_1)[1:5]


fgseaRes_1 <- fgsea(
  pathways = pathwaysH_1,
  stats    = ranks_1,
  minSize  = 15,
  maxSize  = 500,
  nperm    = 1000
)

fgseaRes_1 <- fgseaRes_1[order(fgseaRes_1$padj, -abs(fgseaRes_1$NES)), ]
head(fgseaRes_1, 10) 
# to look at "LeadingEdge" which are the top "driver genes" responsible for the enrichment.we can inspect them by running the following code: fgseaRes$leadingEdge[[1]]


path_to_plot_1 <- fgseaRes_1$pathway[1]  

plotEnrichment(pathwaysH_1[[path_to_plot_1]], ranks_1) +
  ggtitle(path_to_plot_1)



#for the plot 
library(dplyr)
library(ggplot2)
library(forcats)

topUp_1 <- fgseaRes_1 %>% 
  filter(ES > 0) %>%
  top_n(10, wt=-padj) 

topDown_1 <- fgseaRes_1 %>%
  filter(ES < 0) %>%
  top_n(10, wt=-padj) 

topPathways_1 <- bind_rows(topUp_1, topDown_1) %>%
  arrange(-ES) 

plotGseaTable(pathwaysH_1[topPathways_1$pathway], ranks_1, fgseaRes_1, gseaParam = 0.5)







topPathways_1 <- bind_rows(topUp_1, topDown_1) %>% 
  arrange(-ES)

topPathways_plot_1 <- topPathways_1 %>%
  mutate(
    pathway_clean = gsub("^HALLMARK_", "", pathway),
    pathway_clean = gsub("_", " ", pathway_clean),
    pathway_clean = tolower(pathway_clean),
    pathway_clean = tools::toTitleCase(pathway_clean),
    direction = ifelse(ES > 0, "Up in CONDITION_B CONDITION_B", "Down in CONDITION_B CONDITION_B")
  )




p_gsea_1 <- ggplot(
  topPathways_plot_1,
  aes(x = NES,
      y = fct_reorder(pathway_clean, NES),
      fill = direction)
) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("Up in CONDITION_B" = "#E64B35",
                               "Down in CONDITION_B" = "#4DBBD5")) +
  labs(
    x = "NES",
    y = NULL,
    fill = NULL,
    title = "Top Hallmark Pathways (CONDITION_B vs CONDITION_A)"
  ) +
  theme_bw(base_size = 30) +
  theme(
    axis.text.y   = element_text(size = 15),            
    axis.text.x   = element_text(size = 30),
    legend.text     = element_text(size = 20),
    #plot.title    = element_text(size = 14, hjust = 0.5)
    legend.position = "top"
  )

p_gsea_1


ggsave(
  filename = "GSEA_g3.tiff",
  plot = p_gsea_1,
  width = 9,     
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)

```

##### KEGG

```{r}


ens_ids1 <- res_g1.df$ensembl_gene_id

map1 <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = ens_ids1,
    columns = c("ENTREZID"),
    keytype = "ENSEMBL")

res_g1.df1 <- res_g1.df %>%
    left_join(map, by = c("ensembl_gene_id" = "ENSEMBL")) %>%
    rename(entrez_id = ENTREZID)



sig1 <- res_g1.df1 %>%
  filter(!is.na(entrez_id),
         padj < 0.05,
         abs(log2FoldChange) > 1)




search_kegg_organism('hsa', by='kegg_code')

sigGenes <- res_g1.df1$entrez_id[ res_g1.df1$padj < 0.10 &
                                  !is.na(res_g1.df1$padj) &
                                  abs(res_g1.df1$log2FoldChange) > 1 ]

sigGenes <- na.exclude(sigGenes)

kk_ <- enrichKEGG(gene = sigGenes, organism = 'hsa')
head(kk_, n=10)

browseKEGG(kk_, 'hsa03320')

(barplot(kk_, showCategory = 20))

(dotplot(kk_, showCategory = 20))



# As a file
library(pathview)

logFC <- res_g1.df1$log2FoldChange
names(logFC) <- res_g1.df1$entrez_id

pathview(gene.data = logFC,
         pathway.id = "hsa03320",
         species = "hsa",
         limit = list(gene=5, cpd=1))

```

```{r}
(dot1 <- dotplot(kk_, showCategory = 20) +
  scale_size(range = c(3, 8)) +   # bigger dots
  theme_bw(base_size = 18) +       # bigger global text
  theme(
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title  = element_text(size = 20),
    legend.title = element_text(size = 20),
    legend.text  = element_text(size = 20),
    plot.title   = element_text(size = 20, hjust = 0.5)) +
   guides(
    colour = guide_colourbar(
      barheight = unit(5, "cm"),  
      title.position = "top"
    )
  ))


tiff("KEGG_g1_final.tiff",
     width = 7, height = 6, units = "in",
     res = 600, compression = "none")

print(dot1)

dev.off() 


```

------------------------------------------------------------------------

## Comparison 2: CONDITION_B (CLONE1 / CLONE2) vs parent line LINE_A

```{r}
#group_a_lines_g2  <- c("LINE_A")
#group_b_lines_g2 <- c("LINE_A_CLONE1","LINE_A_CLONE2")

#sel_wt_g2  <- meta$cell_line %in% group_a_lines_g2  & meta$genotype == "CONDITION_A"
#sel_mut_g2 <- meta$cell_line %in% group_b_lines_g2 & meta$genotype == "CONDITION_B"
#sel_g2 <- sel_wt_g2 | sel_mut_g2



sel_wt_g2  <- grepl("LINE_A", rownames(meta))
sel_mut_g2 <- grepl("LINE_A_CLONE1|LINE_A_CLONE2", rownames(meta))
sel_g2     <- sel_wt_g2 | sel_mut_g2

counts_g2 <- counts[, sel_g2]
meta_g2   <- droplevels(meta[sel_g2, ])

# sanity checks
stopifnot(identical(colnames(counts_g2), rownames(meta_g2)))
table(meta_g2$cell_line, meta_g2$genotype)  

meta_g2$group <- ifelse(meta_g2$genotype == "CONDITION_A", "CONDITION_A", "CONDITION_B")
meta_g2$group <- factor(meta_g2$group, levels = c("CONDITION_A","CONDITION_B"))
table(meta_g2$group)


meta_g2$clone_subtype <- NA_character_

meta_g2$clone_subtype[meta_g2$genotype == "CONDITION_A"] <- "CONDITION_A"
meta_g2$clone_subtype[grepl("CLONE1", rownames(meta_g2))] <- "CLONE1"
meta_g2$clone_subtype[grepl("CLONE2",  rownames(meta_g2))] <- "CLONE2"

meta_g2$clone_subtype <- factor(meta_g2$clone_subtype,
                              levels = c("CONDITION_A", "CLONE1", "CLONE2"))

table(meta_g2$clone_subtype)


# Build DESeq2 dataset
dds_g2 <- DESeqDataSetFromMatrix(
  countData = counts_g2,
  colData   = meta_g2,
  design    = ~ group)


# CONDITION_A the reference 
dds_g2$group <- relevel(dds_g2$group, ref = "CONDITION_A")

# DE
dds_g2 <- DESeq(dds_g2)

res_g2 <- results(dds_g2, contrast = c("group","CONDITION_B","CONDITION_A"),alpha = 0.10 )
#res_g1 <- lfcShrink(dds_g1, coef = "group_CONDITION_B_vs_CONDITION_A", type = "apeglm")
res_g2 <- na.omit(res_g2) # to remove missing values  
summary(res_g2)


```

##### Gene ID to symbol conversion

```{r}
res_g2.df <- as.data.frame(res_g2)
res_g2.df$ensembl_clean <- sub("\\..*$", "", rownames(res_g2.df))

res_g2.df$symbol_org <- mapIds(
  org.Hs.eg.db,
  keys     = res_g2.df$ensembl_clean,
  column   = "SYMBOL",
  keytype  = "ENSEMBL",
  multiVals = "first"
)

ids  <- unique(res_g2.df$ensembl_clean)
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
bm <- getBM(
  attributes = c("ensembl_gene_id","hgnc_symbol","gene_biotype","description"),
  filters    = "ensembl_gene_id",
  values     = ids,
  mart       = mart
)

res_g2.df <- res_g2.df %>%
  mutate(ensembl_gene_id = ensembl_clean) %>%
  left_join(bm, by = "ensembl_gene_id") %>%
  mutate(symbol_final = coalesce(symbol_org, na_if(hgnc_symbol, ""), ensembl_clean))


head(res_g2.df)
write.csv(as.data.frame(res_g2.df), "DESeq2_CONDITION_B_vs_CONDITION_A_results(Group2_final)_final.csv")

```

### MA plot

```{r}
MA2 <- plotMA(res_g2, ylim = c(-7, 7),
      alpha = 0.05, 
  main = "MA Plot: CONDITION_B vs CONDITION_A (FDR < 0.1)")
MA2


ggsave("MA_plot2.tiff", plot = MA2,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")

tiff("MA_plot2.tiff",
     width = 7, height = 6, units = "in",
     res = 600, compression = "none")

(plotMA(res_g2, ylim = c(-7, 7), main = "MA-plot CONDITION_B vs CONDITION_A")) 
dev.off() 
```

### Volcano plot

```{r}
padj_cutoff <- 0.05    
lfc_cutoff  <- 1       

volc2 <- res_g2.df
volc2 <- volc2[is.finite(volc2$padj) & is.finite(volc2$log2FoldChange), ]


volc2$status <- "Not significant"
volc2$status[volc2$padj < padj_cutoff & volc2$log2FoldChange >=  lfc_cutoff] <- "Upregulated"
volc2$status[volc2$padj < padj_cutoff & volc2$log2FoldChange <= -lfc_cutoff] <- "Downregulated"
volc2$status <- factor(volc2$status, levels = c("Downregulated","Not significant","Upregulated"))

# few genes to label (most significant with large effects, top 15)
lab2 <- subset(volc2, padj < 0.05 & abs(log2FoldChange) >= 2)
lab2 <- head(lab2[order(lab2$padj), ], 20)

volcano2 <- ggplot(volc2,
                   aes(x = log2FoldChange,
                       y = -log10(padj),
                       color = status)) +
  geom_point(size = 1.5, alpha = 0.7) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
             linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dashed", color = "grey50") +
  scale_color_manual(
    values = c("Downregulated"   = "#2F80ED",
               "Not significant" = "grey80",
               "Upregulated"     = "#EB5757")
  ) +
  coord_cartesian(
    xlim = c(-6, 6),
    ylim = c(0, max(-log10(volc2$padj), na.rm = TRUE) + 5)   # <<< NEW
  ) +
  labs(
    title    = "Volcano plot 2 — CONDITION_B (CLONE1,CLONE2) vs CONDITION_A",
    subtitle = paste0("Thresholds: FDR < ", padj_cutoff,
                      ", |log2 Fold Change| ≥ ", lfc_cutoff),
    x        = "log2 Fold Change (CONDITION_B − CONDITION_A)",
    y        = expression("-log"[10]*" Adjusted p-value (FDR)"),
    color    = NULL
  ) +
  theme_classic(base_size = 12) +
  geom_text_repel(
    data = lab2,
    aes(label = symbol_final),
    size = 3.2,
    box.padding = 0.35,
    point.padding = 0.25,
    segment.size = 0.3,
    segment.color = "grey50",
    max.overlaps = 20,
    segment.size = 0.4,
    segment.curvature = 0.1,
    segment.ncp = 3,
    segment.angle = 20,
    vjust = -0.5,           
  check_overlap = TRUE
  )
volcano2

ggsave("Volcano_CONDITION_B_vs_CONDITION_A_highres2_final.tiff", plot = volcano2,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")


```

### PCA

```{r}
# Variance-stabilized data
vsd2 <- vst(dds_g2, blind = FALSE)
mat2 <- assay(vsd2)

mat2 <- mat2[rowVars(mat2) > 0, ] 
pca_result2 <- prcomp(t(mat2), center = TRUE, scale. = TRUE)
summary(pca_result2)




# Elbow Plot
scree_data2 <- data.frame(
  PC = 1:length(pca_result2$sdev),
  VarianceExplained2 = (pca_result2$sdev^2) / sum(pca_result2$sdev^2)
)

p_scree2 <- ggplot(scree_data2, aes(x = PC, y = VarianceExplained2)) +
  geom_point(size = 3) +
  geom_line() +
  geom_vline(xintercept = 2, linetype = "dashed", color = "grey40") +
  labs(title = "Elbow Plot2 — PCA on Glioblastoma Transcriptomes",
       x = "Principal Component",
       y = "Proportion of Variance") +
  theme_classic(base_size = 13)
p_scree2

cb_cols  <- c(CONDITION_A = "#0072B2", CONDITION_B = "#D55E00")
cb_fills <- c(CONDITION_A = "#0072B2", CONDITION_B = "#D55E00")





# PCA Visualization


scores2$clone_subtype <- factor(scores2$clone_subtype,
                              levels = c("CONDITION_A", "CLONE1", "CLONE2"))

clone_colors <- c(
  "CONDITION_A"  = "#377EB8",
  "CLONE1" = "#FF7F0E",
  "CLONE2"  = "#984EA3"
)

p_pca_group2 <- ggplot(scores2, aes(x = PC1, y = PC2)) +
  geom_point(aes(color = clone_subtype), size = 5, alpha = 0.9) +
  # filled ellipses
  stat_ellipse(aes(group = clone_subtype, fill = clone_subtype),
               type  = "norm", level = 0.95,
               geom  = "polygon",
               alpha = 0.15, color = NA) +
  # dashed borders
  stat_ellipse(aes(group = clone_subtype),
               type = "norm", level = 0.95,
               linewidth = 0.5, linetype = "dashed") +
  labs(
    title = "PCA of LINE_A lines",
    x     = pc1_lab2,
    y     = pc2_lab2,
    color = "Genotype",
    fill  = "Genotype"
  ) +
   scale_color_manual(values = clone_colors) +
  scale_fill_manual(values = clone_colors) +
   theme_pca()

p_pca_group2





ggsave("Elbow_plot2*.tiff", p_scree2,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
ggsave("PCA_CONDITION_B_vs_CONDITION_A2*.tiff", p_pca_group2,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")

```

```{r}
ggsave(
  filename = "PCA_g2_cell_line_final.tiff",
  plot = p_pca_group2,
  width = 9,     # inches  (= 19.5 cm)
  height = 7.7,    # inches
  units = "in",
  dpi = 600,
  compression = "lzw"
)
```

```{r}
scores2 <- as.data.frame(pca_result2$x[, 1:2])
scores2$sample <- colnames(mat2)         

md <- as.data.frame(colData(dds_g2))     
scores2$cell_line   <- md[scores2$sample, "cell_line"]
scores2$genotype    <- md[scores2$sample, "genotype"]
scores2$clone_subtype <- md[scores2$sample, "clone_subtype"]

table(scores2$clone_subtype)
# should show counts for CONDITION_A, CLONE1, CLONE2


p_pca_group2 <- ggplot(scores2, aes(x = PC1, y = PC2, color = clone_subtype)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(aes(fill = clone_subtype),
               type = "norm", level = 0.95,
               geom = "polygon", alpha = 0.18, color = NA) +
  stat_ellipse(type = "norm", level = 0.95,
               linewidth = 0.5, linetype = "dashed") +
  labs(
    title  = "PCA of LINE_A clones (VST)",
    x      = pc1_lab2,
    y      = pc2_lab2,
    color  = "Clone",
    fill   = "Clone"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title     = element_text(face = "bold"),
    legend.position = "right",
    legend.key     = element_rect(fill = NA, color = NA),
    panel.background = element_blank(),
    plot.background  = element_blank()
  ) +
  guides(fill = "none")

p_pca_group2



```

### Heatmap

```{r}

#50 genes with the highest variance across all samples. This is unsupervised feature selection: The only criterion is “which genes fluctuate the most across all samples?”



vsd_mat2 <- assay(vsd2)
topVarGenes2 <- order(rowVars(vsd_mat2), decreasing = TRUE)[1:50]


annotation_col2 <- data.frame(
  genotype = colData(dds_g2)$genotype)
rownames(annotation_col2) <- colnames(vsd_mat2)




# force genotype levels = CONDITION_B (red) then CONDITION_A (blue), no NA
annotation_col2$genotype <- factor(annotation_col2$genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))

library(RColorBrewer)

geno_levels2 <- levels(annotation_col2$genotype)  
geno_colors2 <- setNames(
  brewer.pal(n = length(geno_levels2), "Set1")[seq_along(geno_levels2)],
  geno_levels2
)


#cell_colors2 <- setNames(
  #brewer.pal(n = length(unique(annotation_col2$cell_line)), "Set2"),
  #unique(annotation_col2$cell_line)
#)

annotation_colors2 <- list(
  genotype = geno_colors2,
  cell_line = cell_colors2
)


ord2 <- order(annotation_col2$genotype)

mat_heat2 <- vsd_mat2[topVarGenes2, ord2]
annotation_col2 <- annotation_col2[ord2, ]


(pheatmap(
  mat_heat2,
  cluster_rows = TRUE,
  cluster_cols = FALSE,  # keep our genotype ordering
  annotation_col = annotation_col2,
  annotation_colors = annotation_colors2,
  show_colnames = TRUE,
  show_rownames = FALSE,
  color = colorRampPalette(c("#104e8b", "#e8e8e8", "#b22222"))(100),
  main = "Top 50 Most Variable Genes 2"
))

```

```{r}
# the color blind one THE FINAL ONE !!!!

res_sig2 <- res_g2.df[!is.na(res_g2.df$padj), ]

res_sig2 <- res_sig2[res_sig2$padj < 0.05 & abs(res_sig2$log2FoldChange) > 1, ]

res_sig2 <- res_sig2[order(res_sig2$padj), ]

topGenes_de2 <- head(res_sig2$ensembl_clean, 100)

vsd_mat2 <- vst(dds_g2, blind = FALSE)
vsd_mat2 <- assay(vsd2)
rownames(vsd_mat2) <- sub("\\..*$", "", rownames(vsd_mat2))

mat_de2 <- vsd_mat2[topGenes_de2, ]

symbol_map2 <- res_sig2$symbol_final[match(topGenes_de2, res_sig2$ensembl_clean)]
rownames(mat_de2) <- symbol_map2



annotation_col2 <- data.frame(
  genotype  = colData(dds_g2)$genotype,
  cell_line = colData(dds_g2)$cell_line
)

rownames(annotation_col2) <- colnames(vsd_mat2)
annotation_col2$genotype <- factor(annotation_col2$genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))


geno_levels2 <- levels(annotation_col2$genotype)
cell_levels2 <- sort(unique(annotation_col2$cell_line))

geno_colors2 <- setNames(
  viridis(length(geno_levels2), option = "C"),
  geno_levels2
)

cell_colors2 <- setNames(
  viridis(length(cell_levels2), option = "D"),
  cell_levels2
)


-------

##Color-blind friendly palettes (viridis)
library(viridisLite)

#geno_levels_2 <- levels(annotation_col$genotype)
#cell_levels_2 <- sort(unique(annotation_col$cell_line))

#geno_colors <- setNames(
  #viridis(length(geno_levels), option = "C"),
#geno_levels)

#cell_colors <- setNames(
# viridis(length(cell_levels), option = "D"),
 #cell_levels)

geno_colors_2 <- c(
  "CONDITION_B" = "#0B3C89",  # navy
  "CONDITION_A"      = "#1B7F3B"   # dark green
)

cell_colors_2 <- setNames(
  viridis(length(cell_levels_2), option = "D"),  # or "C" if you prefer
  cell_levels_2
)


  
------
colnames(annotation_col2)[2] <- "Cell line"
colnames(annotation_col2)[1] <- "Genotype"

annotation_colors2 <- list(
  Genotype   = geno_colors_2,
  `Cell line` = cell_colors_2
)

ord2 <- order(annotation_col2$Genotype)
mat_de2 <- mat_de2[, ord2]
annotation_col2 <- annotation_col2[ord2, ]
annotation_col2$Genotype <- factor(annotation_col2$Genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))

tiff("heatmap_top100_DE2_final_final.tiff",
     width = 20, height = 13, units = "in",
     res = 400, compression = "lzw",)

pheatmap(
  mat_de2,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col2,
  annotation_colors = annotation_colors2,
  show_colnames = TRUE,
  show_rownames = FALSE,
  fontsize_col = 9,
  fontsize_row = 4,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 5,
  annotation_height = c(6, 6),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Top 100 Differentially Expressed Genes",
  legend_labels = "Z-score"
)


dev.off()
```

```{r}


res_sig2 <- res_g2.df[!is.na(res_g2.df$padj), ]

res_sig2 <- res_sig2[res_sig2$padj < 0.05 & abs(res_sig2$log2FoldChange) > 1, ]

res_sig2 <- res_sig2[order(res_sig2$padj), ]

topGenes_de2 <- head(res_sig2$ensembl_clean, 100)


vsd_mat2 <- vst(dds_g2, blind = FALSE)
vsd_mat2 <- assay(vsd2)
rownames(vsd_mat2) <- sub("\\..*$", "", rownames(vsd_mat2))

mat_de2 <- vsd_mat2[topGenes_de2, ]

symbol_map2 <- res_sig2$symbol_final[match(topGenes_de2, res_sig2$ensembl_clean)]
rownames(mat_de2) <- symbol_map2


sample_names <- colnames(vsd_mat2)
group2 <- sub(".*_(CONDITION_A|CLONE1|CLONE2)_.*", "\\1", sample_names)

group2 <- factor(group2, levels = c("CONDITION_A", "CLONE1", "CLONE2"))

annotation_col2 <- data.frame(
  Group    = group2,
  Genotype = factor(colData(dds_g2)$genotype,
                    levels = c("CONDITION_B", "CONDITION_A"))
)

rownames(annotation_col2) <- sample_names
annotation_col2

library(viridisLite)

group_levels2 <- levels(annotation_col2$Group)
geno_levels2  <- levels(annotation_col2$Genotype)

geno_colors2 <- c(
  "CONDITION_B" = "#0B3C89",   
  "CONDITION_A"      = "#1B7F3B"    
)


clone_colors2 <- c(
  "CONDITION_A"  = "#377EB8",   
  "CLONE1" = "#FF7F0E",   
  "CLONE2"  = "#984EA3"    
)


ann_colors2 <- list(
  Group    = clone_colors2,
  Genotype = geno_colors2
)


library(pheatmap)

pheatmap(
  vsd_mat2_top,
  scale            = "row",
  cluster_rows     = TRUE,
  cluster_cols     = TRUE,
  annotation_col   = annotation_col2,      
  annotation_colors = ann_colors2,
  show_colnames    = TRUE,
  show_rownames    = FALSE,
  main             = "Top 100 Differentially Expressed Genes"
)



hp_complet <- pheatmap(
  mat_de2,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col2,
  annotation_colors = ann_colors2,

  show_colnames = TRUE,
  show_rownames = FALSE,
  fontsize_col = 9,
  fontsize_row = 4,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 5,
  annotation_height = c(6, 6),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Top 100 Differentially Expressed Genes",
  legend_labels = "Z-score"
)



tiff("heatmap_CONDITION_A_vs_CONDITION_B_final.tiff",
     width = 20, height = 13, units = "in",
     res = 400, compression = "lzw",)

print(hp_complet)   

dev.off()

```



```{r}


map_tbl2 <- res_g2.df[
  !is.na(res_g2.df$symbol_final) &
  !grepl("^ENSG", res_g2.df$symbol_final),
  c("ensembl_clean", "symbol_final")
]

(map_tbl2 <- unique(map_tbl2))

panel_ens2 <- map_tbl2$ensembl_clean[
  match(panel_genes, map_tbl2$symbol_final)
]

panel_ens2 <- panel_ens2[!is.na(panel_ens2)]

length(panel_genes)      
length(panel_ens2)        

setdiff(panel_genes, map_tbl2$symbol_final) #so all the 70 are present ! 
----------------------------
  
## Subset to gene_panel and set rownames to symbols
mat_panel2 <- vsd_mat2[panel_ens2, , drop = FALSE]
rownames(mat_panel2) <- map_tbl2$symbol_final[match(rownames(mat_panel2), map_tbl2$ensembl_clean)]
rownames(mat_panel2) <- make.unique(rownames(mat_panel2))

rownames(annotation_col2) <- colnames(mat_panel2)

HP_panel_g2 <- pheatmap(
  mat_panel2,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col2,
  annotation_colors = ann_colors2,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize_col = 9,
  fontsize_row = 7,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 10,
  annotation_height = c(15, 15),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Gene panel expression (CRISPR cancer)",
  legend_labels = "Z-score"
)

tiff("heatmap_gene_panel_group2.tiff",
     width = 20, height = 14, units = "in",
     res = 400, compression = "lzw")
print(HP_panel_g2)
dev.off()
```



## Comparison 3: CONDITION_A vs CLONE1

### Data processing

```{r}
meta_CLONE1 <- meta_g2[ meta_g2$clone_subtype %in% c("CONDITION_A", "CLONE1"), ]
meta_CLONE1$clone_subtype <- droplevels(meta_CLONE1$clone_subtype)

counts_CLONE1 <- counts_g2[, rownames(meta_CLONE1)]
dds_CLONE1 <- DESeqDataSetFromMatrix(
  countData = counts_CLONE1,
  colData   = meta_CLONE1,
  design    = ~ clone_subtype
)



dds_CLONE1$clone_subtype <- relevel(dds_CLONE1$clone_subtype, ref = "CONDITION_A")

# DE
dds_CLONE1 <- DESeq(dds_CLONE1)

res_gCLONE1  <- results(dds_CLONE1, contrast = c("clone_subtype","CLONE1","CONDITION_A"),alpha = 0.10 )
#res_g1 <- lfcShrink(dds_g1, coef = "group_CONDITION_B_vs_CONDITION_A", type = "apeglm")
res_gCLONE1  <- na.omit(res_gCLONE1 ) # to remove missing values  
summary(res_gCLONE1)
```

```{r}
res_gCLONE1.df <- as.data.frame(res_gCLONE1)
res_gCLONE1.df$ensembl_clean <- sub("\\..*$", "", rownames(res_gCLONE1.df))

res_gCLONE1.df$symbol_org <- mapIds(
  org.Hs.eg.db,
  keys     = res_gCLONE1.df$ensembl_clean,
  column   = "SYMBOL",
  keytype  = "ENSEMBL",
  multiVals = "first"
)

idsCLONE1  <- unique(res_gCLONE1.df$ensembl_clean)
martCLONE1 <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
bmCLONE1 <- getBM(
  attributes = c("ensembl_gene_id","hgnc_symbol","gene_biotype","description"),
  filters    = "ensembl_gene_id",
  values     = idsCLONE1,
  mart       = martCLONE1
)

res_gCLONE1.df <- res_gCLONE1.df %>%
  mutate(ensembl_gene_id = ensembl_clean) %>%
  left_join(bmCLONE1, by = "ensembl_gene_id") %>%
  mutate(symbol_final = coalesce(symbol_org, na_if(hgnc_symbol, ""), ensembl_clean))


head(res_gCLONE1.df)
write.csv(as.data.frame(res_gCLONE1.df), "DESeq2_CONDITION_A_vs_CLONE1_final.csv")

```

### MA plot

```{r}
tiff("MAplot_CONDITION_A_vs_CLONE1_final.tiff",
     width = 8, height = 6, units = "in",
     res = 400, compression = "lzw")

plotMA(res_gCLONE1,
       ylim = c(-7, 7),
       alpha = 0.05,
       main = "MA Plot, CLONE1 vs CONDITION_A (FDR < 0.05)"
)

dev.off()


```

```{r}
theme_paper <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30)
    )
}

point_size  <- 3.5
point_alpha <- 0.8


alpha_ma <- 0.05   

ma_dfCLONE1 <- as.data.frame(res_gCLONE1) %>%
  mutate(
    baseMean = ifelse(baseMean == 0, NA, baseMean),
    sig = case_when(
      !is.na(padj) & padj < alpha_ma ~ "FDR < 0.05",
      TRUE                           ~ "ns"
    )
  )


(p_MA2 <- ggplot(ma_dfCLONE1, aes(x = baseMean, y = log2FoldChange, colour = sig)) +
  geom_point(size = point_size, alpha = point_alpha, na.rm = TRUE) +
  scale_x_log10() +
  coord_cartesian(ylim = c(-9, 9)) +   
  scale_colour_manual(
    values = c("ns" = "grey80", "FDR < 0.05" = "#d73027"),
    name   = ""
  ) +
  labs(
    x = "Mean of normalized counts",
    y = "log2 fold change"
  ) +
  theme_paper()+ theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)  # center title
  )
)


ggsave(
  filename = "MA_CLONE1vsCONDITION_A.tiff",
  plot = p_MA2,
  width = 9,     
  height = 7.7,   
  units = "in",
  dpi = 600,
  compression = "lzw"
)
```

### Volcano plot

```{r}
padj_cutoff <- 0.05    
lfc_cutoff  <- 1       

volcCLONE1 <- as.data.frame(res_gCLONE1.df)
volcCLONE1 <- volcCLONE1[is.finite(volcCLONE1$padj) & is.finite(volcCLONE1$log2FoldChange), ]

volcCLONE1$status <- "Not significant"
volcCLONE1$status[volcCLONE1$padj < padj_cutoff & volcCLONE1$log2FoldChange >=  lfc_cutoff] <- "Upregulated"
volcCLONE1$status[volcCLONE1$padj < padj_cutoff & volcCLONE1$log2FoldChange <= -lfc_cutoff] <- "Downregulated"
volcCLONE1$status <- factor(volcCLONE1$status,
                         levels = c("Downregulated","Not significant","Upregulated"))

# genes to label (top 20, strong effect)
labCLONE1 <- subset(volcCLONE1, padj < padj_cutoff & abs(log2FoldChange) >= 2)
labCLONE1 <- head(labCLONE1[order(labCLONE1$padj), ], 20)

volcano_CLONE1 <- ggplot(volcCLONE1,
                      aes(x = log2FoldChange,
                          y = -log10(padj),
                          color = status)) +
  geom_point(size = 1.5, alpha = 0.7) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
             linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dashed", color = "grey50") +
  scale_color_manual(
    values = c("Downregulated"   = "#2F80ED",
               "Not significant" = "grey80",
               "Upregulated"     = "#EB5757")
  ) +
  coord_cartesian(
    xlim = c(-6, 6),
    ylim = c(0, max(-log10(volcCLONE1$padj), na.rm = TRUE) + 5)
  ) +
  labs(
    title    = "Volcano plot: CLONE1 vs CONDITION_A (LINE_A)",
    subtitle = paste0("Thresholds: FDR < ", padj_cutoff,
                      ", |log2 Fold Change| ≥ ", lfc_cutoff),
    x        = "log2 Fold Change (CLONE1 − CONDITION_A)",
    y        = expression("-log"[10]*" Adjusted p-value (FDR)"),
    color    = NULL
  ) +
  theme_classic(base_size = 12) +
  geom_text_repel(
    data = labCLONE1,
    aes(label = symbol_final),  
    size = 3.2,
    vjust = -0.5,
    check_overlap = TRUE,
    show.legend = FALSE
  )

volcano_CLONE1

ggsave("Volcano_CLONE1_vs_CONDITION_A_final.tiff", plot = volcano_CLONE1,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")

```

```{r}

theme_volcano <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.position = "none", # remove legend (prevents squishing)
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1)

    )
}


#to remove BZW2 as it's an extreme value
#volcCLONE1_clean <- volcCLONE1[!(
#  grepl("^BZW2$", volcCLONE1$hgnc_symbol) |
#  grepl("^BZW2$", volcCLONE1$symbol_final)), ]

#labCLONE1 <- labCLONE1[!grepl("^BZW2$", labCLONE1$symbol_final), ]

Volcano2 <- ggplot(volcCLONE1, aes(x = log2FoldChange,
                             y = -log10(padj),
                             color = status)) +
  geom_point(size = 3, alpha = 0.8, na.rm = TRUE) +

  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
             linetype = "dotted", color = "grey50", linewidth = 2.8) +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dotted", color = "grey50", linewidth = 2.8) +
    ggrepel::geom_text_repel(
    data  = labCLONE1,
    aes(label = symbol_final),
    size  = 7.5,                      
    max.overlaps      = Inf,        
    box.padding       = 0.5,
    point.padding     = 0.3,
    min.segment.length= 0,
    segment.size      = 0.6,
    segment.color     = "grey40",
    show.legend       = FALSE
  ) +

  scale_color_manual(values = c("Downregulated"   = "#2F80ED",
                                "Not significant" = "grey80",
                                "Upregulated"     = "#EB5757")) +

  labs(
    x        = "log2 FC ",
    y        = "-log10 p-value "
  ) +
  theme_volcano()


ggsave(
  filename = "VP_CLONE1vsCONDITION_A_final.tiff",
  plot = Volcano2,
  width = 9,     
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)

```

### PCA

```{r}
vsd_clone1 <- vst(dds_CLONE1, blind = FALSE)
mat_clone1 <- assay(vsd_clone1)

mat_clone1 <- mat_clone1[rowVars(mat_clone1) > 0, ] 
pca_result_clone1 <- prcomp(t(mat_clone1), center = TRUE, scale. = TRUE)
summary(pca_result_clone1)




# Elbow Plot
scree_dataCLONE1 <- data.frame(
  PC = 1:length(pca_result_clone1$sdev),
  VarianceExplainedCLONE1 = (pca_result_clone1$sdev^2) / sum(pca_result_clone1$sdev^2)
)

p_screeCLONE1 <- ggplot(scree_dataCLONE1, aes(x = PC, y = VarianceExplainedCLONE1)) +
  geom_point(size = 3) +
  geom_line() +
  geom_vline(xintercept = 2, linetype = "dashed", color = "grey40") +
  labs(title = "Elbow Plot2",
       x = "Principal Component",
       y = "Proportion of Variance") +
  theme_classic(base_size = 13)
p_screeCLONE1


cb_cols  <- c(CONDITION_A = "#1B7F3B", CONDITION_B = "#0B3C89")
cb_fills <- c(CONDITION_A = "#1B7F3B", CONDITION_B = "#0B3C89")


var_explCLONE1 <- (pca_result_clone1$sdev^2) / sum(pca_result_clone1$sdev^2)
pc1_labCLONE1 <- paste0("PC1 (", round(100 * var_explCLONE1[1], 1), "%)")
pc2_labCLONE1 <- paste0("PC2 (", round(100 * var_explCLONE1[2], 1), "%)")



# PCA Visualization
scoresCLONE1 <- as.data.frame(pca_result_clone1$x[, 1:2])
scoresCLONE1$sample <- colnames(mat_clone1)
scoresCLONE1$condition <- colData(dds_CLONE1)[scoresCLONE1$sample, "group"]
scoresCLONE1$clone_subtype <- colData(dds_CLONE1)[scoresCLONE1$sample, "clone_subtype"]

p_pca_CLONE1 <- ggplot(scoresCLONE1, aes(x = PC1, y = PC2)) +
  geom_point(aes(color = clone_subtype), size = 3, alpha = 0.9) +
  stat_ellipse(aes(group = clone_subtype, fill = clone_subtype),
               type  = "norm", level = 0.95,
               geom  = "polygon",
               alpha = 0.18, color = NA) +
  stat_ellipse(aes(group = clone_subtype),
               type = "norm", level = 0.95,
               linewidth = 0.5, linetype = "dashed") +
  labs(
    title = "PCA of LINE_A clones",
    x     = pc1_labCLONE1,
    y     = pc2_labCLONE1,
    color = "Clone",
    fill  = "Clone"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title      = element_text(face = "bold"),
    legend.position = "right",
    legend.key      = element_rect(fill = NA, color = NA),
    panel.background = element_blank(),
    plot.background  = element_blank()
  ) +
  guides(fill = "none")

p_pca_CLONE1

ggsave("PCA_CLONE1_vs_CONDITION_A_final.tiff", plot = p_pca_CLONE1,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
```

```{r}
theme_pca <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30),
       panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1)

    )
}

PCA_plot2 <- ggplot(scoresCLONE1, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 5, alpha = 0.8) +
  stat_ellipse(
    aes(fill = condition),
    type = "norm", level = 0.95,
    geom = "polygon",
    alpha = 0.15,
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  scale_color_manual(values = cb_cols,
                     labels = c("CONDITION_A", "CONDITION_B" = "CLONE1")) +
  scale_fill_manual(values = cb_fills,
                    guide = "none",
                    labels = c("CONDITION_A", "CONDITION_B" = "CLONE1")) +
  labs(
    x = pc1_labCLONE1,
    y = pc2_labCLONE1,
    color = "Condition"
  ) +

  theme_pca()

ggsave(
  filename = "PCA_CLONE1vsCONDITION_A_final_1.tiff",
  plot = PCA_plot2,
  width = 9,     
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)
```

### Heatmap

```{r}

annotation_col2 <- data.frame(
  genotype  = colData(dds_g2)$genotype,
  cell_line = colData(dds_g2)$cell_line
)

rownames(annotation_col2) <- colnames(vsd_mat2)
annotation_col2$genotype <- factor(annotation_col2$genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))

library(viridisLite)

geno_levels2 <- levels(annotation_col2$genotype)
cell_levels2 <- sort(unique(annotation_col2$cell_line))

geno_colors2 <- setNames(
  viridis(length(geno_levels2), option = "C"),
  geno_levels2
)

cell_colors2 <- setNames(
  viridis(length(cell_levels2), option = "D"),
  cell_levels2
)

# nice labels in the legend
colnames(annotation_col2)[2] <- "Cell line"
colnames(annotation_col2)[1] <- "Genotype"

annotation_colors2 <- list(
  Genotype   = geno_colors2,
  `Cell line` = cell_colors2
)

ord2 <- order(annotation_col2$Genotype)
mat_de2 <- mat_de2[, ord2]
annotation_col2 <- annotation_col2[ord2, ]
annotation_col2$Genotype <- factor(annotation_col2$Genotype,
                                  levels = c("CONDITION_B", "CONDITION_A"))
```

```{r}
res_sigCLONE1 <- res_gCLONE1.df[!is.na(res_gCLONE1.df$padj), ]

res_sigCLONE1 <- res_sigCLONE1[res_sigCLONE1$padj < 0.05 & abs(res_sigCLONE1$log2FoldChange) > 1, ]

res_sigCLONE1 <- res_sigCLONE1[order(res_sigCLONE1$padj), ]

topGenes_deCLONE1 <- head(res_sigCLONE1$ensembl_clean, 100)

vsd_clone1 <- vst(dds_CLONE1, blind = FALSE)
mat_clone1 <- assay(vsd_clone1)
rownames(vsd_clone1) <- sub("\\..*$", "", rownames(vsd_clone1))

mat_deCLONE1 <- vsd_clone1[topGenes_deCLONE1, ]
mat_deCLONE1 <- assay(mat_deCLONE1)

symbol_mapCLONE1 <- res_sigCLONE1$symbol_final[match(topGenes_deCLONE1, res_sigCLONE1$ensembl_clean)]
rownames(mat_deCLONE1) <- symbol_mapCLONE1


annotation_colCLONE1 <- data.frame(
  genotype   = colData(dds_CLONE1)$genotype,
  group      = colData(dds_CLONE1)$clone_subtype   # CLONE1 /  CONDITION_A
)

rownames(annotation_colCLONE1) <- colnames(vsd_clone1)


colnames(annotation_colCLONE1) <- c("Genotype", "Group")

library(viridisLite)

geno_levelsCLONE1  <- levels(annotation_colCLONE1$Genotype)
clone_levelsCLONE1 <- levels(annotation_colCLONE1$Group)

geno_colorsCLONE1 <- c(
  "CONDITION_B" = "#0B3C89",   # navy
  "CONDITION_A"      = "#1B7F3B"    # dark green
)

## Subclone colors (no yellow)
clone_colorsCLONE1 <- c(
  "CONDITION_A"  = "#377EB8",   # steel blue
  "CLONE1" = "#FF7F0E"   # orange
)

# nice labels in the legend
colnames(annotation_colCLONE1)[2] <- "Group"
colnames(annotation_colCLONE1)[1] <- "Genotype"


annotation_colorsCLONE1 <- list(
  Genotype = geno_colorsCLONE1,
  Group    = clone_colorsCLONE1
)





hp <- pheatmap(
  mat_deCLONE1,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_colCLONE1,
  annotation_colors = annotation_colorsCLONE1,

  show_colnames = TRUE,
  show_rownames = FALSE,
  fontsize_col = 9,
  fontsize_row = 4,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 5,
  annotation_height = c(6, 6),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Top 100 Differentially Expressed Genes",
  legend_labels = "Z-score"
)




tiff("heatmap_CONDITION_A_vs_CLONE1_final.tiff",
     width = 20, height = 13, units = "in",
     res = 400, compression = "lzw",)

print(hp)   

dev.off()

```





##### KEGG

```{r}

ens_ids_CLONE1 <- res_gCLONE1.df$ensembl_gene_id

map_CLONE1 <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = ens_ids_CLONE1,
    columns = c("ENTREZID"),
    keytype = "ENSEMBL")

res_gCLONE1.df2 <- res_gCLONE1.df %>%
    left_join(map, by = c("ensembl_gene_id" = "ENSEMBL")) %>%
    rename(entrez_id = ENTREZID)



sig_CLONE1 <- res_gCLONE1.df2 %>%
  filter(!is.na(entrez_id),
         padj < 0.05,
         abs(log2FoldChange) > 1)

sig_entrez_CLONE1 <- sig_CLONE1$entrez_id

sig_entrez_CLONE1 <- unique(sig_entrez_CLONE1)


kk_CLONE1 <- enrichKEGG(
  gene         = sig_entrez_CLONE1,
  organism     = "hsa",
  pvalueCutoff = 0.05
)

head(kk_CLONE1, 10)

barplot(kk_CLONE1, showCategory = 10)
dotplot(kk_CLONE1, showCategory = 10)



(dot5 <- dotplot(kk_CLONE1, showCategory = 20) +
  scale_size(range = c(3, 6)) +   
  theme_bw(base_size = 18) +       
  theme(
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title  = element_text(size = 20),
    legend.title = element_text(size = 20),
    legend.text  = element_text(size = 20),
    plot.title   = element_text(size = 20, hjust = 0.5)) +
   guides(
    colour = guide_colourbar(
      barheight = unit(5, "cm"),  
      title.position = "top"
    )
  ))



tiff("KEGG_WtvsCLONE1_final.tiff",
     width = 8, height = 6, units = "in",
     res = 600, compression = "none")

print(dot5)

dev.off() 

```

### GSEA analysis

```{r}
gseaDat_CLONE1 <- res_gCLONE1.df
gseaDat_clean_CLONE1 <- gseaDat_CLONE1 %>%
  filter(!is.na(pvalue),
         !is.na(log2FoldChange),
         !is.na(ensembl_gene_id),
         ensembl_gene_id != "")

gseaDat_clean_CLONE1 <- gseaDat_clean_CLONE1 %>%
  mutate(rank_metric = -log10(pvalue) * sign(log2FoldChange))

ranks_raw_CLONE1 <- gseaDat_clean_CLONE1$rank_metric
names(ranks_raw_CLONE1) <- gseaDat_clean_CLONE1$ensembl_gene_id


ranks_CLONE1 <- tapply(ranks_raw_CLONE1, names(ranks_raw_CLONE1),
                function(x) x[which.max(abs(x))])
ranks_CLONE1 <- sort(ranks_CLONE1, decreasing = TRUE)

length(ranks_CLONE1) #24020 unique Ensembl genes in this ranked list (after merging duplicates by Ensembl ID).
head(ranks_CLONE1)





msig_h_CLONE1 <- msigdbr(species = "Homo sapiens", category = "H")
pathwaysH_CLONE1 <- split(msig_h_CLONE1$ensembl_gene, msig_h_CLONE1$gs_name)

length(pathwaysH_CLONE1) #50 curated biological pathways
names(pathwaysH_CLONE1)[1:5]

fgseaRes_CLONE1 <- fgsea(
  pathways = pathwaysH_CLONE1,
  stats    = ranks_CLONE1,
  minSize  = 15,
  maxSize  = 500,
  nperm    = 1000
)

fgseaRes_CLONE1 <- fgseaRes_CLONE1[order(fgseaRes_CLONE1$padj, -abs(fgseaRes_CLONE1$NES)), ]
head(fgseaRes_CLONE1, 10) 
# to look at "LeadingEdge" which are the top "driver genes" responsible for the enrichment.we can inspect them by running the following code: fgseaRes$leadingEdge[[1]]


path_to_plot_CLONE1 <- fgseaRes_CLONE1$pathway[1]  # e.g. most significant

plotEnrichment(pathwaysH_CLONE1[[path_to_plot_CLONE1]], ranks_CLONE1) +
  ggtitle(path_to_plot_CLONE1)



#for the plot 
library(dplyr)
library(ggplot2)
library(forcats)

topUp_CLONE1 <- fgseaRes_CLONE1 %>% 
  filter(ES > 0) %>%
  top_n(10, wt=-padj) 

topDown_CLONE1 <- fgseaRes_CLONE1 %>%
  filter(ES < 0) %>%
  top_n(10, wt=-padj) 

topPathways_CLONE1 <- bind_rows(topUp_CLONE1, topDown_CLONE1) %>%
  arrange(-ES) 

plotGseaTable(pathwaysH_CLONE1[topPathways_CLONE1$pathway], ranks_CLONE1, fgseaRes_CLONE1, gseaParam = 0.5)







topPathways_CLONE1 <- bind_rows(topUp_CLONE1, topDown_CLONE1) %>% 
  arrange(-ES)

topPathways_plot_CLONE1 <- topPathways_CLONE1 %>%
  mutate(
    # nettoyage des noms
    pathway_clean = gsub("^HALLMARK_", "", pathway),
    pathway_clean = gsub("_", " ", pathway_clean),
    pathway_clean = tolower(pathway_clean),
    pathway_clean = tools::toTitleCase(pathway_clean),
    # direction up / down
    direction = ifelse(ES > 0, "Up in CLONE1", "Down in CLONE1")
  )

p_gsea_CLONE1 <- ggplot(
  topPathways_plot_CLONE1,
  aes(x = NES,
      y = fct_reorder(pathway_clean, NES),
      fill = direction)
) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("Up in CLONE1" = "#E64B35",
                               "Down in CLONE1" = "#4DBBD5")) +
  labs(
    x = "NES",
    y = NULL,
    fill = NULL,
    title = "Top Hallmark Pathways (CLONE1 vs CONDITION_A)"
  ) +
   theme_bw(base_size = 30) +
  theme(
    axis.text.y   = element_text(size = 15),            
    axis.text.x   = element_text(size = 30),
    legend.text     = element_text(size = 20),
    #plot.title    = element_text(size = 14, hjust = 0.5)
    legend.position = "top"
  )

p_gsea_CLONE1


ggsave(
  filename = "GSEA_g5_1.tiff",
  plot = p_gsea_CLONE1,
  width = 9,     # inches  (= 19.5 cm)
  height = 7.7,    # inches
  units = "in",
  dpi = 600,
  compression = "lzw"
)


```

## Comparison 4: CONDITION_A vs CLONE2

### Data processing

```{r}
meta_CLONE2 <- meta_g2[ meta_g2$clone_subtype %in% c("CONDITION_A", "CLONE2"), ]
meta_CLONE2$clone_subtype <- droplevels(meta_CLONE2$clone_subtype)

counts_CLONE2 <- counts_g2[, rownames(meta_CLONE2)]

dds_CLONE2 <- DESeqDataSetFromMatrix(
  countData = counts_CLONE2,
  colData   = meta_CLONE2,
  design    = ~ clone_subtype)


dds_CLONE2$clone_subtype <- relevel(dds_CLONE2$clone_subtype, ref = "CONDITION_A")

dds_CLONE2 <- DESeq(dds_CLONE2)

res_gCLONE2  <- results(dds_CLONE2, contrast = c("clone_subtype","CLONE2","CONDITION_A"),alpha = 0.1 )
res_gCLONE2  <- na.omit(res_gCLONE2 )   
summary(res_gCLONE2)

```

```{r}
res_gCLONE2.df <- as.data.frame(res_gCLONE2)
res_gCLONE2.df$ensembl_clean <- sub("\\..*$", "", rownames(res_gCLONE2.df))

res_gCLONE2.df$symbol_org <- mapIds(
  org.Hs.eg.db,
  keys     = res_gCLONE2.df$ensembl_clean,
  column   = "SYMBOL",
  keytype  = "ENSEMBL",
  multiVals = "first"
)

idsCLONE2  <- unique(res_gCLONE2.df$ensembl_clean)
martCLONE2 <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
bmCLONE2 <- getBM(
  attributes = c("ensembl_gene_id","hgnc_symbol","gene_biotype","description"),
  filters    = "ensembl_gene_id",
  values     = idsCLONE2,
  mart       = martCLONE2
)

res_gCLONE2.df <- res_gCLONE2.df %>%
  mutate(ensembl_gene_id = ensembl_clean) %>%
  left_join(bmCLONE2, by = "ensembl_gene_id") %>%
  mutate(symbol_final = coalesce(symbol_org, na_if(hgnc_symbol, ""), ensembl_clean))


head(res_gCLONE2.df)
write.csv(as.data.frame(res_gCLONE2.df), "DESeq2_CONDITION_A_vs_CLONE2.csv")
```

### MA plot

```{r}
tiff("MAplot_CONDITION_A_vs_CLONE2_final.tiff",
     width = 8, height = 6, units = "in",
     res = 400, compression = "lzw")

plotMA(res_gCLONE2,
       ylim = c(-8, 8),
       alpha = 0.05,
       main = "MA Plot, CLONE2 vs CONDITION_A (FDR < 0.05)"
)

dev.off()


```

```{r}
theme_paper <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30)
    )
}

point_size  <- 3.5
point_alpha <- 0.8


alpha_ma <- 0.05   

ma_df_clone2 <- as.data.frame(res_gCLONE2) %>%
  mutate(
    baseMean = ifelse(baseMean == 0, NA, baseMean),
    sig = case_when(
      !is.na(padj) & padj < alpha_ma ~ "FDR < 0.05",
      TRUE                           ~ "ns"
    )
  )


(p_MA3 <- ggplot(ma_df_clone2, aes(x = baseMean, y = log2FoldChange, colour = sig)) +
  geom_point(size = point_size, alpha = point_alpha, na.rm = TRUE) +
  scale_x_log10() +
  coord_cartesian(ylim = c(-7, 7)) +   
  scale_colour_manual(
    values = c("ns" = "grey80", "FDR < 0.05" = "#d73027"),
    name   = ""
  ) +
  labs(
    x = "Mean of normalized counts",
    y = "log2 fold change"
  ) +
  theme_paper()+ theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)  # center title
  )
)


ggsave(
  filename = "MA_CLONE2vsCONDITION_A.tiff",
  plot = p_MA3,
  width = 9,     
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)
```

### Volcano plot

```{r}
padj_cutoff <- 0.05    
lfc_cutoff  <- 1       

volc_clone2 <- as.data.frame(res_gCLONE2.df)
volc_clone2 <- volc_clone2[is.finite(volc_clone2$padj) & is.finite(volc_clone2$log2FoldChange), ]

volc_clone2$status <- "Not significant"
volc_clone2$status[volc_clone2$padj < padj_cutoff & volc_clone2$log2FoldChange >=  lfc_cutoff] <- "Upregulated"
volc_clone2$status[volc_clone2$padj < padj_cutoff & volc_clone2$log2FoldChange <= -lfc_cutoff] <- "Downregulated"
volc_clone2$status <- factor(volc_clone2$status,
                         levels = c("Downregulated","Not significant","Upregulated"))

# genes to label (top 20, strong effect)
labF3 <- subset(volc_clone2, padj < padj_cutoff & abs(log2FoldChange) >= 2)
labF3 <- head(labF3[order(labF3$padj), ], 20)

volcano_CLONE2 <- ggplot(volc_clone2,
                      aes(x = log2FoldChange,
                          y = -log10(padj),
                          color = status)) +
  geom_point(size = 1.5, alpha = 0.7) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
             linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dashed", color = "grey50") +
  scale_color_manual(
    values = c("Downregulated"   = "#2F80ED",
               "Not significant" = "grey80",
               "Upregulated"     = "#EB5757")
  ) +
  coord_cartesian(
    xlim = c(-6, 6),
    ylim = c(0, max(-log10(volc_clone2$padj), na.rm = TRUE) + 5)
  ) +
  labs(
    title    = "Volcano plot — CLONE2 vs CONDITION_A (LINE_A)",
    subtitle = paste0("Thresholds: FDR < ", padj_cutoff,
                      ", |log2 Fold Change| ≥ ", lfc_cutoff),
    x        = "log2 Fold Change (CLONE2 − CONDITION_A)",
    y        = expression("-log"[10]*" Adjusted p-value (FDR)"),
    color    = NULL
  ) +
  theme_classic(base_size = 12) +
  geom_text_repel(
    data = labF3,
    aes(label = symbol_final),  
    size = 3.2,
    vjust = -0.5,
    check_overlap = TRUE,
    show.legend = FALSE
  )

volcano_CLONE2

ggsave("Volcano_CONDITION_A_vs_CLONE2_final.tiff", plot = volcano_CLONE2,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
```



```{r}

theme_volcano <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.position = "none", # remove legend (prevents squishing)
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1)

    )
}


#try 2

library(dplyr)

labF3_old <- labF3   

labF3 <- volc_clone2 %>%
  filter(symbol_final %in% c("PAX8-AS1", "CSMD3", "SIGLEC1")) %>%
  bind_rows(labF3_old) %>%
  distinct(symbol_final, .keep_all = TRUE)



(Volcano3 <- ggplot(volc_clone2, aes(x = log2FoldChange,
                             y = -log10(padj),
                             color = status)) +
  geom_point(size = 3, alpha = 0.8, na.rm = TRUE) +

  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
             linetype = "dotted", color = "grey50", linewidth = 2.8) +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dotted", color = "grey50", linewidth = 2.8) +
  ggrepel::geom_text_repel(
    data  = labF3,
    aes(label = symbol_final),
    size  = 7.5,                      
    max.overlaps      = Inf,        
    box.padding       = 0.5,
    point.padding     = 0.3,
    min.segment.length= 0,
    segment.size      = 0.6,
    segment.color     = "grey40",
    show.legend       = FALSE
  ) +

  scale_color_manual(values = c("Downregulated"   = "#2F80ED",
                                "Not significant" = "grey80",
                                "Upregulated"     = "#EB5757")) +

  labs(
    x        = "log2 FC ",
    y        = "-log10 p-value "
  ) +
  theme_volcano())


ggsave(
  filename = "volcano_WtvsCLONE2.tiff",
  plot = Volcano3,
  width = 10,    
  height = 10,   
  units = "in",
  dpi = 600,
  compression = "lzw"
)

```

### PCA

```{r}
vsdF3 <- vst(dds_CLONE2, blind = FALSE)
mat_clone2 <- assay(vsdF3)

mat_clone2 <- mat_clone2[rowVars(mat_clone2) > 0, ] 
pca_result_clone2 <- prcomp(t(mat_clone2), center = TRUE, scale. = TRUE)
summary(pca_result_clone2)




# Elbow Plot
scree_dataF3 <- data.frame(
  PC = 1:length(pca_result_clone2$sdev),
  VarianceExplainedF3 = (pca_result_clone2$sdev^2) / sum(pca_result_clone2$sdev^2)
)

p_screeF3 <- ggplot(scree_dataF3, aes(x = PC, y = VarianceExplainedF3)) +
  geom_point(size = 3) +
  geom_line() +
  geom_vline(xintercept = 2, linetype = "dashed", color = "grey40") +
  labs(title = "Elbow Plot2",
       x = "Principal Component",
       y = "Proportion of Variance") +
  theme_classic(base_size = 13)
p_screeF3

cb_cols  <- c(CONDITION_A = "#1B7F3B", CONDITION_B = "#0B3C89")
cb_fills <- c(CONDITION_A = "#1B7F3B", CONDITION_B = "#0B3C89")

var_explCLONE2 <- (pca_result_clone2$sdev^2) / sum(pca_result_clone2$sdev^2)
pc1_labF3 <- paste0("PC1 (", round(100 * var_explCLONE2[1], 1), "%)")
pc2_labF3 <- paste0("PC2 (", round(100 * var_explCLONE2[2], 1), "%)")



# PCA Visualization
scoresCLONE2 <- as.data.frame(pca_result_clone2$x[, 1:2])
scoresCLONE2$sample <- colnames(mat_clone2)
scoresCLONE2$condition <- colData(dds_CLONE2)[scoresCLONE2$sample, "group"]
scoresCLONE2$clone_subtype <- colData(dds_CLONE2)[scoresCLONE2$sample, "clone_subtype"]

p_pca_CLONE2 <- ggplot(scoresCLONE2, aes(x = PC1, y = PC2)) +
  geom_point(aes(color = clone_subtype), size = 3, alpha = 0.9) +
  stat_ellipse(aes(group = clone_subtype, fill = clone_subtype),
               type  = "norm", level = 0.95,
               geom  = "polygon",
               alpha = 0.18, color = NA) +
  stat_ellipse(aes(group = clone_subtype),
               type = "norm", level = 0.95,
               linewidth = 0.5, linetype = "dashed") +
  labs(
    title = "PCA of LINE_A clones",
    x     = pc1_labF3,
    y     = pc2_labF3,
    color = "Clone",
    fill  = "Clone"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title      = element_text(face = "bold"),
    legend.position = "right",
    legend.key      = element_rect(fill = NA, color = NA),
    panel.background = element_blank(),
    plot.background  = element_blank()
  ) +
  guides(fill = "none")

p_pca_CLONE2

ggsave("PCA_CLONE2_vs_CONDITION_A_final.tiff", plot = p_pca_CLONE2,
       width = 7, height = 6, units = "in", dpi = 600, compression = "lzw")
```

```{r}
theme_pca <- function() {
  theme_classic(base_size = 30) +
    theme(
      axis.title   = element_text(size = 30),
      axis.text    = element_text(size = 30),
      plot.title   = element_text(size = 30, hjust = 0.5),
      legend.title = element_text(size = 30),
      legend.text  = element_text(size = 30),
       panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1)

    )
}

PCA_plot3 <- ggplot(scoresCLONE2, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 5, alpha = 0.8) +
  stat_ellipse(
    aes(fill = condition),
    type = "norm", level = 0.95,
    geom = "polygon",
    alpha = 0.15,
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  scale_color_manual(values = cb_cols,
                     labels = c("CONDITION_A", "CONDITION_B" = "CLONE2")) +
  scale_fill_manual(values = cb_fills,
                    guide = "none",
                    labels = c("CONDITION_A", "CONDITION_B" = "CLONE2")) +

  labs(
    x = pc1_labF3,
    y = pc2_labF3,
    color = "Condition"
  ) +

  theme_pca()

ggsave(
  filename = "PCA_CLONE2_.tiff",
  plot = PCA_plot3,
  width = 9,     
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)

```

### Heatmap

```{r}
res_sigCLONE2 <- res_gCLONE2.df[!is.na(res_gCLONE2.df$padj), ]

res_sigCLONE2 <- res_sigCLONE2[res_sigCLONE2$padj < 0.05 & abs(res_sigCLONE1$log2FoldChange) > 1, ]

res_sigCLONE2 <- res_sigCLONE2[order(res_sigCLONE2$padj), ]

topGenes_deF3 <- head(res_sigCLONE2$ensembl_clean, 100)


vsdF3 <- vst(dds_CLONE2, blind = FALSE)
mat_clone2 <- assay(vsdF3)
rownames(vsdF3) <- sub("\\..*$", "", rownames(vsdF3))

mat_deF3 <- vsdF3[topGenes_deF3, ]
mat_deF3 <- assay(mat_deF3)

symbol_mapCLONE2 <- res_sigCLONE2$symbol_final[match(topGenes_deF3, res_sigCLONE2$ensembl_clean)]
rownames(mat_deF3) <- symbol_mapCLONE2


annotation_colCLONE2 <- data.frame(
  genotype   = colData(dds_CLONE2)$genotype,
  group      = colData(dds_CLONE2)$clone_subtype   # CLONE2 /  CONDITION_A
)

rownames(annotation_colCLONE2) <- colnames(vsdF3)


colnames(annotation_colCLONE2) <- c("Genotype", "Group")

library(viridisLite)

geno_levelsCLONE2  <- levels(annotation_colCLONE2$Genotype)
clone_levelsCLONE2 <- levels(annotation_colCLONE2$Group)

geno_colorsCLONE2 <- c(
  "CONDITION_B" = "#0B3C89",   
  "CONDITION_A"      = "#1B7F3B"    
)

## Subclone colors (no yellow)
clone_colorsCLONE2 <- c(
  "CONDITION_A"  = "#377EB8",   
  "CLONE2" = "#FF7F0E"
)

# nice labels in the legend
colnames(annotation_colCLONE2)[2] <- "Group"
colnames(annotation_colCLONE2)[1] <- "Genotype"


annotation_colorsCLONE2 <- list(
  Genotype = geno_colorsCLONE2,
  Group    = clone_colorsCLONE2
)





hp3 <- pheatmap(
  mat_deF3,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_colCLONE2,
  annotation_colors = annotation_colorsCLONE2,

  show_colnames = TRUE,
  show_rownames = FALSE,
  fontsize_col = 9,
  fontsize_row = 4,
  angle_col = 45,
  cellwidth = 22,
  cellheight = 5,
  annotation_height = c(6, 6),
  treeheight_row = 60,
  treeheight_col = 40,
  border_color = NA,
  main = "Top 100 Differentially Expressed Genes",
  legend_labels = "Z-score"
)




tiff("heatmap_CONDITION_A_vs_CLONE2_final.tiff",
     width = 20, height = 13, units = "in",
     res = 400, compression = "lzw",)

print(hp3)   

dev.off()

```

### KEGG

```{r}

ens_ids_CLONE2 <- res_gCLONE2.df$ensembl_gene_id

map_CLONE2 <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = ens_ids_CLONE2,
    columns = c("ENTREZID"),
    keytype = "ENSEMBL")

res_gCLONE2.df2 <- res_gCLONE2.df %>%
    left_join(map, by = c("ensembl_gene_id" = "ENSEMBL")) %>%
    rename(entrez_id = ENTREZID)



sig_CLONE2 <- res_gCLONE2.df2 %>%
  filter(!is.na(entrez_id),
         padj < 0.05,
         abs(log2FoldChange) > 1)

sig_entrez_CLONE2 <- sig_CLONE2$entrez_id

sig_entrez_CLONE2 <- unique(sig_entrez_CLONE2)


kk_CLONE2 <- enrichKEGG(
  gene         = sig_entrez_CLONE2,
  organism     = "hsa",
  pvalueCutoff = 0.05
)

head(kk_CLONE2, 10)

barplot(kk_CLONE2, showCategory = 10)
dotplot(kk_CLONE2, showCategory = 10)


(dot6 <- dotplot(kk_CLONE2, showCategory = 20) +
  scale_size(range = c(3, 6)) +   # bigger dots
  theme_bw(base_size = 18) +       # bigger global text
  theme(
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 12),
    axis.title  = element_text(size = 20),
    legend.title = element_text(size = 20),
    legend.text  = element_text(size = 20),
    plot.title   = element_text(size = 20, hjust = 0.5)) +
   guides(
    colour = guide_colourbar(
      barheight = unit(3, "cm"),  
      title.position = "top"
    )
  ))



tiff("KEGG_CLONE2.tiff",
     width = 8, height = 6, units = "in",
     res = 600, compression = "none")

print(dot6)

dev.off() 

```

### GSEA analysis

```{r}
gseaDat_CLONE2 <- res_gCLONE2.df
gseaDat_clean_CLONE2 <- gseaDat_CLONE2 %>%
  filter(!is.na(pvalue),
         !is.na(log2FoldChange),
         !is.na(ensembl_gene_id),
         ensembl_gene_id != "")

# ranking metric: -log10(pvalue) * sign(log2FoldChange)
gseaDat_clean_CLONE2 <- gseaDat_clean_CLONE2 %>%
  mutate(rank_metric = -log10(pvalue) * sign(log2FoldChange))

# build named vector: values = rank_metric, names = Ensembl IDs
ranks_raw_CLONE2 <- gseaDat_clean_CLONE2$rank_metric
names(ranks_raw_CLONE2) <- gseaDat_clean_CLONE2$ensembl_gene_id


ranks_CLONE2 <- tapply(ranks_raw_CLONE2, names(ranks_raw_CLONE2),
                function(x) x[which.max(abs(x))])
ranks_CLONE2 <- sort(ranks_CLONE2, decreasing = TRUE)

length(ranks_CLONE2) #25,472 unique Ensembl genes in this ranked list (after merging duplicates by Ensembl ID).
head(ranks_CLONE2)





msig_h_CLONE2 <- msigdbr(species = "Homo sapiens", category = "H")

pathwaysH_CLONE2 <- split(msig_h_CLONE2$ensembl_gene, msig_h_CLONE2$gs_name)

length(pathwaysH_CLONE2) #50 curated biological pathways
names(pathwaysH_CLONE2)[1:5]


fgseaRes_CLONE2 <- fgsea(
  pathways = pathwaysH_CLONE2,
  stats    = ranks_CLONE2,
  minSize  = 15,
  maxSize  = 500,
  nperm    = 1000
)

fgseaRes_CLONE2 <- fgseaRes_CLONE2[order(fgseaRes_CLONE2$padj, -abs(fgseaRes_CLONE2$NES)), ]
head(fgseaRes_CLONE2, 10) 
# to look at "LeadingEdge" which are the top "driver genes" responsible for the enrichment.we can inspect them by running the following code: fgseaRes$leadingEdge[[1]]


path_to_plot_CLONE2 <- fgseaRes_CLONE2$pathway[1]  # e.g. most significant

plotEnrichment(pathwaysH_CLONE2[[path_to_plot_CLONE2]], ranks_CLONE2) +
  ggtitle(path_to_plot_CLONE2)



#for the plot 
library(dplyr)
library(ggplot2)
library(forcats)

topUp_CLONE2 <- fgseaRes_CLONE2 %>% 
  filter(ES > 0) %>%
  top_n(10, wt=-padj) 

topDown_CLONE2 <- fgseaRes_CLONE2 %>%
  filter(ES < 0) %>%
  top_n(10, wt=-padj) 

topPathways_CLONE2 <- bind_rows(topUp_CLONE2, topDown_CLONE2) %>%
  arrange(-ES) 



plotGseaTable(pathwaysH_CLONE2[topPathways_CLONE2$pathway], ranks_CLONE2, fgseaRes_CLONE2, gseaParam = 0.5)









topPathways_plot_CLONE2 <- topPathways_CLONE2 %>%
  mutate(
    # nettoyage des noms
    pathway_clean = gsub("^HALLMARK_", "", pathway),
    pathway_clean = gsub("_", " ", pathway_clean),
    pathway_clean = tolower(pathway_clean),
    pathway_clean = tools::toTitleCase(pathway_clean),
    direction = ifelse(ES > 0, "Up in CLONE2", "Down in CLONE2")
  )

p_gsea_CLONE2 <- ggplot(
  topPathways_plot_CLONE2,
  aes(x = NES,
      y = fct_reorder(pathway_clean, NES),
      fill = direction)
) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("Up in CLONE2" = "#E64B35",
                               "Down in CLONE2" = "#4DBBD5")) +
  labs(
    x = "NES",
    y = NULL,
    fill = NULL,
    title = "Top Hallmark Pathways (CLONE2 vs CONDITION_A)"
  ) +
  theme_bw(base_size = 30) +
  theme(
    axis.text.y   = element_text(size = 15),            
    axis.text.x   = element_text(size = 30),
    legend.text     = element_text(size = 30),
    #plot.title    = element_text(size = 14, hjust = 0.5)
    legend.position = "top"
  )

p_gsea_CLONE2

ggsave(
  filename = "GSEA_g1_CLONE2.tiff",
  plot = p_gsea_CLONE2,
  width = 9,     
  height = 7.7,    
  units = "in",
  dpi = 600,
  compression = "lzw"
)


```

------------------------------------------------------------------------

## Over-representation and pathway analyses (Comparison 1)

```{r}
unzip("msigdb_pathway_annotations.zip")
list.files(pattern = ".gmt")


msigdb_go_pathways <- read.gmt("c5.all.v6.2.symbols.gmt")
msigdb_kegg_pathways <- read.gmt("c2.cp.kegg.v6.2.symbols.gmt")
msigdb_reactome_pathways <- read.gmt("c2.cp.reactome.v6.2.symbols.gmt")
msigdb_biocarta_pathways <- read.gmt("c2.cp.biocarta.v6.2.symbols.gmt")
msigdb_positional <- read.gmt("c1.all.v6.2.symbols.gmt")

```

### GO over-representation (Fisher's exact)

```{r}

## Background: all genes that had a result
gene_symbols <- res_g1.df$symbol_final
gene_symbols <- unique(gene_symbols[!is.na(gene_symbols)])

## DE genes: padj < 0.05 (and optionally |log2FC| > 1)
degs <- res_g1.df %>%
  filter(!is.na(padj),
         padj < 0.05,
         !is.na(symbol_final)) %>%   # keep only genes with a name
  pull(symbol_final) %>%
  unique()




### GO enrichment (goseq)
fisher_go <- enricher(
  gene          = degs,
  universe      = gene_symbols,
  pAdjustMethod = "BH",
  pvalueCutoff  = 1.0,
  qvalueCutoff  = 0.2,
  TERM2GENE     = msigdb_go_pathways
)

head(fisher_go[, c(1,2,6,8,10)])   



#KEGG enrichment

res_g1.df$ENTREZID <- mapIds(
  org.Hs.eg.db,
  keys      = res_g1.df$ensembl_clean,
  keytype   = "ENSEMBL",
  column    = "ENTREZID",
  multiVals = "first"
)




#fisher_kegg <- enricher(
#  gene          = degs,
#  universe      = gene_symbols,
#  pAdjustMethod = "BH",
#  pvalueCutoff  = 1.0,
#  qvalueCutoff  = 0.2,
#  TERM2GENE     = msigdb_kegg_pathways)
#head(fisher_kegg[, c(1,2,6,8,10)])





#Biocarta
fisher_biocarta <- enricher(
  gene          = degs,
  universe      = gene_symbols,
  pAdjustMethod = "BH",
  pvalueCutoff  = 1.0,
  qvalueCutoff  = 0.2,
  TERM2GENE     = msigdb_biocarta_pathways
)

head(fisher_biocarta[, c(1,2,6,8,10)])




#Reactome
fisher_reactome <- enricher(
  gene          = degs,
  universe      = gene_symbols,
  pAdjustMethod = "BH",
  pvalueCutoff  = 1.0,
  qvalueCutoff  = 0.2,
  TERM2GENE     = msigdb_reactome_pathways
)

head(fisher_reactome[, c(1,2,6,8,10)])



#Chromosome position
fisher_positional <- enricher(
  gene          = degs,
  universe      = gene_symbols,
  pAdjustMethod = "BH",
  pvalueCutoff  = 1.0,
  qvalueCutoff  = 0.2,
  TERM2GENE     = msigdb_positional
)

head(fisher_positional[, c(1,2,6,8,10)])


library(enrichplot)

dotplot(fisher_go, showCategory = 15, title = "GO enrichment – CONDITION_B vs CONDITION_A")
dotplot(fisher_kegg, showCategory = 15, title = "KEGG enrichment – CONDITION_B vs CONDITION_A")
dotplot(fisher_reactome, showCategory = 15, title = "Reactome enrichment – CONDITION_B vs CONDITION_A")
subset(fisher_go_res@result, p.adjust < 0.05)[, c("Description", "GeneRatio", "p.adjust")]

```

### GSEA (MSigDB)

```{r}


library(fgsea)
library(dplyr)
library(tibble)



#  ranked gene list: ALL genes (not only DE!) → required for GSEA


# rows with non-NA log2FC
rank_df <- res_g1.df[!is.na(res_g1.df$log2FoldChange), ]

# ranked vector: names = symbols, values = log2FC
ranked_genelist <- rank_df$log2FoldChange
names(ranked_genelist) <- rank_df$symbol_final

# removal of genes with duplicated names
ranked_genelist <- ranked_genelist[!duplicated(names(ranked_genelist))]

-------------------

gene_df <- res_g1.df %>%
  filter(!is.na(log2FoldChange),
         !is.na(symbol_final))

# Create named numeric vector: values = log2FC, names = gene symbols
geneList <- gene_df$log2FoldChange
names(geneList) <- gene_df$symbol_final

# Remove duplicated gene names (keep first occurrence)
geneList <- geneList[!duplicated(names(geneList))]

# Remove any remaining NAs, just in case
geneList <- geneList[!is.na(geneList)]

# IMPORTANT: sort in decreasing order (largest to smallest)
geneList <- sort(geneList, decreasing = TRUE)

# ---- Sanity checks ----
head(geneList)          # should be the most UP genes (largest log2FC)
tail(geneList)          # should be the most DOWN genes (most negative)
is.numeric(geneList)    # should be TRUE
any(is.na(geneList))    # should be FALSE
all(diff(geneList) <= 0)  # should be TRUE (means strictly decreasing)

  -------------------------
#GSEA for GO / KEGG / REACTOME / POSITIONS

gsea_go <- GSEA(
  ranked_genelist,
  exponent = 1,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  TERM2GENE = msigdb_go_pathways,
  TERM2NAME = NA,
  verbose = TRUE,
  seed = 1,
  by = "fgsea"
)



gsea_kegg <- GSEA(
  ranked_genelist,
  exponent = 1,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  TERM2GENE = msigdb_kegg_pathways,
  verbose = TRUE,
  seed = 1,
  by = "fgsea"
)

gsea_reactome <- GSEA(
  ranked_genelist,
  exponent = 1,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  TERM2GENE = msigdb_reactome_pathways,
  verbose = TRUE,
  seed = 1,
  by = "fgsea"
)

gsea_positional <- GSEA(
  ranked_genelist,
  exponent = 1,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  TERM2GENE = msigdb_positional,
  verbose = TRUE,
  seed = 1,
  by = "fgsea"
)

#the top results

head(gsea_go[, c(1,2,6,8,10)])
head(gsea_kegg[, c(1,2,6,8,10)])
head(gsea_reactome[, c(1,2,6,8,10)])
head(gsea_positional[, c(1,2,6,8,10)])


```

### GSEA (MSigDB)

```{r}
#1.Build the ranked vector using Ensembl IDs
gseaDat <- res_g2.df
# keep genes with pvalue, LFC and Ensembl gene ID
gseaDat_clean <- gseaDat %>%
  filter(!is.na(pvalue),
         !is.na(log2FoldChange),
         !is.na(ensembl_gene_id),
         ensembl_gene_id != "")

# ranking metric: -log10(pvalue) * sign(log2FoldChange)
gseaDat_clean <- gseaDat_clean %>%
  mutate(rank_metric = -log10(pvalue) * sign(log2FoldChange))

# build named vector: values = rank_metric, names = Ensembl IDs
ranks_raw <- gseaDat_clean$rank_metric
names(ranks_raw) <- gseaDat_clean$ensembl_gene_id

# if the same ENSG appears multiple times (different transcripts),
# keep the one with the largest |rank|
ranks <- tapply(ranks_raw, names(ranks_raw),
                function(x) x[which.max(abs(x))])
ranks <- sort(ranks, decreasing = TRUE)

length(ranks) #25,472 unique Ensembl genes in this ranked list (after merging duplicates by Ensembl ID).
head(ranks)




#2. Get Hallmark pathways in Ensembl IDs (msigdbr)
# Hallmark gene sets for human, in Ensembl IDs
msig_h <- msigdbr(species = "Homo sapiens", category = "H")

# pathwaysH: list(pathway_name -> vector of Ensembl IDs)
pathwaysH <- split(msig_h$ensembl_gene, msig_h$gs_name)

length(pathwaysH) #50 curated biological pathways
names(pathwaysH)[1:5]


#3. Run fgsea with your Ensembl-based ranks
fgseaRes <- fgsea(
  pathways = pathwaysH,
  stats    = ranks,
  minSize  = 15,
  maxSize  = 500,
  nperm    = 1000
)

# order by FDR and |NES|
fgseaRes <- fgseaRes[order(fgseaRes$padj, -abs(fgseaRes$NES)), ]
head(fgseaRes, 10) 
# to look at "LeadingEdge" which are the top "driver genes" responsible for the enrichment.we can inspect them by running the following code: fgseaRes$leadingEdge[[1]]


#4. Plot enrichment for one pathway
path_to_plot <- fgseaRes$pathway[1]  # e.g. most significant

plotEnrichment(pathwaysH[[path_to_plot]], ranks) +
  ggtitle(path_to_plot)



#for the plot 
library(dplyr)
library(ggplot2)
library(forcats)

topPathways_plot <- topPathways %>%
  mutate(
    # nettoyage des noms
    pathway_clean = gsub("^HALLMARK_", "", pathway),
    pathway_clean = gsub("_", " ", pathway_clean),
    pathway_clean = tolower(pathway_clean),
    pathway_clean = tools::toTitleCase(pathway_clean),
    # direction up / down
    direction = ifelse(ES > 0, "Up in CLONE1", "Down in CLONE1")
  )

p_gsea <- ggplot(
  topPathways_plot,
  aes(x = NES,
      y = fct_reorder(pathway_clean, NES),
      fill = direction)
) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("Up in CLONE1" = "#E64B35",
                               "Down in CLONE1" = "#4DBBD5")) +
  labs(
    x = "Normalized Enrichment Score (NES)",
    y = NULL,
    fill = NULL,
    title = "Top Hallmark Pathways (CLONE1 vs CONDITION_A)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5)
  )

p_gsea

```


### GO enrichment (goseq)

```{r}

library(goseq)
library(dplyr)

# example with res_g2.df; change to your table if needed
isSigGene <- res_g2.df$padj < 0.05 & !is.na(res_g2.df$padj)

genes <- as.integer(isSigGene)                 # 1 = DE, 0 = not DE
names(genes) <- res_g2.df$ensembl_gene_id      # ENSG IDs






library(biomaRt)
# connect to Ensembl
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# fetch gene lengths for *your* genes only
len_df <- getBM(
  attributes = c("ensembl_gene_id", "gene_length"),
  filters    = "ensembl_gene_id",
  values     = unique(names(genes)),
  mart       = mart
)

# keep one row per gene
len_df <- distinct(len_df, ensembl_gene_id, .keep_all = TRUE)

# build named vector: lengths in same order as 'genes'
gene_lengths <- len_df$gene_length[match(names(genes), len_df$ensembl_gene_id)]
names(gene_lengths) <- names(genes)

# replace missing lengths with median (required so nullp() has no NA)
gene_lengths[is.na(gene_lengths)] <- median(gene_lengths, na.rm = TRUE)



pwf <- nullp(
  DEgenes  = genes,
  bias.data = gene_lengths
)





```

### KEGG

```{r}

ens_ids <- res_g2.df$ensembl_gene_id

map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = ens_ids,
    columns = c("ENTREZID"),
    keytype = "ENSEMBL")

res_g2.df2 <- res_g2.df %>%
    left_join(map, by = c("ensembl_gene_id" = "ENSEMBL")) %>%
    rename(entrez_id = ENTREZID)


sig <- res_g2.df2 %>%
  filter(!is.na(entrez_id),
         padj < 0.05,
         abs(log2FoldChange) > 1)

sig_entrez <- sig$entrez_id

sig_entrez <- unique(sig_entrez)


kk <- enrichKEGG(
  gene         = sig_entrez,
  organism     = "hsa",
  pvalueCutoff = 0.05
)

head(kk, 10)

barplot(kk, showCategory = 10)

dotplot(kk, showCategory = 20)







```

```{r}
(metabolism <- kk %>% 
  as.data.frame() %>%
  filter(grepl("metabol", Description, ignore.case = TRUE)))


(ggplot(metabolism, aes(x = GeneRatio, y = Description)) +
  geom_point(aes(size = Count, color = p.adjust)) +
  scale_color_gradient(low = "blue", high = "red") +
  theme_bw())

```

### Venn diagram of shared DE genes

```{r}
library(dplyr)

padj_cutoff <- 0.05
lfc_cutoff  <- 1

## CLONE2 list
genes_CONDITION_AvsCLONE2 <- res_gCLONE2.df %>%
  filter(!is.na(symbol_final),
         padj < padj_cutoff,
         abs(log2FoldChange) >= lfc_cutoff) %>%
  pull(symbol_final) %>%
  unique()

## CLONE1 list
genes_CONDITION_AvsCLONE1 <- res_gCLONE1.df %>%
  filter(!is.na(symbol_final),
         padj < padj_cutoff,
         abs(log2FoldChange) >= lfc_cutoff) %>%
  pull(symbol_final) %>%
  unique()

## CONDITION_A list 
genes_CONDITION_AvsCONDITION_B <- res_g1.df %>%
  filter(!is.na(symbol_final),
         padj < padj_cutoff,
         abs(log2FoldChange) >= lfc_cutoff) %>%
  pull(symbol_final) %>%
  unique()

```

```{r}
#or with all genes 
genes_CONDITION_AvsCLONE2  <- unique(na.omit(res_gCLONE2.df$symbol_final))
genes_CONDITION_AvsCLONE1 <- unique(na.omit(res_gCLONE1.df$symbol_final))
genes_CONDITION_AvsCONDITION_B  <- unique(na.omit(res_g1.df$symbol_final))
```

```{r}
library(VennDiagram)
library(grid)        
library(scales)     

clone_colors <- c(
  "CONDITION_A"  = "#377EB8",   
  "CLONE1" = "#FF7F0E",   
  "CLONE2"  = "#984EA3"    
)


(venn_plot <- venn.diagram(
  x = list(
    CONDITION_AvsCONDITION_B  = genes_CONDITION_AvsCONDITION_B,
    CONDITION_AvsCLONE1 = genes_CONDITION_AvsCLONE1,
    CONDITION_AvsCLONE2  = genes_CONDITION_AvsCLONE2
  ),
  category.names = c("CONDITION_AvsCONDITION_B", "CONDITION_AvsCLONE1", "CONDITION_AvsCLONE2"),

  filename   = "VennDiag.tiff",
  output     = TRUE,         
  imagetype  = "tiff",
  height     = 2000,
  width      = 2500,
  resolution = 600,
  compression = "lzw",
  lwd  = 2,
  col  = clone_colors,
  fill = c(
    alpha(clone_colors["CONDITION_AvsCONDITION_B"],  0.3),
    alpha(clone_colors["CONDITION_AvsCLONE1"], 0.3),
    alpha(clone_colors["CONDITION_AvsCLONE2"],  0.3)
  ),
  cex = 1.5,
  fontfamily = "sans",
  cat.cex = 1.5,
  cat.fontfamily = "sans",
  cat.col = clone_colors,
  cat.default.pos = "outer",
  cat.pos = c(-27, 27, 135),   # tweak if needed
  cat.dist = c(0.055, 0.055, 0.085),
  rotation = 1
))




grid.newpage()
grid.draw(venn_plot)

```

```{r}
venn_plot <- venn.diagram(
  x = list(
    CONDITION_AvsCONDITION_B = genes_CONDITION_AvsCONDITION_B,
    CONDITION_AvsCLONE1     = genes_CONDITION_AvsCLONE1,
    CONDITION_AvsCLONE2      = genes_CONDITION_AvsCLONE2
  ),
  category.names = c("CONDITION_A vs CONDITION_B", "CONDITION_A vs CLONE1", "CONDITION_A vs CLONE2"),
  filename = NULL,         
  lwd  = 2,
  col  = clone_colors,
  lty  = "solid",
  fill = alpha(clone_colors, 0.2),
  cex         = 2.2,
  fontfamily  = "sans",
  fontface    = "plain",
  print.mode = c("raw", "percent"),  
  sigdigs    = 2,
  fontcol = "black",      
  cat.cex        = 2.0,
  cat.fontfamily = "sans",
  cat.fontface   = "bold",
  cat.col        = clone_colors,
  cat.default.pos = "outer",
  cat.pos        = c(-15, 15, 180),    
  cat.dist       = c(0.05, 0.05, 0.05),
  margin = 0.08
)

g <- grobTree(venn_plot)

percent_grobs <- grep("%", g$childrenOrder, value = TRUE)
for (pg in percent_grobs) {
  g$children[[pg]]$gp <- gpar(col = "grey80") 
}

grid.newpage()
grid.draw(g)



grid.newpage()
grid.draw(venn_plot)

```

