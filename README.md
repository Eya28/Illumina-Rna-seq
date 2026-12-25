# Bulk RNA-seq Differential Expression & Pathway Enrichment Pipeline

An end-to-end, reproducible R workflow (Quarto notebook) for bulk RNA-seq:
from raw BAM files to differential expression results, quality-control
plots, and pathway/functional enrichment analyses.

The script was written for a real comparative RNA-seq study (two sample
groups across several biological replicates) and is provided here as a
**de-identified, reusable template**: all sample identifiers, group labels
and file paths have been replaced with generic placeholders
(`LINE_A`…`LINE_F`, `CONDITION_A`/`CONDITION_B`, `CLONE1`/`CLONE2`,
`path/to/...`).

## What the pipeline does

1. **Setup** – automatic installation of missing CRAN/Bioconductor packages.
2. **Read counting** – gene-level counting with `featureCounts` (Rsubread)
   against a GENCODE GTF annotation, including a quick strandedness check
   to decide the correct `strandSpecific` setting.
3. **Filtering** – removal of low-expression genes (< 10 total reads).
4. **Differential expression** – `DESeq2` per comparison, with:
   - MA plots (`DESeq2::plotMA`)
   - Volcano plots (`ggplot2` + `ggrepel`)
   - PCA and elbow/scree plots on variance-stabilized counts
   - Heatmaps of top-variance and top-DE genes (`pheatmap`)
   - Optional heatmap of a custom gene panel of interest
5. **ID annotation** – Ensembl → gene symbol mapping via
   `org.Hs.eg.db` and `biomaRt`.
6. **Functional enrichment**:
   - **GSEA** on MSigDB Hallmark gene sets (`fgsea` + `msigdbr`)
   - **KEGG** over-representation (`clusterProfiler::enrichKEGG`,
     `pathview`)
   - **GO** over-representation, length-corrected (`goseq`) and
     Fisher-exact (`clusterProfiler::enricher` with MSigDB GMT files)
   - Venn diagrams of shared DE genes across comparisons (`VennDiagram`)

## Repository contents

| File | Description |
|------|-------------|
| `rnaseq_deseq2_pipeline.qmd` | The full analysis notebook (Quarto / RMarkdown) |

## Inputs

- Aligned **BAM files** (single-end, unstranded in the example) in one folder.
- A **GTF annotation** (tested with GENCODE v49, human).
- Optional: an Excel file with a gene panel of interest (`gene_sets/gene_panel_GeneSet.xlsx`)
  and MSigDB GMT files for the over-representation analyses.

### Sample naming convention

Sample names are parsed automatically from the BAM file names, expected as:

```
<LINE>_<CONDITION>_<replicate>.bam      e.g. LINE_A_CONDITION_A_1.bam
```

A built-in `clean_name()` function tolerates date prefixes and aligner
suffixes (e.g. `star_map_sort`); a sanity check prints the original vs.
cleaned names before the analysis proceeds. Edit `extract_meta()` if your
naming scheme differs.

## How to run

1. Open `rnaseq_deseq2_pipeline.qmd` in RStudio (or run with
   `quarto render`).
2. Set the three placeholders near the top:
   - `bam_dir` – folder containing the BAM files
   - `gtf_file` – path to the GTF annotation
   - `out_dir` – output folder
3. Replace the generic group definitions (`group_a_lines`, `group_b_lines`,
   clone subgroups) with your own sample groups.
4. Render the notebook; all plots are also exported as 600-dpi TIFF files.

## Notes & assumptions

- Reads are assumed **single-end and unstranded** — the script includes a
  strandedness test; adjust `isPairedEnd`/`strandSpecific` accordingly.
- Significance thresholds used in the plots: FDR < 0.05 and
  |log2 fold change| > 1 (easy to change; defined once per section).
- The comparisons shown (four group contrasts) are examples — the same
  building blocks apply to any design that fits a `DESeqDataSet`.

## Requirements

R (>= 4.3) with: DESeq2, Rsubread, apeglm, biomaRt, AnnotationDbi,
org.Hs.eg.db, clusterProfiler, fgsea, msigdbr, goseq, pheatmap, ggplot2,
tidyverse, ggrepel, EnhancedVolcano (optional), VennDiagram, pathview.

## License

MIT — feel free to adapt. Please cite DESeq2 / featureCounts / fgsea and
the other tools above when using this pipeline for published work.
