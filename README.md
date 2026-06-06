# Ovarian Cancer RNA-seq Analysis
## TCGA-OV Tumor vs GTEx Normal Ovary

A reproducible RNA-seq differential expression analysis of ovarian cancer using public data from TCGA and GTEx.

## Biological Question
Which genes are significantly dysregulated in ovarian cancer compared to normal ovarian tissue, and do these genes affect patient survival?

## Dataset
| Source | Samples | Type |
|--------|---------|------|
| TCGA-OV | 21 | Primary Tumor (RNA-seq, STAR counts) |
| GTEx | 21 | Normal Ovary (RNA-seq, gene reads) |

## Methods
| Step | Tool | Language |
|------|------|----------|
| Differential expression | DESeq2 | R |
| Visualization | ggplot2, pheatmap | R |
| Pathway enrichment | GSEApy (MSigDB Hallmark) | Python |
| Survival analysis | survival, survminer | R |

## Key Results

### Differential Expression
- 26,067 genes tested
- 8,464 upregulated in tumor (padj < 0.05, log2FC > 1)
- 6,158 downregulated in tumor (padj < 0.05, log2FC < -1)

### Volcano Plot
![Volcano Plot](figures/volcano_plot_v3.png)

### Heatmap — Top 50 DEGs
![Heatmap](figures/heatmap.png)

### GSEA Pathway Enrichment
![GSEA](figures/gsea_pathways.png)

Top enriched pathways in tumor:
- G2-M Checkpoint (NES=2.61, FDR=0.001)
- E2F Targets (NES=2.50, FDR=0.001)
- Estrogen Response Late (NES=2.18, FDR=0.001)
- Glycolysis (NES=1.59, FDR=0.014)

Top depleted pathways:
- p53 Pathway (NES=-1.36) — consistent with >95% TP53 mutation rate in TCGA-OV
- Notch Signaling (NES=-1.40)

### Overall Survival
![Survival](figures/survival_overall.png)

Median overall survival: 45 months (consistent with published TCGA-OV literature)

### Gene-level Survival (LSR)
![LSR Survival](figures/survival_LSR.png)

LSR showed a trend toward improved survival with high expression (72.9 vs 32.0 months, log-rank p=0.24). Validation in larger cohorts is warranted.

## Project Structure
## Reproduction
```bash
git clone https://github.com/Kambojanshul/tcga-ovarian-rnaseq
Rscript scripts/full_analysis.R
python scripts/gsea_analysis.py
Rscript scripts/survival_by_gene.R
```

## Author
Anshul Kamboj | [GitHub](https://github.com/Kambojanshul) | [LinkedIn](https://linkedin.com/in/anshul-kamboj-1a8b64162)
