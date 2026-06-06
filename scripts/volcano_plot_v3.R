library(ggplot2)
library(ggrepel)

res_df <- read.csv("/home/anshul/Project/tcga-ovarian-rnaseq/data/DESeq2_results.csv")

# Label significance
res_df$significant <- "Not significant"
res_df$significant[res_df$padj < 0.05 & res_df$log2FoldChange > 1]  <- "Upregulated"
res_df$significant[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Downregulated"

# Cap y axis at 40
res_df$log10p <- pmin(-log10(res_df$padj), 40)

# Select top genes AWAY from the cap
# Pick top upregulated by padj but with log10p < 38
top_up <- res_df[!is.na(res_df$padj) &
                 res_df$significant == "Upregulated" &
                 !is.na(res_df$gene_name) &
                 res_df$log10p < 38, ]
top_up <- head(top_up[order(top_up$padj), ], 8)

top_down <- res_df[!is.na(res_df$padj) &
                   res_df$significant == "Downregulated" &
                   !is.na(res_df$gene_name) &
                   res_df$log10p < 38, ]
top_down <- head(top_down[order(top_down$padj), ], 8)

top_genes <- rbind(top_up, top_down)

# Plot
volcano <- ggplot(res_df[!is.na(res_df$padj), ],
                  aes(x=log2FoldChange,
                      y=log10p,
                      color=significant)) +
  geom_point(alpha=0.5, size=1.0) +
  scale_color_manual(values=c(
    "Upregulated"     = "#E41A1C",
    "Downregulated"   = "#377EB8",
    "Not significant" = "grey70"
  )) +
  geom_text_repel(
    data=top_genes,
    aes(label=gene_name),
    size=3.5,
    fontface="bold",
    max.overlaps=20,
    box.padding=0.6,
    point.padding=0.3,
    segment.color="grey40",
    segment.size=0.3,
    direction="both",
    ylim=c(0, 38)
  ) +
  geom_vline(xintercept=c(-1, 1),
             linetype="dashed", color="black", alpha=0.6) +
  geom_hline(yintercept=-log10(0.05),
             linetype="dashed", color="black", alpha=0.6) +
  scale_y_continuous(
    limits=c(0, 42),
    breaks=seq(0, 40, 10)
  ) +
  labs(
    title="Differentially Expressed Genes in Ovarian Cancer",
    subtitle=paste("TCGA Tumor (n=21) vs GTEx Normal Ovary (n=21) | DESeq2\n",
                   "Upregulated:", sum(res_df$significant=="Upregulated", na.rm=TRUE),
                   "| Downregulated:", sum(res_df$significant=="Downregulated", na.rm=TRUE),
                   "| Y-axis capped at 40 for readability"),
    x="log2 Fold Change (Tumor vs Normal)",
    y="-log10(adjusted p-value)",
    color="Expression\nStatus"
  ) +
  theme_bw(base_size=13) +
  theme(
    plot.title    = element_text(face="bold", size=14),
    plot.subtitle = element_text(size=10, color="grey40"),
    legend.position = "right",
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave(
  "/home/anshul/Project/tcga-ovarian-rnaseq/figures/volcano_plot_v3.png",
  plot=volcano, width=12, height=9, dpi=300
)
cat("Volcano plot v3 saved!\n")
