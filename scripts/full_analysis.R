
# ============================================================
# OVARIAN CANCER RNA-seq ANALYSIS
# Comparing: TCGA Tumor (21 samples) vs GTEx Normal (21 samples)
# ============================================================

# WHAT ARE WE DOING?
# We have RNA from ovarian cancer cells and normal ovarian cells
# We want to find which genes are switched ON or OFF in cancer
# Think of it like finding which light switches are different
# between a normal house and a haunted house

library(DESeq2)
library(ggplot2)
library(ggrepel)

cat("=== STEP 1: LOADING DATA ===\n")
cat("Loading count matrices from TCGA and GTEx...\n")
cat("These are tables of: rows=genes, columns=patients\n")
cat("Each number = how many RNA molecules were found for that gene\n\n")

# ── Load GTEx normal ovary data ──────────────────────────────
# GTEx = healthy people's tissue
# We use this as our NORMAL comparison group
gtex_raw <- read.table(
  gzfile("/home/anshul/Project/tcga-ovarian-rnaseq/data/gene_reads_v10_ovary.gct.gz"),
  header=TRUE, sep="\t", skip=2
)

# Select 21 random normal samples
set.seed(42)
gtex_samples <- colnames(gtex_raw)[3:ncol(gtex_raw)]
selected_normal <- sample(gtex_samples, 21)

# Extract and clean
gtex_counts_raw <- gtex_raw[, c("Name", selected_normal)]
clean_ids_gtex <- gsub("\\..*", "", gtex_raw$Name)
keep_gtex <- !duplicated(clean_ids_gtex)
gtex_counts <- gtex_counts_raw[keep_gtex, ]
rownames(gtex_counts) <- clean_ids_gtex[keep_gtex]
gtex_counts$Name <- NULL

cat("GTEx normal ovary samples loaded:", ncol(gtex_counts), "\n")

# ── Load TCGA tumor data ─────────────────────────────────────
# TCGA = cancer patients' tissue
# We use this as our TUMOR comparison group
data_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/data"
folders <- list.dirs(data_dir, recursive=FALSE)
folders <- folders[!grepl("GDCdata", folders)]

count_list <- list()
gene_ids <- NULL
gene_names_map <- NULL

for (folder in folders) {
  tsv_file <- list.files(folder, pattern="*.tsv", full.names=TRUE)
  if (length(tsv_file) == 0) next
  
  df <- read.table(tsv_file, header=TRUE, sep="\t", comment.char="#")
  df <- df[!grepl("^N_", df$gene_id), ]
  
  sample_id <- basename(folder)
  count_list[[sample_id]] <- df$unstranded
  
  # Save gene ID and gene NAME mapping from first file
  # gene_id = ENSG00000000003 (computer code)
  # gene_name = TSPAN6 (human readable name)
  if (is.null(gene_ids)) {
    gene_ids <- df$gene_id
    gene_names_map <- data.frame(
      gene_id = gsub("\\..*", "", df$gene_id),
      gene_name = df$gene_name
    )
  }
}

# Build TCGA count matrix
tcga_counts_raw <- do.call(cbind, count_list)
rownames(tcga_counts_raw) <- gene_ids

# Clean TCGA gene IDs
clean_tcga_ids <- gsub("\\..*", "", rownames(tcga_counts_raw))
keep_tcga <- !duplicated(clean_tcga_ids)
tcga_counts <- tcga_counts_raw[keep_tcga, ]
rownames(tcga_counts) <- clean_tcga_ids[keep_tcga]

cat("TCGA tumor samples loaded:", ncol(tcga_counts), "\n")

# ── Combine TCGA + GTEx ──────────────────────────────────────
# Find genes present in BOTH datasets
common_genes <- intersect(rownames(tcga_counts), rownames(gtex_counts))
cat("Common genes between TCGA and GTEx:", length(common_genes), "\n")

tcga_sub <- tcga_counts[common_genes, ]
gtex_sub  <- gtex_counts[common_genes, ]

# Merge into one big matrix
# Left side = tumor, Right side = normal
combined_counts <- as.matrix(cbind(tcga_sub, gtex_sub))
mode(combined_counts) <- "integer"

cat("Combined matrix dimensions:", dim(combined_counts), "\n")

# ── Create metadata (sample labels) ─────────────────────────
# This tells DESeq2 which samples are tumor and which are normal
# Like putting name tags on each patient
metadata <- data.frame(
  sample_id = colnames(combined_counts),
  condition = c(rep("tumor", ncol(tcga_sub)),
                rep("normal", ncol(gtex_sub)))
)
metadata$condition <- factor(metadata$condition, 
                              levels=c("normal", "tumor"))

cat("\nSample groups:\n")
print(table(metadata$condition))

cat("\n=== STEP 2: RUNNING DESeq2 ===\n")
cat("DESeq2 compares each gene between tumor and normal\n")
cat("For each gene it asks: is this gene significantly different?\n")
cat("This uses statistics to separate real differences from random noise\n\n")

# Build DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = combined_counts,
  colData   = metadata,
  design    = ~ condition
)

# Filter genes with very low counts
# WHY: genes with almost no counts give unreliable results
# Like trying to judge a restaurant from 1 customer review vs 1000
keep <- rowSums(counts(dds) >= 10) >= 10
dds  <- dds[keep, ]
cat("Genes after filtering low counts:", nrow(dds), "\n")

# Run DESeq2
dds <- DESeq(dds)

# Extract results
# contrast = "tumor vs normal" (tumor is the numerator)
# log2FC > 0 means gene is MORE active in tumor
# log2FC < 0 means gene is LESS active in tumor
res <- results(dds, contrast=c("condition", "tumor", "normal"))
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

# Add human-readable gene names
res_df <- merge(res_df, gene_names_map, by="gene_id", all.x=TRUE)

cat("\nDESeq2 Results:\n")
cat("Total genes tested:", nrow(res_df), "\n")
cat("Upregulated in tumor (padj<0.05, log2FC>1):",
    sum(res_df$padj < 0.05 & res_df$log2FoldChange > 1, na.rm=TRUE), "\n")
cat("Downregulated in tumor (padj<0.05, log2FC< -1):",
    sum(res_df$padj < 0.05 & res_df$log2FoldChange < -1, na.rm=TRUE), "\n")

# Save results
write.csv(res_df,
          file.path(data_dir, "DESeq2_results.csv"),
          row.names=FALSE)
cat("\nDESeq2 results saved!\n")

cat("\n=== STEP 3: VOLCANO PLOT ===\n")
cat("Visualising all genes at once\n")
cat("X axis = how much a gene changed (fold change)\n")
cat("Y axis = how confident we are the change is real (p-value)\n")
cat("Top right = strongly upregulated in cancer (potential oncogenes)\n")
cat("Top left  = strongly downregulated in cancer (potential tumour suppressors)\n\n")

# Label significance
res_df$significant <- "Not significant"
res_df$significant[res_df$padj < 0.05 & 
                   res_df$log2FoldChange > 1]  <- "Upregulated"
res_df$significant[res_df$padj < 0.05 & 
                   res_df$log2FoldChange < -1] <- "Downregulated"

# Top 15 most significant genes to label
top_genes <- res_df[!is.na(res_df$padj) & !is.na(res_df$gene_name), ]
top_genes <- top_genes[order(top_genes$padj), ]
top_genes <- head(top_genes, 15)

# Draw volcano plot
volcano <- ggplot(res_df[!is.na(res_df$padj), ],
                  aes(x=log2FoldChange,
                      y=-log10(padj),
                      color=significant)) +
  geom_point(alpha=0.5, size=1.2) +
  scale_color_manual(values=c(
    "Upregulated"   = "#E41A1C",
    "Downregulated" = "#377EB8",
    "Not significant" = "grey70"
  )) +
  geom_text_repel(
    data=top_genes,
    aes(label=gene_name),
    size=3.5,
    fontface="bold",
    max.overlaps=20,
    box.padding=0.5
  ) +
  geom_vline(xintercept=c(-1, 1), 
             linetype="dashed", color="black", alpha=0.7) +
  geom_hline(yintercept=-log10(0.05), 
             linetype="dashed", color="black", alpha=0.7) +
  labs(
    title="Differentially Expressed Genes",
    subtitle=paste("Ovarian Cancer (TCGA, n=21) vs Normal Ovary (GTEx, n=21)\n",
                   "Upregulated:", 
                   sum(res_df$significant=="Upregulated", na.rm=TRUE),
                   "| Downregulated:",
                   sum(res_df$significant=="Downregulated", na.rm=TRUE)),
    x="log2 Fold Change (Tumor vs Normal)",
    y="-log10(adjusted p-value)",
    color="Expression\nStatus"
  ) +
  theme_bw(base_size=13) +
  theme(
    plot.title    = element_text(face="bold", size=15),
    plot.subtitle = element_text(size=11, color="grey40"),
    legend.position = "right"
  )

# Save figure
dir.create(file.path(dirname(data_dir), "figures"), 
           showWarnings=FALSE)
ggsave(
  "/home/anshul/Project/tcga-ovarian-rnaseq/figures/volcano_plot.png",
  plot=volcano, width=11, height=8, dpi=300
)

cat("Volcano plot saved to figures/volcano_plot.png\n")

cat("\n=== STEP 4: TOP GENES TABLE ===\n")
cat("These are the most significantly changed genes\n")
cat("These are your candidate cancer biomarkers\n\n")

top20 <- res_df[!is.na(res_df$padj), ]
top20 <- top20[order(top20$padj), ]
top20 <- head(top20[, c("gene_name", "log2FoldChange", 
                         "padj", "significant")], 20)
print(top20)

cat("\n=== ALL STEPS COMPLETE ===\n")
cat("Files saved:\n")
cat("  data/DESeq2_results.csv\n")
cat("  figures/volcano_plot.png\n")
