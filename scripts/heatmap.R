library(DESeq2)
library(pheatmap)
library(RColorBrewer)

# Load saved DESeq2 results
data_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/data"
res_df <- read.csv(file.path(data_dir, "DESeq2_results.csv"))

# Load GTEx
gtex_raw <- read.table(
  gzfile(file.path(data_dir, "gene_reads_v10_ovary.gct.gz")),
  header=TRUE, sep="\t", skip=2
)
set.seed(42)
gtex_samples <- colnames(gtex_raw)[3:ncol(gtex_raw)]
selected_normal <- sample(gtex_samples, 21)
gtex_counts_raw <- gtex_raw[, c("Name", selected_normal)]
clean_ids_gtex <- gsub("\\..*", "", gtex_raw$Name)
keep_gtex <- !duplicated(clean_ids_gtex)
gtex_counts <- gtex_counts_raw[keep_gtex, ]
rownames(gtex_counts) <- clean_ids_gtex[keep_gtex]
gtex_counts$Name <- NULL

# Load TCGA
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
  if (is.null(gene_ids)) {
    gene_ids <- df$gene_id
    gene_names_map <- data.frame(
      gene_id=gsub("\\..*", "", df$gene_id),
      gene_name=df$gene_name,
      stringsAsFactors=FALSE
    )
  }
}
tcga_counts_raw <- do.call(cbind, count_list)
rownames(tcga_counts_raw) <- gene_ids
clean_tcga_ids <- gsub("\\..*", "", rownames(tcga_counts_raw))
keep_tcga <- !duplicated(clean_tcga_ids)
tcga_counts <- tcga_counts_raw[keep_tcga, ]
rownames(tcga_counts) <- clean_tcga_ids[keep_tcga]

# Combine
common_genes <- intersect(rownames(tcga_counts), rownames(gtex_counts))
combined_counts <- as.matrix(cbind(
  tcga_counts[common_genes,],
  gtex_counts[common_genes,]
))
mode(combined_counts) <- "integer"

metadata <- data.frame(
  sample_id=colnames(combined_counts),
  condition=c(
    rep("tumor", ncol(tcga_counts[common_genes,])),
    rep("normal", ncol(gtex_counts[common_genes,]))
  )
)
metadata$condition <- factor(metadata$condition, levels=c("normal","tumor"))

# Rebuild DESeq2
dds <- DESeqDataSetFromMatrix(
  countData=combined_counts,
  colData=metadata,
  design=~condition
)
keep <- rowSums(counts(dds) >= 10) >= 10
dds <- dds[keep,]
dds <- DESeq(dds)

# VST transformation
vsd <- vst(dds, blind=FALSE)

# Top 50 genes
res_df <- res_df[!is.na(res_df$padj),]
res_df <- res_df[order(res_df$padj),]
top50_ids <- head(res_df$gene_id, 50)

# Get matrix
mat <- assay(vsd)[top50_ids,]

# Add gene names
gene_name_lookup <- gene_names_map$gene_name[
  match(rownames(mat), gene_names_map$gene_id)
]
rownames(mat) <- ifelse(
  is.na(gene_name_lookup),
  rownames(mat),
  gene_name_lookup
)

# Scale rows
mat_scaled <- t(scale(t(mat)))

# Annotation
annotation_col <- data.frame(Condition=metadata$condition)
rownames(annotation_col) <- colnames(mat)
ann_colors <- list(Condition=c(tumor="firebrick", normal="steelblue"))

# Save heatmap
fig_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/figures"
dir.create(fig_dir, showWarnings=FALSE)

png(file.path(fig_dir, "heatmap.png"),
    width=14, height=12, units="in", res=300)

pheatmap(
  mat_scaled,
  annotation_col=annotation_col,
  annotation_colors=ann_colors,
  show_colnames=FALSE,
  cluster_rows=TRUE,
  cluster_cols=TRUE,
  color=colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  main="Top 50 Differentially Expressed Genes - Ovarian Cancer vs Normal",
  fontsize_row=9,
  border_color=NA,
  cutree_cols=2
)

dev.off()
cat("Heatmap saved!\n")
