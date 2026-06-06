library(survival)
library(survminer)
library(ggplot2)

cat("=== SURVIVAL ANALYSIS ===\n")

data_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/data"
fig_dir  <- "/home/anshul/Project/tcga-ovarian-rnaseq/figures"

# ── Load clinical data ────────────────────────────────────────
clinical <- read.table(
  file.path(data_dir, "TCGA_OV_clinical_full.tsv"),
  header=TRUE, sep="\t", fill=TRUE, quote=""
)

colnames(clinical) <- c("days_to_death", "vital_status",
                         "days_to_last_followup", "id", "submitter_id")

cat("Clinical samples:", nrow(clinical), "\n")

# Create survival time and event columns
# If patient died: use days_to_death
# If patient alive: use days_to_last_followup
clinical$days_to_death <- suppressWarnings(
  as.numeric(as.character(clinical$days_to_death))
)
clinical$days_to_last_followup <- suppressWarnings(
  as.numeric(as.character(clinical$days_to_last_followup))
)

clinical$OS_time <- ifelse(
  !is.na(clinical$days_to_death),
  clinical$days_to_death,
  clinical$days_to_last_followup
)

clinical$OS_event <- ifelse(
  clinical$vital_status == "Dead", 1, 0
)

# Convert days to months
clinical$OS_months <- clinical$OS_time / 30.44

cat("Alive:", sum(clinical$vital_status=="Alive", na.rm=TRUE), "\n")
cat("Dead:", sum(clinical$vital_status=="Dead", na.rm=TRUE), "\n")

# ── Load expression data ──────────────────────────────────────
# Load TCGA count matrix
folders <- list.dirs(data_dir, recursive=FALSE)
folders <- folders[!grepl("GDCdata|gsea", folders)]

count_list <- list()
gene_names_map <- NULL

for (folder in folders) {
  tsv_file <- list.files(folder, pattern="*.tsv", full.names=TRUE)
  if (length(tsv_file) == 0) next
  df <- read.table(tsv_file, header=TRUE, sep="\t", comment.char="#")
  df <- df[!grepl("^N_", df$gene_id), ]
  sample_id <- basename(folder)
  count_list[[sample_id]] <- df$unstranded
  if (is.null(gene_names_map)) {
    gene_names_map <- data.frame(
      gene_id   = gsub("\\..*", "", df$gene_id),
      gene_name = df$gene_name,
      stringsAsFactors=FALSE
    )
    gene_ids_clean <- gsub("\\..*", "", df$gene_id)
  }
}

tcga_mat <- do.call(cbind, count_list)
rownames(tcga_mat) <- gene_ids_clean

# Remove duplicates
keep <- !duplicated(rownames(tcga_mat))
tcga_mat <- tcga_mat[keep, ]

cat("\nTCGA expression matrix:", dim(tcga_mat), "\n")
cat("Sample IDs (first 3):\n")
print(colnames(tcga_mat)[1:3])

# ── Match samples to clinical data ───────────────────────────
# TCGA folder IDs need to be matched to patient barcodes
# We use the TCGA file manifest for this
# For now use the DESeq2 results for gene selection
# and clinical data for survival

# Load top significant genes from DESeq2
res_df <- read.csv(file.path(data_dir, "DESeq2_results.csv"))
res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$gene_name), ]
res_df <- res_df[order(res_df$padj), ]

# Top 5 most significant upregulated genes
top_up <- head(res_df[res_df$log2FoldChange > 1, ], 5)
cat("\nTop upregulated genes for survival:\n")
print(top_up[, c("gene_name", "log2FoldChange", "padj")])

# ── Survival on clinical data alone first ─────────────────────
# Overall survival curve for all TCGA-OV patients
clinical_clean <- clinical[!is.na(clinical$OS_time) &
                            clinical$OS_time > 0, ]

cat("\nPatients with survival data:", nrow(clinical_clean), "\n")

surv_obj <- Surv(time  = clinical_clean$OS_months,
                 event = clinical_clean$OS_event)

fit <- survfit(surv_obj ~ 1, data=clinical_clean)

# Plot overall survival
p1 <- ggsurvplot(
  fit,
  data          = clinical_clean,
  risk.table    = TRUE,
  conf.int      = TRUE,
  palette       = "darkblue",
  title         = "Overall Survival-TCGA Ovarian Cancer (n=426)",
  xlab          = "Time (months)",
  ylab          = "Survival Probability",
  risk.table.height = 0.25,
  ggtheme       = theme_bw()
)

pdf(
  file.path(fig_dir, "survival_overall.pdf"),
  width = 10,
  height = 8
)

print(p1)

dev.off()

cat("Overall survival plot saved!\n")

# ── Median survival ───────────────────────────────────────────
cat("\n=== SURVIVAL SUMMARY ===\n")
print(surv_median <- surv_median(fit))
cat("\nMedian overall survival:",
    round(surv_median$median, 1), "months\n")

cat("\n=== SURVIVAL ANALYSIS COMPLETE ===\n")
