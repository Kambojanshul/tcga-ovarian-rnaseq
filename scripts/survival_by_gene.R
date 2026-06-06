library(survival)
library(survminer)
library(ggplot2)

cat("=== GENE-LEVEL SURVIVAL ANALYSIS ===\n")

data_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/data"
fig_dir  <- "/home/anshul/Project/tcga-ovarian-rnaseq/figures"

# ── Load clinical data ────────────────────────────────────────
clinical <- read.table(
  file.path(data_dir, "TCGA_OV_clinical_full.tsv"),
  header=TRUE, sep="\t", fill=TRUE, quote=""
)
colnames(clinical) <- c("days_to_death", "vital_status",
                         "days_to_last_followup", "id", "submitter_id")
clinical$days_to_death <- suppressWarnings(
  as.numeric(as.character(clinical$days_to_death)))
clinical$days_to_last_followup <- suppressWarnings(
  as.numeric(as.character(clinical$days_to_last_followup)))
clinical$OS_time <- ifelse(
  !is.na(clinical$days_to_death),
  clinical$days_to_death,
  clinical$days_to_last_followup)
clinical$OS_event  <- ifelse(clinical$vital_status == "Dead", 1, 0)
clinical$OS_months <- clinical$OS_time / 30.44
clinical <- clinical[!is.na(clinical$OS_time) & clinical$OS_time > 0, ]

# ── Load sample barcode map ───────────────────────────────────
sample_map <- read.csv(file.path(data_dir, "sample_barcode_map.csv"))

# ── Load TCGA expression data ─────────────────────────────────
folders <- list.dirs(data_dir, recursive=FALSE)
folders <- folders[!grepl("GDCdata|gsea", folders)]

count_list <- list()
gene_names_map <- NULL
gene_ids_clean <- NULL

for (folder in folders) {
  tsv_file <- list.files(folder, pattern="*.tsv", full.names=TRUE)
  if (length(tsv_file) == 0) next
  df <- read.table(tsv_file, header=TRUE, sep="\t", comment.char="#")
  df <- df[!grepl("^N_", df$gene_id), ]
  sample_id <- basename(folder)
  count_list[[sample_id]] <- df$unstranded
  if (is.null(gene_names_map)) {
    gene_ids_clean <- gsub("\\..*", "", df$gene_id)
    gene_names_map <- data.frame(
      gene_id   = gene_ids_clean,
      gene_name = df$gene_name,
      stringsAsFactors=FALSE
    )
  }
}

# Build expression matrix
expr_mat <- do.call(cbind, count_list)
rownames(expr_mat) <- gene_ids_clean
keep <- !duplicated(rownames(expr_mat))
expr_mat <- expr_mat[keep, ]

# Rename columns from folder IDs to patient IDs
colnames(expr_mat) <- sample_map$patient_id[
  match(colnames(expr_mat), sample_map$file_id)
]

cat("Expression matrix:", dim(expr_mat), "\n")
cat("Patient IDs in expression:\n")
print(colnames(expr_mat))

# ── Match with clinical ───────────────────────────────────────
common_patients <- intersect(colnames(expr_mat),
                              clinical$submitter_id)
cat("\nPatients matched to clinical data:", 
    length(common_patients), "\n")

expr_matched    <- expr_mat[, common_patients]
clinical_matched <- clinical[
  clinical$submitter_id %in% common_patients, ]

# ── Function to plot KM by gene ───────────────────────────────
plot_km_gene <- function(gene_name_query) {
  
  # Find gene row
  gene_id <- gene_names_map$gene_id[
    gene_names_map$gene_name == gene_name_query
  ][1]
  
  if (is.na(gene_id) || !gene_id %in% rownames(expr_matched)) {
    cat("Gene not found:", gene_name_query, "\n")
    return(NULL)
  }
  
  # Get expression values
  expr_vals <- as.numeric(expr_matched[gene_id, ])
  
  # Create data frame
  df <- data.frame(
    patient_id = common_patients,
    expression = expr_vals
  )
  
  # Split HIGH vs LOW at median
  median_val <- median(df$expression, na.rm=TRUE)
  df$group   <- ifelse(df$expression >= median_val, "High", "Low")
  
  # Merge with clinical
  merged <- merge(df, clinical_matched,
                  by.x="patient_id", by.y="submitter_id")
  
  cat("\nGene:", gene_name_query, "\n")
  cat("High:", sum(merged$group=="High"),
      "| Low:", sum(merged$group=="Low"), "\n")
  cat("Median expression:", round(median_val, 1), "\n")
  
  # Fit KM
  fit <- survfit(
    Surv(OS_months, OS_event) ~ group,
    data=merged
  )
  
  # Log-rank test
  logrank <- survdiff(
    Surv(OS_months, OS_event) ~ group,
    data=merged
  )
  pval <- 1 - pchisq(logrank$chisq, df=1)
  cat("Log-rank p-value:", round(pval, 4), "\n")
  
  # Median survival per group
  med <- surv_median(fit)
  cat("Median survival HIGH:", round(med$median[1], 1), "months\n")
  cat("Median survival LOW:", round(med$median[2], 1), "months\n")
  
  # Plot
  p <- ggsurvplot(
    fit,
    data        = merged,
    pval        = TRUE,
    conf.int    = FALSE,
    palette     = c("#E41A1C", "#377EB8"),
    title       = paste("Survival by", gene_name_query,
                        "Expression"),
    subtitle    = "TCGA Ovarian Cancer",
    xlab        = "Time (months)",
    ylab        = "Survival Probability",
    legend.labs = c("High expression", "Low expression"),
    legend.title = gene_name_query,
    ggtheme     = theme_bw(base_size=13)
  )
  
  # Save
  outfile <- file.path(fig_dir,
                        paste0("survival_", gene_name_query, ".png"))
  png(outfile, width=10, height=7, units="in", res=300)
  print(p$plot)
  dev.off()
  
  cat("Plot saved:", outfile, "\n")
  return(pval)
}

# ── Run for top genes ─────────────────────────────────────────
genes_to_test <- c("CDC20", "HMGA1", "NELFCD", "LSR")

cat("\n=== RUNNING KM FOR TOP GENES ===\n")
results <- list()
for (g in genes_to_test) {
  results[[g]] <- plot_km_gene(g)
}

# ── Summary ───────────────────────────────────────────────────
cat("\n=== SURVIVAL RESULTS SUMMARY ===\n")
cat(sprintf("%-10s %10s %s\n", "Gene", "p-value", "Significant?"))
cat(strrep("-", 35), "\n")
for (g in genes_to_test) {
  if (!is.null(results[[g]])) {
    sig <- ifelse(results[[g]] < 0.05, "YES ***", "no")
    cat(sprintf("%-10s %10.4f %s\n", g, results[[g]], sig))
  }
}
cat("\n=== GENE SURVIVAL ANALYSIS COMPLETE ===\n")
