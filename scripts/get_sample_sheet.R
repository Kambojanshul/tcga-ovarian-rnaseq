library(TCGAbiolinks)

data_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/data"

# Get file IDs from our downloaded folders
folders <- list.dirs(data_dir, recursive=FALSE)
folders <- folders[!grepl("GDCdata|gsea", folders)]
file_ids <- basename(folders)

cat("Our file IDs:\n")
print(file_ids)
cat("Total:", length(file_ids), "\n")

# Query GDC to get patient barcodes for these file IDs
query <- GDCquery(
  project       = "TCGA-OV",
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# Get full results table
results <- getResults(query)

# Filter to our 21 files
our_samples <- results[results$id %in% file_ids, ]

cat("\nMatched samples:", nrow(our_samples), "\n")
cat("\nColumns available:\n")
print(colnames(our_samples))

# Extract the mapping we need
sample_map <- data.frame(
  file_id    = our_samples$id,
  patient_id = substr(our_samples$cases, 1, 12),
  barcode    = our_samples$cases,
  sample_type = our_samples$sample_type
)

cat("\nSample mapping:\n")
print(sample_map)

# Save
write.csv(sample_map,
          file.path(data_dir, "sample_barcode_map.csv"),
          row.names=FALSE)
cat("\nSample map saved!\n")
