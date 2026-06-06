library(survival)
library(survminer)
library(ggplot2)
library(gridExtra)

data_dir <- "/home/anshul/Project/tcga-ovarian-rnaseq/data"
fig_dir  <- "/home/anshul/Project/tcga-ovarian-rnaseq/figures"

# Load clinical data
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

fit <- survfit(Surv(OS_months, OS_event) ~ 1, data=clinical)

# Build plot WITHOUT risk table first
p <- ggsurvplot(
  fit,
  data       = clinical,
  risk.table = FALSE,
  conf.int   = TRUE,
  palette    = "darkblue",
  title      = "Overall Survival - TCGA Ovarian Cancer",
  subtitle   = paste("n=426 | Median survival:", 
                     round(surv_median(fit)$median, 1), "months"),
  xlab       = "Time (months)",
  ylab       = "Survival Probability",
  ggtheme    = theme_bw(base_size=13)
)

# Add median survival line manually
p$plot <- p$plot +
  geom_hline(yintercept=0.5, linetype="dashed", 
             color="red", alpha=0.7) +
  annotate("text", x=100, y=0.52,
           label=paste("Median =", 
                       round(surv_median(fit)$median, 1), "months"),
           color="red", size=4)

# Save cleanly
png(file.path(fig_dir, "survival_overall.png"),
    width=10, height=7, units="in", res=300)
print(p$plot)
dev.off()

cat("Survival plot saved!\n")
