## ============================================================
## CGGA data build + validation + plots (TCGA + CGGA)
## Assumes ocm_tcga_full_pipeline.R has already been run and produced
## results/tcga_ocm_signature_results.rds. Edit the CONFIG block below
## to point at your local CGGA data (see README.md for sources).
## ============================================================

library(survival)
library(glmnet)
library(dplyr)
library(survminer)
library(ggplot2)
library(patchwork)   # install.packages("patchwork") if needed

## ============================================================
## CONFIG — edit these paths for your local environment
## ============================================================

CGGA_EXPRESSION_DIR   <- "data/cgga/Expression_Raw_Data_IDH1status_CGGA"   # 63 per-gene CSVs
CGGA_CLINICAL_693     <- "data/cgga/CGGA.mRNAseq_693_clinical.20200506.txt"
CGGA_CLINICAL_325     <- "data/cgga/CGGA.mRNAseq_325_clinical.20200506.txt"
TCGA_RESULTS_RDS      <- "results/tcga_ocm_signature_results.rds"
OUTPUT_DIR            <- "results"

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ============================================================
## PART 0 — Load TCGA results
## ============================================================

if (!exists("final_signature_v2") || !exists("expr_mat") || !exists("clinical")) {
  obj <- readRDS(TCGA_RESULTS_RDS)
  expr_mat            <- obj$expr_mat
  clinical            <- obj$clinical
  final_signature_v2  <- obj$final_signature          # field is named "final_signature" in the saved RDS
  clinical_outer_train <- obj$clinical_outer_train     # TCGA 70% bootstrap pool (if present - outer-holdout version)
  clinical_outer_test  <- obj$clinical_outer_test      # TCGA 30% untouched holdout (if present)
}

final_coefs <- setNames(final_signature_v2$median_coef, final_signature_v2$gene)

compute_score <- function(expr_df, coefs) {
  g <- intersect(names(coefs), colnames(expr_df))
  as.numeric(as.matrix(expr_df[, g, drop = FALSE]) %*% coefs[g])
}
clinical$filtered_score <- compute_score(expr_mat, final_coefs)

## ============================================================
## PART 1 — Build the CGGA expression matrix (63 genes, no pre-merged file)
## ============================================================

gene_files <- list.files(CGGA_EXPRESSION_DIR, pattern = "\\.csv$", full.names = TRUE)

expr_list <- lapply(gene_files, function(f) {
  d <- read.csv(f)
  setNames(d["mRNA"], gsub("\\.csv$", "", basename(f)))
})

samples_cgga <- read.csv(gene_files[1])$Sample
expr_mat_cgga <- as.data.frame(do.call(cbind, expr_list))
rownames(expr_mat_cgga) <- samples_cgga
stopifnot(!any(duplicated(rownames(expr_mat_cgga))))

cat("CGGA expression matrix:", nrow(expr_mat_cgga), "patients x", ncol(expr_mat_cgga), "genes\n")
cat("Genes present in TCGA's 64 but missing from CGGA's set:",
    paste(setdiff(colnames(expr_mat), colnames(expr_mat_cgga)), collapse = ", "), "\n")

## ============================================================
## PART 2 — Build CGGA clinical table from the official CGGA clinical release
## (CGGA.mRNAseq_693_clinical + CGGA.mRNAseq_325_clinical, cgga.org.cn)
## ============================================================

clin693 <- read.delim(CGGA_CLINICAL_693)
clin325 <- read.delim(CGGA_CLINICAL_325)

stopifnot(length(intersect(clin693$CGGA_ID, clin325$CGGA_ID)) == 0)  # confirm disjoint batches

clin_cgga_all <- bind_rows(clin693, clin325)
stopifnot(sum(duplicated(clin_cgga_all$CGGA_ID)) == 0)

clinical_cgga_full <- clin_cgga_all %>%
  transmute(
    CGGA_ID,
    OS_time    = as.numeric(OS),
    OS_status  = as.integer(Censor..alive.0..dead.1.),
    gender     = factor(Gender),
    IDH_status = factor(case_when(
      IDH_mutation_status == "Mutant"   ~ "MUT",
      IDH_mutation_status == "Wildtype" ~ "WT",
      TRUE ~ NA_character_
    ), levels = c("WT", "MUT")),
    age   = as.numeric(Age),
    grade = factor(case_when(
      Grade == "WHO II"  ~ "G2",
      Grade == "WHO III" ~ "G3",
      Grade == "WHO IV"  ~ "G4",
      TRUE ~ NA_character_
    ), levels = c("G2", "G3", "G4"))
  )

## match onto expr_mat_cgga
clinical_cgga_matched <- clinical_cgga_full[match(rownames(expr_mat_cgga), clinical_cgga_full$CGGA_ID), ]
rownames(clinical_cgga_matched) <- rownames(expr_mat_cgga)

keep_cgga <- !is.na(clinical_cgga_matched$OS_time) &
             !is.na(clinical_cgga_matched$IDH_status) &
             !is.na(clinical_cgga_matched$grade) &
             !is.na(clinical_cgga_matched$age)

expr_mat_cgga <- expr_mat_cgga[keep_cgga, , drop = FALSE]
clinical_cgga <- clinical_cgga_matched[keep_cgga, ]

stopifnot(sum(clinical_cgga$OS_time <= 0) == 0)
stopifnot(all(rownames(expr_mat_cgga) == rownames(clinical_cgga)))

cat("\nFinal CGGA dataset:", nrow(expr_mat_cgga), "patients x", ncol(expr_mat_cgga), "genes\n")
str(clinical_cgga)

saveRDS(list(expr_mat = expr_mat_cgga, clinical = clinical_cgga),
        file.path(OUTPUT_DIR, "cgga_ocm_pipeline_ready.rds"))

## ============================================================
## PART 3 — Apply the FROZEN TCGA coefficients to CGGA (no refitting) + validate
## ============================================================
## Per the scholar's suggestion, CGGA is now ALSO split 70/30 (same DAS-style
## outer-holdout structure used for TCGA), instead of being validated as one
## 913-patient block. Nothing about the signature itself changes here -
## final_coefs still come entirely from the TCGA bootstrap, and nothing in
## CGGA is used to select genes or refit coefficients at any point. The split
## only changes HOW the frozen signature's performance is reported in CGGA:
## a 70% "mirror" pool (for symmetry/robustness with the TCGA report) and a
## 30% final held-out test, exactly paralleling TCGA's outer_train/outer_test.

stopifnot(length(setdiff(names(final_coefs), colnames(expr_mat_cgga))) == 0)  # all 10 genes present in CGGA

clinical_cgga$filtered_score <- compute_score(expr_mat_cgga, final_coefs)

set.seed(2024)   # same seed convention as the TCGA outer split, for consistency - NOT linking patients across cohorts
cgga_outer_train_idx <- sample(seq_len(nrow(expr_mat_cgga)), size = floor(0.7 * nrow(expr_mat_cgga)))
cgga_outer_test_idx  <- setdiff(seq_len(nrow(expr_mat_cgga)), cgga_outer_train_idx)

expr_mat_cgga_outer_train <- expr_mat_cgga[cgga_outer_train_idx, , drop = FALSE]
clinical_cgga_outer_train <- clinical_cgga[cgga_outer_train_idx, ]
expr_mat_cgga_outer_test  <- expr_mat_cgga[cgga_outer_test_idx, , drop = FALSE]
clinical_cgga_outer_test  <- clinical_cgga[cgga_outer_test_idx, ]

cat("\nCGGA outer holdout split:\n")
cat("  cgga_outer_train (70%):", nrow(expr_mat_cgga_outer_train), "patients\n")
cat("  cgga_outer_test  (30%, untouched):", nrow(expr_mat_cgga_outer_test), "patients\n")

run_km <- function(clin_df, score_col, label) {
  clin_df$risk_group <- ifelse(clin_df[[score_col]] >= median(clin_df[[score_col]]), "High", "Low")
  sd <- survdiff(Surv(OS_time, OS_status) ~ risk_group, data = clin_df)
  p  <- 1 - pchisq(sd$chisq, df = 1)
  cx <- coxph(Surv(OS_time, OS_status) ~ get(score_col), data = clin_df)
  cat(sprintf("%-25s n=%-4d log-rank p=%.4g  HR=%.3f\n",
              label, nrow(clin_df), p, exp(coef(cx))))
}

cat("\n--- TCGA outer_train (70%, bootstrap pool - fit-pool check) ---\n")
if (exists("clinical_outer_train") && !is.null(clinical_outer_train)) {
  run_km(clinical_outer_train, "filtered_score", "TCGA outer_train Pan-Glioma")
  run_km(dplyr::filter(clinical_outer_train, IDH_status == "WT"),  "filtered_score", "TCGA outer_train IDH-WT")
  run_km(dplyr::filter(clinical_outer_train, IDH_status == "MUT"), "filtered_score", "TCGA outer_train IDH-Mutant")
} else {
  cat("  (not found in TCGA_RESULTS_RDS - re-run the updated ocm_tcga_full_pipeline.R to get this)\n")
}

cat("\n--- TCGA outer_test (30%, untouched holdout - DAS-protocol final test) ---\n")
if (exists("clinical_outer_test") && !is.null(clinical_outer_test)) {
  run_km(clinical_outer_test, "filtered_score", "TCGA outer_test Pan-Glioma")
  run_km(dplyr::filter(clinical_outer_test, IDH_status == "WT"),  "filtered_score", "TCGA outer_test IDH-WT")
  run_km(dplyr::filter(clinical_outer_test, IDH_status == "MUT"), "filtered_score", "TCGA outer_test IDH-Mutant")
} else {
  cat("  (not found in TCGA_RESULTS_RDS - re-run the updated ocm_tcga_full_pipeline.R to get this)\n")
}

cat("\n--- CGGA, full cohort (reference only - kept for comparability with earlier results) ---\n")
run_km(clinical_cgga, "filtered_score", "CGGA full Pan-Glioma")
run_km(dplyr::filter(clinical_cgga, IDH_status == "WT"),  "filtered_score", "CGGA full IDH-WT")
run_km(dplyr::filter(clinical_cgga, IDH_status == "MUT"), "filtered_score", "CGGA full IDH-Mutant")

cat("\n--- CGGA outer_train (70%, mirror pool - fit-pool check, frozen coefs, no refitting) ---\n")
run_km(clinical_cgga_outer_train, "filtered_score", "CGGA outer_train Pan-Glioma")
run_km(dplyr::filter(clinical_cgga_outer_train, IDH_status == "WT"),  "filtered_score", "CGGA outer_train IDH-WT")
run_km(dplyr::filter(clinical_cgga_outer_train, IDH_status == "MUT"), "filtered_score", "CGGA outer_train IDH-Mutant")

cat("\n--- CGGA outer_test (30%, untouched holdout - final cross-cohort test) ---\n")
run_km(clinical_cgga_outer_test, "filtered_score", "CGGA outer_test Pan-Glioma")
run_km(dplyr::filter(clinical_cgga_outer_test, IDH_status == "WT"),  "filtered_score", "CGGA outer_test IDH-WT")
run_km(dplyr::filter(clinical_cgga_outer_test, IDH_status == "MUT"), "filtered_score", "CGGA outer_test IDH-Mutant")

write.csv(final_signature_v2, file.path(OUTPUT_DIR, "OCM_final_10gene_signature.csv"), row.names = FALSE)
saveRDS(final_coefs, file.path(OUTPUT_DIR, "OCM_final_10gene_coefs.rds"))
saveRDS(list(cgga_outer_train_idx = cgga_outer_train_idx, cgga_outer_test_idx = cgga_outer_test_idx,
             clinical_cgga_outer_train = clinical_cgga_outer_train,
             clinical_cgga_outer_test  = clinical_cgga_outer_test),
        file.path(OUTPUT_DIR, "cgga_outer_holdout.rds"))

## ============================================================
## PART 4 — Plots: KM grid (2 cohorts x 3 strata) + forest-style HR comparison
## ============================================================
## Headline figures now use the DAS-protocol outer_test (30%, untouched)
## split for BOTH cohorts, per the scholar's request that CGGA be split the
## same way rather than validated as one independent block. The full-CGGA
## numbers (913 patients, previous design) are kept in the CSV as a reference
## row but are no longer the primary reported result.

use_tcga_outer <- exists("clinical_outer_test") && !is.null(clinical_outer_test)
km_tcga <- if (use_tcga_outer) clinical_outer_test else clinical
km_cgga <- clinical_cgga_outer_test

km_tcga$risk_group <- factor(ifelse(km_tcga$filtered_score >= median(km_tcga$filtered_score),
                                     "High", "Low"), levels = c("Low", "High"))
km_cgga$risk_group <- factor(ifelse(km_cgga$filtered_score >= median(km_cgga$filtered_score),
                                     "High", "Low"), levels = c("Low", "High"))

make_km <- function(df, title) {
  ## split at the median WITHIN this subset (matches run_km, avoids empty groups in strata)
  df$risk_group <- factor(ifelse(df$filtered_score >= median(df$filtered_score), "High", "Low"),
                          levels = c("Low", "High"))
  fit <- survfit(Surv(OS_time, OS_status) ~ risk_group, data = df)
  ggsurvplot(
    fit, data = df,
    pval = TRUE, pval.method = TRUE,
    conf.int = TRUE,
    risk.table = FALSE,
    legend.title = "Risk group",
    legend.labs = c("Low", "High"),
    palette = c("#2C7FB8", "#D7191C"),
    title = title,
    xlab = "Time (months)",
    ylab = "Survival probability",
    ggtheme = theme_bw(base_size = 11)
  )$plot
}

p_tcga_pan <- make_km(km_tcga, "TCGA holdout (30%) - Pan-Glioma")
p_tcga_wt  <- make_km(dplyr::filter(km_tcga, IDH_status == "WT"),  "TCGA holdout (30%) - IDH1-Wildtype")
p_tcga_mut <- make_km(dplyr::filter(km_tcga, IDH_status == "MUT"), "TCGA holdout (30%) - IDH1-Mutant")

p_cgga_pan <- make_km(km_cgga, "CGGA holdout (30%) - Pan-Glioma")
p_cgga_wt  <- make_km(dplyr::filter(km_cgga, IDH_status == "WT"),  "CGGA holdout (30%) - IDH1-Wildtype")
p_cgga_mut <- make_km(dplyr::filter(km_cgga, IDH_status == "MUT"), "CGGA holdout (30%) - IDH1-Mutant")

km_grid <- (p_tcga_pan | p_tcga_wt | p_tcga_mut) /
           (p_cgga_pan | p_cgga_wt | p_cgga_mut)

ggsave(file.path(OUTPUT_DIR, "OCM_signature_KM_grid.png"), km_grid, width = 15, height = 9, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "OCM_signature_KM_grid.pdf"), km_grid, width = 15, height = 9)

## forest-style HR comparison
get_hr_row <- function(df, cohort, stratum) {
  cx <- coxph(Surv(OS_time, OS_status) ~ filtered_score, data = df)
  s  <- summary(cx)
  data.frame(
    cohort  = cohort, stratum = stratum,
    HR    = s$coefficients[1, "exp(coef)"],
    lower = s$conf.int[1, "lower .95"],
    upper = s$conf.int[1, "upper .95"],
    p     = s$coefficients[1, "Pr(>|z|)"]
  )
}

forest_df <- bind_rows(
  get_hr_row(km_tcga, "TCGA holdout (30%)", "Pan-Glioma"),
  get_hr_row(dplyr::filter(km_tcga, IDH_status == "WT"),  "TCGA holdout (30%)", "IDH1-Wildtype"),
  get_hr_row(dplyr::filter(km_tcga, IDH_status == "MUT"), "TCGA holdout (30%)", "IDH1-Mutant"),
  get_hr_row(km_cgga, "CGGA holdout (30%)", "Pan-Glioma"),
  get_hr_row(dplyr::filter(km_cgga, IDH_status == "WT"),  "CGGA holdout (30%)", "IDH1-Wildtype"),
  get_hr_row(dplyr::filter(km_cgga, IDH_status == "MUT"), "CGGA holdout (30%)", "IDH1-Mutant"),
  get_hr_row(clinical_cgga, "CGGA full (reference)", "Pan-Glioma"),
  get_hr_row(dplyr::filter(clinical_cgga, IDH_status == "WT"),  "CGGA full (reference)", "IDH1-Wildtype"),
  get_hr_row(dplyr::filter(clinical_cgga, IDH_status == "MUT"), "CGGA full (reference)", "IDH1-Mutant")
)
forest_df$stratum <- factor(forest_df$stratum, levels = c("IDH1-Mutant", "IDH1-Wildtype", "Pan-Glioma"))
forest_df$cohort  <- factor(forest_df$cohort, levels = c("TCGA holdout (30%)", "CGGA holdout (30%)", "CGGA full (reference)"))

forest_plot <- ggplot(forest_df, aes(x = HR, y = stratum, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2,
                  position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("TCGA holdout (30%)" = "#D7191C",
                                 "CGGA holdout (30%)" = "#2C7FB8",
                                 "CGGA full (reference)" = "#999999")) +
  scale_x_continuous(trans = "log2") +
  labs(title = "10-gene reweighted signature: HR (95% CI) by cohort and IDH stratum",
       subtitle = "DAS-protocol outer holdout (30%, untouched) in both cohorts; CGGA full cohort shown as reference",
       x = "Hazard ratio (log scale)", y = NULL, color = "Cohort") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top")

ggsave(file.path(OUTPUT_DIR, "OCM_signature_forest_plot.png"), forest_plot, width = 9, height = 4.5, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "OCM_signature_forest_plot.pdf"), forest_plot, width = 9, height = 4.5)

print(forest_df)
write.csv(forest_df, file.path(OUTPUT_DIR, "OCM_HR_comparison_TCGA_CGGA.csv"), row.names = FALSE)

cat("\nSaved outputs to:", OUTPUT_DIR, "\n")
