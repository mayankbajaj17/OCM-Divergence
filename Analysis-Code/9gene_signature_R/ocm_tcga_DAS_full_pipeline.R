## ============================================================
## OCM 64-gene signature: TCGA data build + Cox-Lasso reweighting
## Run top to bottom.
##
## SETUP: edit the paths in the "User configuration" block below to point
## to your local copy of the required files (see README.md for what each
## file is and where to obtain it - TCGA data is not redistributed in this
## repo due to data-use terms).
## ============================================================

library(survival)
library(glmnet)
library(dplyr)
library(TCGAbiolinks)   # only needed for TCGAquery_subtype() in Part 1

## ============================================================
## User configuration - EDIT THESE PATHS
## ============================================================

TCGA_DATA_DIR <- "data/tcga"   # directory containing the two files below

EXPR_MATRIX_FILE <- file.path(TCGA_DATA_DIR, "signature_expression_genes_x_samples_FINAL.tsv")
SURVIVAL_FILE     <- file.path(TCGA_DATA_DIR, "Survival_Raw_Data_IDH1status_TCGA_MTHFR.csv")
## ^ any one of the 64 per-gene GlioVis survival exports works - they all
##   carry the same clinical columns (Sample, survival, status, Gender, etc.)

OUTPUT_DIR <- "results"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ============================================================
## PART 1 — Build expr_mat and clinical from raw files
## ============================================================

## ---- 1a. Expression matrix (64 genes x patients -> patients x 64 genes) ----
raw <- read.delim(EXPR_MATRIX_FILE, header = TRUE, row.names = 1, check.names = FALSE)

## drop normal-tissue samples (barcode sample-type code "11")
sample_type <- substr(colnames(raw), 14, 15)
raw <- raw[, sample_type != "11", drop = FALSE]

## one sample per patient: prefer primary tumor (-01) over recurrent (-02)
patient_id  <- substr(colnames(raw), 1, 12)
sample_code <- substr(colnames(raw), 14, 15)
keep_idx <- tapply(seq_along(patient_id), patient_id, function(idx) {
  primary <- idx[sample_code[idx] == "01"]
  if (length(primary) >= 1) primary[1] else idx[1]
})
raw <- raw[, unlist(keep_idx), drop = FALSE]
colnames(raw) <- substr(colnames(raw), 1, 12)

## transpose to patients x genes, then Z-score each gene within this cohort
expr_mat_raw <- as.data.frame(t(raw))
expr_mat <- as.data.frame(scale(expr_mat_raw))
rownames(expr_mat) <- rownames(expr_mat_raw)
stopifnot(!any(duplicated(rownames(expr_mat))))
cat("expr_mat after dedup/z-score:", dim(expr_mat)[1], "patients x", dim(expr_mat)[2], "genes\n")

## ---- 1b. Survival file (per-gene GlioVis export; any of the 64 carries the same clinical backbone) ----
surv <- read.csv(SURVIVAL_FILE)
surv <- surv %>%
  mutate(
    patient_id = gsub("\\.", "-", Sample),
    OS_time    = as.numeric(survival),
    OS_status  = as.integer(status),
    gender     = Gender
  ) %>%
  select(patient_id, OS_time, OS_status, gender)
stopifnot(sum(duplicated(surv$patient_id)) == 0)

clinical_partial <- surv[match(rownames(expr_mat), surv$patient_id), ]
rownames(clinical_partial) <- rownames(expr_mat)

## drop patients with no survival match
keep1 <- !is.na(clinical_partial$OS_time)
expr_mat <- expr_mat[keep1, , drop = FALSE]
clinical_partial <- clinical_partial[keep1, ]
cat("After survival-file match:", nrow(expr_mat), "patients\n")

## ---- 1c. Age + grade + canonical IDH status: Ceccarelli et al. 2016 (via TCGAbiolinks) ----
subtype_lgg <- TCGAquery_subtype(tumor = "lgg")
subtype_gbm <- TCGAquery_subtype(tumor = "gbm")

grade_data <- bind_rows(subtype_lgg, subtype_gbm) %>%
  transmute(
    patient_id = patient,
    age        = as.numeric(Age..years.at.diagnosis.),
    grade      = factor(Grade, levels = c("G2", "G3", "G4")),
    idh_ceccarelli = ifelse(IDH.status == "Mutant", "MUT",
                      ifelse(IDH.status == "WT", "WT", NA))
  )
stopifnot(sum(duplicated(grade_data$patient_id)) == 0)

grade_matched <- grade_data[match(rownames(expr_mat), grade_data$patient_id), ]
rownames(grade_matched) <- rownames(expr_mat)

## ---- 1d. Assemble final clinical table ----
clinical <- data.frame(
  OS_time    = clinical_partial$OS_time,
  OS_status  = clinical_partial$OS_status,
  gender     = factor(clinical_partial$gender),
  IDH_status = factor(grade_matched$idh_ceccarelli, levels = c("WT", "MUT")),  # Ceccarelli = canonical
  age        = grade_matched$age,
  grade      = grade_matched$grade,
  row.names  = rownames(expr_mat)
)

## drop patients missing age/grade/IDH from Ceccarelli match
keep2 <- !is.na(clinical$age) & !is.na(clinical$grade) & !is.na(clinical$IDH_status)
expr_mat <- expr_mat[keep2, , drop = FALSE]
clinical <- clinical[keep2, ]

## drop non-positive survival times (glmnet's Cox implementation rejects these)
keep3 <- clinical$OS_time > 0
expr_mat <- expr_mat[keep3, , drop = FALSE]
clinical <- clinical[keep3, ]

stopifnot(all(rownames(expr_mat) == rownames(clinical)))
cat("\nFinal TCGA dataset:", nrow(expr_mat), "patients x", ncol(expr_mat), "genes\n")
str(clinical)

saveRDS(list(expr_mat = expr_mat, clinical = clinical),
        file.path(OUTPUT_DIR, "tcga_ocm_pipeline_ready.rds"))

## ============================================================
## PART 1.5 — Outer holdout split (DAS-paper protocol)
## ============================================================
## Per PI direction: "We did this bootstrapping only with 70% data and left
## 30% for testing later in DAS paper." This is a SINGLE, fixed 70/30 split,
## carved out ONCE here, before any bootstrapping:
##   - outer_train (70%): the ONLY data Part 2's 1000-trial bootstrap is
##     allowed to touch. Each trial's own internal 70/30 resample (Part 2's
##     `idx`) happens INSIDE this pool, not the full cohort.
##   - outer_test (30%): never touched during gene selection or coefficient
##     fitting. Evaluated exactly once, in Part 4, as the final held-out
##     test result - distinct from the per-trial internal splits, and from
##     the separate CGGA out-of-sample validation.

set.seed(2024)   # separate seed from the bootstrap seed below, so the outer
                  # split is stable regardless of changes to the bootstrap RNG usage
outer_train_idx <- sample(seq_len(nrow(expr_mat)), size = floor(0.7 * nrow(expr_mat)))
outer_test_idx  <- setdiff(seq_len(nrow(expr_mat)), outer_train_idx)

expr_mat_outer_train <- expr_mat[outer_train_idx, , drop = FALSE]
clinical_outer_train <- clinical[outer_train_idx, ]
expr_mat_outer_test  <- expr_mat[outer_test_idx, , drop = FALSE]
clinical_outer_test  <- clinical[outer_test_idx, ]

cat("\nOuter holdout split (DAS protocol):\n")
cat("  outer_train (bootstrap pool):   ", nrow(expr_mat_outer_train), "patients\n")
cat("  outer_test  (untouched holdout):", nrow(expr_mat_outer_test), "patients\n")

saveRDS(list(outer_train_idx = outer_train_idx, outer_test_idx = outer_test_idx,
             expr_mat_outer_test = expr_mat_outer_test,
             clinical_outer_test = clinical_outer_test),
        file.path(OUTPUT_DIR, "tcga_outer_holdout.rds"))

## ============================================================
## PART 2 — Cox-Lasso bootstrap signature filtering
##           (runs ONLY on expr_mat_outer_train / clinical_outer_train -
##            outer_test is not referenced anywhere below until Part 4)
## ============================================================

set.seed(123)
n_trials      <- 1000
train_frac    <- 0.7      # inner split, applied WITHIN outer_train only
p_cutoff      <- 0.05     # RAW p, not FDR-adjusted (DAS-paper convention;
                            # FDR<0.05 killed every gene at this cohort size - see README)
test_p_cutoff <- 0.05

gene_names <- colnames(expr_mat_outer_train)
selected_genes_list <- list()
coef_list <- list()
step1_genes_list <- list()
trial_success <- 0

for (trial in seq_len(n_trials)) {

  idx <- sample(seq_len(nrow(expr_mat_outer_train)), size = floor(train_frac * nrow(expr_mat_outer_train)))
  train_expr <- expr_mat_outer_train[idx, , drop = FALSE]
  train_clin <- clinical_outer_train[idx, ]
  test_expr  <- expr_mat_outer_train[-idx, , drop = FALSE]
  test_clin  <- clinical_outer_train[-idx, ]

  ## 1. confounder-adjusted Cox per gene (raw p)
  pvals <- setNames(rep(NA_real_, length(gene_names)), gene_names)
  for (g in gene_names) {
    df <- data.frame(expr = train_expr[[g]], train_clin)
    fit <- tryCatch(
      coxph(Surv(OS_time, OS_status) ~ expr + age + gender + grade + IDH_status, data = df),
      error = function(e) NULL, warning = function(w) NULL
    )
    if (!is.null(fit) && "expr" %in% rownames(summary(fit)$coefficients)) {
      pvals[g] <- summary(fit)$coefficients["expr", "Pr(>|z|)"]
    }
  }
  pvals <- pvals[!is.na(pvals)]
  keep <- names(pvals[pvals < p_cutoff])
  step1_genes_list[[trial]] <- keep
  if (length(keep) < 2) next

  ## 2. LASSO Cox on the p<0.05 subset
  x <- as.matrix(train_expr[, keep, drop = FALSE])
  y <- Surv(train_clin$OS_time, train_clin$OS_status)
  cvfit <- tryCatch(cv.glmnet(x, y, family = "cox", alpha = 1, cox.ties = "efron"),
                     error = function(e) NULL)
  if (is.null(cvfit)) next
  co <- coef(cvfit, s = "lambda.min")
  nz <- co[co[, 1] != 0, , drop = FALSE]
  if (nrow(nz) == 0) next
  lasso_genes <- rownames(nz)
  lasso_coefs <- setNames(as.numeric(nz[, 1]), lasso_genes)

  ## 3. validate in held-out 30%
  test_score <- as.numeric(as.matrix(test_expr[, lasso_genes, drop = FALSE]) %*% lasso_coefs)
  test_clin$risk_group <- ifelse(test_score >= median(test_score), "High", "Low")
  sd <- tryCatch(survdiff(Surv(OS_time, OS_status) ~ risk_group, data = test_clin),
                 error = function(e) NULL)
  if (is.null(sd)) next
  p_test <- 1 - pchisq(sd$chisq, df = 1)

  if (p_test < test_p_cutoff) {
    trial_success <- trial_success + 1
    selected_genes_list[[trial_success]] <- lasso_genes
    coef_list[[trial_success]] <- lasso_coefs
  }
}

# Genes per trial passing Step 1 (confounder-adjusted Cox filter)
step1_counts <- lengths(step1_genes_list)
summary(step1_counts)

# Unique genes that EVER passed Step 1, pooled across all 1000 trials
step1_pooled <- unique(unlist(step1_genes_list))
length(step1_pooled)

# How often each gene passed Step 1 (frequency table)
step1_freq <- table(unlist(step1_genes_list))
sort(step1_freq, decreasing = TRUE)

cat("\nSuccessful trials:", trial_success, "/", n_trials, "\n")

## ============================================================
## PART 3 — Frequency + coefficient + variance summarization
## ============================================================

freq_tbl <- table(unlist(selected_genes_list))
freq_df  <- data.frame(gene = names(freq_tbl), freq = as.numeric(freq_tbl))

gene_coef_df <- do.call(rbind, lapply(seq_along(coef_list), function(i) {
  data.frame(gene = names(coef_list[[i]]), coef = coef_list[[i]])
}))

gene_summary <- gene_coef_df %>%
  group_by(gene) %>%
  summarise(median_coef = median(coef), var_coef = stats::var(coef), .groups = "drop") %>%
  left_join(freq_df, by = "gene") %>%
  arrange(desc(freq))

cat("\nFull gene selection summary:\n")
print(gene_summary, n = Inf)

## Looser DAS-style threshold (yields 27 genes - kept for reference/comparison)
final_signature <- gene_summary %>%
  filter(abs(median_coef) > 0.15, var_coef < 0.15) %>%
  arrange(desc(freq))

cat("\nLooser-threshold signature (27 genes):\n")
print(final_signature)

## Final threshold: frequency + coefficient + variance together (10 genes)
final_signature_v2 <- gene_summary %>%
  filter(freq >= 100, abs(median_coef) > 0.2, var_coef < 0.10) %>%
  arrange(desc(freq))

cat("\nFinal filtered signature (10 genes):\n")
print(final_signature_v2)

saveRDS(list(expr_mat = expr_mat, clinical = clinical,
             gene_summary = gene_summary, final_signature = final_signature_v2,
             selected_genes_list = selected_genes_list),
        file.path(OUTPUT_DIR, "tcga_ocm_signature_results.rds"))

write.csv(final_signature_v2, file.path(OUTPUT_DIR, "OCM_final_10gene_signature.csv"), row.names = FALSE)

## ============================================================
## PART 4 — Validation: bootstrap-pool fit vs. untouched outer holdout
## ============================================================

final_coefs <- setNames(final_signature_v2$median_coef, final_signature_v2$gene)

compute_score <- function(expr_df, coefs) {
  g <- intersect(names(coefs), colnames(expr_df))
  as.numeric(as.matrix(expr_df[, g, drop = FALSE]) %*% coefs[g])
}

run_km <- function(clin_df, score_col, label) {
  clin_df$risk_group <- ifelse(clin_df[[score_col]] >= median(clin_df[[score_col]]), "High", "Low")
  sd <- survdiff(Surv(OS_time, OS_status) ~ risk_group, data = clin_df)
  p  <- 1 - pchisq(sd$chisq, df = 1)
  cx <- coxph(Surv(OS_time, OS_status) ~ get(score_col), data = clin_df)
  cat(sprintf("%-25s n=%-4d log-rank p=%.4g  HR=%.3f\n",
              label, nrow(clin_df), p, exp(coef(cx))))
}

## 4a. Fit-pool validation — the 70% the signature was built from (expected
##     to look good; this is not an independent check, just a sanity check
##     that the frozen coefficients reproduce what the bootstrap found)
clinical_outer_train$filtered_score <- compute_score(expr_mat_outer_train, final_coefs)

cat("\n--- TCGA outer_train (70%, bootstrap pool - fit-pool check, not a held-out test) ---\n")
run_km(clinical_outer_train, "filtered_score", "TCGA outer_train Pan-Glioma")
run_km(dplyr::filter(clinical_outer_train, IDH_status == "WT"),  "filtered_score", "TCGA outer_train IDH-WT")
run_km(dplyr::filter(clinical_outer_train, IDH_status == "MUT"), "filtered_score", "TCGA outer_train IDH-Mutant")

## 4b. Outer holdout (30%) — THE held-out test, per DAS-paper protocol.
##     expr_mat_outer_test / clinical_outer_test have not been touched by
##     gene selection, LASSO fitting, or threshold-setting anywhere above.
clinical_outer_test$filtered_score <- compute_score(expr_mat_outer_test, final_coefs)

cat("\n--- TCGA outer_test (30%, untouched holdout - DAS-protocol final test) ---\n")
run_km(clinical_outer_test, "filtered_score", "TCGA outer_test Pan-Glioma")
run_km(dplyr::filter(clinical_outer_test, IDH_status == "WT"),  "filtered_score", "TCGA outer_test IDH-WT")
run_km(dplyr::filter(clinical_outer_test, IDH_status == "MUT"), "filtered_score", "TCGA outer_test IDH-Mutant")

## 4c. Full-cohort score (for CGGA-script compatibility / reporting only —
##     NOT used to select genes or set thresholds; computed after all
##     selection decisions above are already final)
clinical$filtered_score <- compute_score(expr_mat, final_coefs)

saveRDS(list(expr_mat = expr_mat, clinical = clinical,
             expr_mat_outer_train = expr_mat_outer_train, clinical_outer_train = clinical_outer_train,
             expr_mat_outer_test = expr_mat_outer_test, clinical_outer_test = clinical_outer_test,
             gene_summary = gene_summary, final_signature = final_signature_v2,
             selected_genes_list = selected_genes_list),
        file.path(OUTPUT_DIR, "tcga_ocm_signature_results.rds"))
