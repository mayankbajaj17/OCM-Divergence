## ============================================================
## OCM 10-gene signature vs pruned 8-gene signature (SARDH, AHCY removed)
## Evaluates both in TCGA (in-sample) and CGGA (independent), with CGGA z-scored.
##
## Weights are FIXED (the TCGA median LASSO coefficients from the 10-gene run);
## nothing is refitted. Pruning rule: TCGA-only, decided after the dual volcano.
##
## Inputs: the full TCGA (600) and CGGA (913) expression + clinical objects.
##   expr  : data.frame, patients x genes, rownames = patient IDs
##   clin  : data.frame, same rows, columns OS_time, OS_status, IDH_status ("WT"/"MUT")
## ============================================================

library(survival)
library(dplyr)

## ---- CONFIG: point these at your files ----
OUTPUT_DIR       <- "results"
TCGA_RESULTS_RDS <- file.path(OUTPUT_DIR, "tcga_ocm_signature_results.rds")   # needs $expr_mat, $clinical
CGGA_READY_RDS   <- file.path(OUTPUT_DIR, "cgga_ocm_pipeline_ready.rds")      # needs $expr_mat, $clinical
## If the objects are already in memory (expr_mat, clinical, expr_mat_cgga, clinical_cgga) they are used instead.

## ---- fixed weights: TCGA median coefficients from the 10-gene run ----
coef10 <- c(MTHFD2 = -0.456, PCYT2 = -0.232, CEPT1 = 0.244, GLRX = 0.446, GCLM = 0.357,
            SHMT1 = 0.260, AHCY = 0.281, MTHFS = 0.253, SARDH = 0.370, TYMS = 0.664)
coef9  <- coef10[names(coef10) != "SARDH"]                    # final 9-gene signature
coef8  <- coef10[!names(coef10) %in% c("SARDH", "AHCY")]      # sensitivity: AHCY also removed
sigs   <- list(`10-gene` = coef10, `9-gene (SARDH removed)` = coef9,
               `8-gene (SARDH, AHCY removed)` = coef8)

## ---- load ----
if (!exists("expr_mat") || !exists("clinical")) {
  o <- readRDS(TCGA_RESULTS_RDS); expr_mat <- o$expr_mat; clinical <- o$clinical
}
if (!exists("expr_mat_cgga") || !exists("clinical_cgga")) {
  o <- readRDS(CGGA_READY_RDS); expr_mat_cgga <- o$expr_mat; clinical_cgga <- o$clinical
}
expr_mat      <- as.data.frame(expr_mat);      expr_mat_cgga <- as.data.frame(expr_mat_cgga)
stopifnot(all(rownames(expr_mat) == rownames(clinical)),
          all(rownames(expr_mat_cgga) == rownames(clinical_cgga)),
          all(names(coef10) %in% colnames(expr_mat)),
          all(names(coef10) %in% colnames(expr_mat_cgga)))
cat("TCGA n =", nrow(clinical), "| CGGA n =", nrow(clinical_cgga), "\n")

## z-score each signature gene within cohort (idempotent for TCGA, which is already z-scored)
zscore <- function(df, genes) { out <- df[, genes, drop = FALSE]; out[] <- lapply(out, function(v) as.numeric(scale(v))); out }
genes10 <- names(coef10)
Z_tcga  <- zscore(expr_mat, genes10)
Z_cgga  <- zscore(expr_mat_cgga, genes10)
R_cgga  <- expr_mat_cgga[, genes10, drop = FALSE]      # raw CGGA, only for the reproduction check

## ---- evaluate one score in one group ----
eval_group <- function(score, clin, group, label) {
  d <- clin; d$score <- score
  if (group != "Pan-glioma") d <- d[d$IDH_status == group, ]
  d$risk <- ifelse(d$score >= median(d$score), "High", "Low")
  lr  <- survdiff(Surv(OS_time, OS_status) ~ risk, data = d)
  p_lr <- pchisq(lr$chisq, 1, lower.tail = FALSE)          # keeps tiny p-values instead of rounding to 0
  d$score_z <- as.numeric(scale(d$score))                # HR per 1 SD of the score in this group
  cx  <- coxph(Surv(OS_time, OS_status) ~ score_z, data = d)
  ci  <- exp(confint(cx))
  data.frame(label = label, group = ifelse(group == "Pan-glioma", group,
                                           ifelse(group == "WT", "IDH1-wildtype", "IDH1-mutant")),
             n = nrow(d), events = sum(d$OS_status),
             logrank_p = signif(p_lr, 3),
             HR_per_SD = round(exp(coef(cx)), 2),
             CI_low = round(ci[1], 2), CI_high = round(ci[2], 2),
             cox_p = signif(summary(cx)$coefficients[1, "Pr(>|z|)"], 3))
}

score_of <- function(Z, cf) as.numeric(as.matrix(Z[, names(cf), drop = FALSE]) %*% cf)
groups <- c("Pan-glioma", "WT", "MUT")

res <- bind_rows(lapply(names(sigs), function(nm) {
  cf <- sigs[[nm]]
  bind_rows(
    lapply(groups, function(g) cbind(cohort = "TCGA (in-sample)",
                                     eval_group(score_of(Z_tcga, cf), clinical, g, nm))),
    lapply(groups, function(g) cbind(cohort = "CGGA (independent, z-scored)",
                                     eval_group(score_of(Z_cgga, cf), clinical_cgga, g, nm))))
}))
cat("\n=== 10-gene vs 8-gene, fixed weights ===\n"); print(res, row.names = FALSE)

## ---- reproduction check: 10-gene on RAW CGGA, as in the first run (expect p-values close to the report) ----
rep10 <- bind_rows(lapply(groups, function(g)
  cbind(cohort = "CGGA (raw, first-run check)", eval_group(score_of(R_cgga, coef10), clinical_cgga, g, "10-gene"))))
cat("\n=== Reproduction of the first CGGA run (unscaled expression) ===\n"); print(rep10, row.names = FALSE)

write.csv(bind_rows(res, rep10), file.path(OUTPUT_DIR, "OCM_10gene_vs_8gene_evaluation.csv"), row.names = FALSE)
cat("\nSaved", file.path(OUTPUT_DIR, "OCM_10gene_vs_8gene_evaluation.csv"), "\n")
