## ============================================================
## OCM glioma signature - reciprocal DAS pipeline
##
##   Pipeline T: DAS workflow on TCGA  -> gene list T -> tested on all of CGGA
##   Pipeline C: DAS workflow on CGGA  -> gene list C -> tested on all of TCGA
##   Final signature = genes in BOTH lists (same coefficient sign),
##   tested once on the two outer holdouts (20% of each cohort).
##
## DAS workflow (Kondapally et al. 2026) as implemented here:
##   1. Z-score expression within cohort
##   2. 80% working pool / 20% outer holdout (stratified), holdout never used for selection
##   3. 1000 rounds inside the pool: 70% train / 30% test
##      - adjusted Cox per gene (age, gender, grade, IDH), keep p < 0.05
##      - LASSO Cox on the kept genes
##      - risk groups from a cutpoint (surv_cutpoint) set on the train part
##      - a round counts only if the likelihood-ratio test is significant in BOTH train and test
##   4. Per gene: selection frequency, median coefficient, coefficient variance
##   5. Top 10 by frequency, then |median coef| > 0.15 and variance < 0.15
##
## Run AFTER ocm_tcga_DAS_full_pipeline.R and cgga_build_analysis_plots_DAS.R
## (they write results/tcga_ocm_pipeline_ready.rds and results/cgga_ocm_pipeline_ready.rds).
## Smoke test first: set N_TRIALS <- 20.
## ============================================================

library(survival)
library(glmnet)
library(dplyr)
library(survminer)

## ---- CONFIG ----
OUTPUT_DIR  <- "results"
TCGA_READY  <- file.path(OUTPUT_DIR, "tcga_ocm_pipeline_ready.rds")
CGGA_READY  <- file.path(OUTPUT_DIR, "cgga_ocm_pipeline_ready.rds")

N_TRIALS         <- 1000
OUTER_TEST_FRAC  <- 0.20     # DAS: 20% unseen test
INNER_TRAIN_FRAC <- 0.70     # DAS: 70% train / 30% test inside each round
P_CUTOFF         <- 0.05     # adjusted Cox filter (raw p)
TEST_P           <- 0.05     # significance needed in train AND test
TOP_N            <- 10
COEF_MIN         <- 0.15
VAR_MAX          <- 0.15
RISK_SPLIT       <- "cutpoint"   # "cutpoint" (DAS: surv_cutpoint on train) or "median"
SEED_TCGA        <- 2024
SEED_CGGA        <- 2025

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ============================================================
## PART 0 - Load and prepare both cohorts the same way
## ============================================================

tc <- readRDS(TCGA_READY)
cg <- readRDS(CGGA_READY)

clean_clin <- function(cl) {
  g <- tolower(trimws(as.character(cl$gender)))
  cl$gender     <- factor(ifelse(g == "female", "Female", ifelse(g == "male", "Male", NA)),
                          levels = c("Female", "Male"))
  cl$IDH_status <- factor(as.character(cl$IDH_status), levels = c("WT", "MUT"))
  cl$grade      <- droplevels(factor(as.character(cl$grade)))
  cl
}

prep_cohort <- function(expr, clin, genes) {
  clin <- clean_clin(clin)
  stopifnot(all(rownames(expr) == rownames(clin)))
  keep <- complete.cases(clin[, c("OS_time", "OS_status", "gender", "IDH_status", "age", "grade")]) &
          clin$OS_time > 0
  expr <- expr[keep, genes, drop = FALSE]
  clin <- clin[keep, ]
  expr <- as.data.frame(scale(expr))          # z-score within cohort, same for both
  rownames(expr) <- rownames(clin)
  list(expr = expr, clin = clin)
}

common_genes <- intersect(colnames(tc$expr_mat), colnames(cg$expr_mat))
cat("Genes shared by TCGA and CGGA:", length(common_genes), "\n")

TC <- prep_cohort(tc$expr_mat, tc$clinical, common_genes)
CG <- prep_cohort(cg$expr_mat, cg$clinical, common_genes)
cat("TCGA n =", nrow(TC$clin), "| CGGA n =", nrow(CG$clin), "\n")

## ============================================================
## PART 1 - DAS workflow as a function (run once per cohort)
## ============================================================

split_outer <- function(clin, frac_test, seed) {
  set.seed(seed)
  strata <- interaction(clin$IDH_status, clin$OS_status, drop = TRUE)
  test_idx <- unlist(lapply(split(seq_len(nrow(clin)), strata), function(i) {
    i[sample.int(length(i), round(frac_test * length(i)))]
  }))
  list(train = setdiff(seq_len(nrow(clin)), test_idx), test = sort(test_idx))
}

get_cut <- function(score, clin) {
  if (RISK_SPLIT == "median") return(median(score))
  d <- data.frame(time = clin$OS_time, event = clin$OS_status, score = score)
  tryCatch(surv_cutpoint(d, "time", "event", "score", minprop = 0.1)$cutpoint$cutpoint,
           error = function(e) median(score))
}

lr_p <- function(score, clin, cut) {
  grp <- as.integer(score > cut)
  if (length(unique(grp)) < 2 || min(table(grp)) < 5) return(NA_real_)
  fit <- tryCatch(coxph(Surv(clin$OS_time, clin$OS_status) ~ grp), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  summary(fit)$logtest[["pvalue"]]
}

run_das <- function(expr, clin, label, seed) {
  sp <- split_outer(clin, OUTER_TEST_FRAC, seed)
  ex <- expr[sp$train, , drop = FALSE]
  cl <- clin[sp$train, ]
  genes <- colnames(ex)
  cat(sprintf("\n[%s] outer pool n = %d, outer holdout n = %d\n", label, length(sp$train), length(sp$test)))

  set.seed(seed + 1)
  sel <- list(); cf <- list(); n_ok <- 0

  for (t in seq_len(N_TRIALS)) {
    if (t %% 100 == 0) cat(sprintf("  [%s] round %d / %d, successful so far: %d\n", label, t, N_TRIALS, n_ok))
    idx  <- sample.int(nrow(ex), floor(INNER_TRAIN_FRAC * nrow(ex)))
    tr_x <- ex[idx, , drop = FALSE];  tr_c <- cl[idx, ]
    te_x <- ex[-idx, , drop = FALSE]; te_c <- cl[-idx, ]

    ## adjusted Cox per gene
    p <- vapply(genes, function(g) {
      df  <- data.frame(expr = tr_x[[g]], tr_c)
      fit <- tryCatch(suppressWarnings(
        coxph(Surv(OS_time, OS_status) ~ expr + age + gender + grade + IDH_status, data = df)),
        error = function(e) NULL)
      if (is.null(fit)) return(NA_real_)
      co <- summary(fit)$coefficients
      if (!"expr" %in% rownames(co)) NA_real_ else co["expr", "Pr(>|z|)"]
    }, numeric(1))
    keep <- names(p)[!is.na(p) & p < P_CUTOFF]
    if (length(keep) < 2) next

    ## LASSO Cox
    y <- Surv(tr_c$OS_time, tr_c$OS_status)
    cvfit <- tryCatch(cv.glmnet(as.matrix(tr_x[, keep, drop = FALSE]), y,
                                family = "cox", alpha = 1, cox.ties = "efron"),
                      error = function(e) NULL)
    if (is.null(cvfit)) next
    co <- as.matrix(coef(cvfit, s = "lambda.min"))
    nz <- co[co[, 1] != 0, , drop = FALSE]
    if (nrow(nz) == 0) next
    b <- setNames(as.numeric(nz[, 1]), rownames(nz))

    ## DAS rule: significant in BOTH the train and the test part
    s_tr <- as.numeric(as.matrix(tr_x[, names(b), drop = FALSE]) %*% b)
    s_te <- as.numeric(as.matrix(te_x[, names(b), drop = FALSE]) %*% b)
    cut  <- get_cut(s_tr, tr_c)
    p_tr <- lr_p(s_tr, tr_c, cut)
    p_te <- lr_p(s_te, te_c, cut)
    if (!is.na(p_tr) && !is.na(p_te) && p_tr < TEST_P && p_te < TEST_P) {
      n_ok <- n_ok + 1
      sel[[n_ok]] <- names(b)
      cf[[n_ok]]  <- b
    }
  }
  cat(sprintf("[%s] successful rounds: %d / %d\n", label, n_ok, N_TRIALS))
  if (n_ok == 0) stop("No successful rounds for ", label)

  freq <- table(unlist(sel))
  freq_df <- data.frame(gene = names(freq), freq = as.numeric(freq), stringsAsFactors = FALSE)
  coef_df <- bind_rows(lapply(seq_along(cf), function(i)
    data.frame(gene = names(cf[[i]]), coef = as.numeric(cf[[i]]), stringsAsFactors = FALSE)))
  gs <- coef_df %>%
    group_by(gene) %>%
    summarise(median_coef = median(coef), var_coef = stats::var(coef), .groups = "drop") %>%
    left_join(freq_df, by = "gene") %>%
    arrange(desc(freq))

  final <- gs %>%
    slice_head(n = TOP_N) %>%
    filter(abs(median_coef) > COEF_MIN, var_coef < VAR_MAX)

  list(label = label, n_success = n_ok, split = sp, summary = gs, final = final,
       test_expr = expr[sp$test, , drop = FALSE], test_clin = clin[sp$test, ])
}

## ============================================================
## PART 2 - Run both pipelines
## ============================================================

fitT <- run_das(TC$expr, TC$clin, "TCGA", SEED_TCGA)
fitC <- run_das(CG$expr, CG$clin, "CGGA", SEED_CGGA)

cat("\n=== Gene list T (selected in TCGA) ===\n");  print(as.data.frame(fitT$final))
cat("\n=== Gene list C (selected in CGGA) ===\n");  print(as.data.frame(fitC$final))

## ============================================================
## PART 3 - Overlap: genes in both lists with the same coefficient sign
## ============================================================

ov <- inner_join(
  fitT$final %>% select(gene, coef_TCGA = median_coef, freq_TCGA = freq),
  fitC$final %>% select(gene, coef_CGGA = median_coef, freq_CGGA = freq),
  by = "gene") %>%
  filter(sign(coef_TCGA) == sign(coef_CGGA)) %>%
  mutate(coef_combined = (coef_TCGA + coef_CGGA) / 2)

cat("\n=== Overlap signature (same sign in both) ===\n")
print(as.data.frame(ov))
if (nrow(ov) == 0) message("No overlapping genes - consider reporting T and C separately.")

## full gene table for sensitivity: where does each gene stand in each cohort?
gene_compare <- full_join(
  fitT$summary %>% rename(coef_TCGA = median_coef, var_TCGA = var_coef, freq_TCGA = freq),
  fitC$summary %>% rename(coef_CGGA = median_coef, var_CGGA = var_coef, freq_CGGA = freq),
  by = "gene") %>%
  mutate(in_T = gene %in% fitT$final$gene, in_C = gene %in% fitC$final$gene,
         in_overlap = gene %in% ov$gene) %>%
  arrange(desc(in_overlap), desc(in_T + in_C), desc(pmax(freq_TCGA, freq_CGGA, na.rm = TRUE)))

## EXPLORATORY (not pre-specified): genes selected >= 100 rounds in BOTH cohorts, same sign
relaxed <- gene_compare %>%
  filter(!is.na(freq_TCGA), !is.na(freq_CGGA), freq_TCGA >= 100, freq_CGGA >= 100,
         sign(coef_TCGA) == sign(coef_CGGA)) %>%
  select(gene, coef_TCGA, freq_TCGA, coef_CGGA, freq_CGGA)
cat("\n=== Exploratory looser overlap (freq >= 100 in both, same sign; chosen after seeing results) ===\n")
print(as.data.frame(relaxed))
write.csv(relaxed, file.path(OUTPUT_DIR, "DAS_overlap_exploratory_freq100.csv"), row.names = FALSE)

## ============================================================
## PART 4 - Evaluate (coefficients frozen, nothing refitted)
## ============================================================

eval_sig <- function(coefs, expr, clin, dataset, sig) {
  g <- intersect(names(coefs), colnames(expr))
  raw_score <- as.numeric(as.matrix(expr[, g, drop = FALSE]) %*% coefs[g])
  clin$score <- as.numeric(scale(raw_score))   # HR is now per 1 SD of the score, comparable across signatures
  ## HR is reported per 1 SD of the score, so it is comparable across signatures
  ## (a raw-scale HR depends on how large the coefficients happen to be)
  clin$score <- as.numeric(scale(clin$score))
  strata <- list("Pan-Glioma" = rep(TRUE, nrow(clin)),
                 "IDH1-Wildtype" = clin$IDH_status == "WT",
                 "IDH1-Mutant"   = clin$IDH_status == "MUT")
  bind_rows(lapply(names(strata), function(nm) {
    d <- clin[strata[[nm]], ]
    if (nrow(d) < 20 || sum(d$OS_status) < 5) return(NULL)
    cx  <- summary(coxph(Surv(OS_time, OS_status) ~ score, data = d))
    grp <- ifelse(d$score >= median(d$score), "High", "Low")
    lr  <- survdiff(Surv(OS_time, OS_status) ~ grp, data = d)
    data.frame(signature = sig, dataset = dataset, stratum = nm, n = nrow(d), n_genes = length(g),
               HR = cx$coefficients[1, "exp(coef)"],
               HR_lo = cx$conf.int[1, "lower .95"], HR_hi = cx$conf.int[1, "upper .95"],
               p_cox = cx$coefficients[1, "Pr(>|z|)"],
               p_logrank = 1 - pchisq(lr$chisq, df = 1))
  }))
}

coefT  <- setNames(fitT$final$median_coef, fitT$final$gene)
coefC  <- setNames(fitC$final$median_coef, fitC$final$gene)
coefOv <- setNames(ov$coef_combined, ov$gene)

res <- bind_rows(
  ## external checks: each list on the OTHER cohort (whole cohort)
  eval_sig(coefT, CG$expr, CG$clin, "CGGA full (external)", "T: TCGA-derived"),
  eval_sig(coefC, TC$expr, TC$clin, "TCGA full (external)", "C: CGGA-derived"),
  ## each list on its own cohort's untouched 20% holdout
  eval_sig(coefT, fitT$test_expr, fitT$test_clin, "TCGA holdout 20%", "T: TCGA-derived"),
  eval_sig(coefC, fitC$test_expr, fitC$test_clin, "CGGA holdout 20%", "C: CGGA-derived"),
  ## final overlap signature: only the two untouched holdouts are valid tests
  if (nrow(ov) > 0) eval_sig(coefOv, fitT$test_expr, fitT$test_clin, "TCGA holdout 20%", "Overlap"),
  if (nrow(ov) > 0) eval_sig(coefOv, fitC$test_expr, fitC$test_clin, "CGGA holdout 20%", "Overlap")
)

cat("\n=== Results (HR per 1 SD of score; p_cox = Cox on score, p_logrank = median split) ===\n")
print(res %>% mutate(across(c(HR, HR_lo, HR_hi), ~ round(.x, 2)),
                     p_cox = signif(p_cox, 3), p_logrank = signif(p_logrank, 3)),
      row.names = FALSE)

## ============================================================
## PART 5 - Save
## ============================================================

write.csv(res,          file.path(OUTPUT_DIR, "DAS_reciprocal_results.csv"),   row.names = FALSE)
write.csv(ov,           file.path(OUTPUT_DIR, "DAS_overlap_signature.csv"),    row.names = FALSE)
write.csv(gene_compare, file.path(OUTPUT_DIR, "DAS_gene_comparison_TCGA_vs_CGGA.csv"), row.names = FALSE)
saveRDS(list(fitT = fitT, fitC = fitC, overlap = ov, results = res, gene_compare = gene_compare,
             settings = list(N_TRIALS = N_TRIALS, OUTER_TEST_FRAC = OUTER_TEST_FRAC,
                             RISK_SPLIT = RISK_SPLIT, SEED_TCGA = SEED_TCGA, SEED_CGGA = SEED_CGGA)),
        file.path(OUTPUT_DIR, "DAS_reciprocal_results.rds"))
cat("\nSaved results to", OUTPUT_DIR, "\n")
