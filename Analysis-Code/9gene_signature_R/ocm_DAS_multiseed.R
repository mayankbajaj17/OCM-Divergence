## ============================================================
## OCM glioma signature - multi-seed stability check for the reciprocal DAS pipeline
##
## Repeats the whole reciprocal pipeline (DAS on TCGA, DAS on CGGA, overlap,
## holdout test) with several random seeds. A seed fixes (a) which patients go
## into the outer 20% holdout and (b) which patients land in each of the 1000
## inner train/test rounds. If the consensus genes are real, the same genes
## should keep coming back whichever seed is used.
##
## It reuses the function definitions and settings from
## ocm_DAS_reciprocal_pipeline.R, so the two scripts cannot drift apart.
## Run ocm_tcga_DAS_full_pipeline.R and cgga_build_analysis_plots_DAS.R first
## (they write the *_pipeline_ready.rds files).
##
## Smoke test first: set N_TRIALS_OVERRIDE <- 20 and SEEDS <- c(11, 22).
## ============================================================

library(survival)
library(glmnet)
library(dplyr)
library(survminer)
library(ggplot2)
library(parallel)

## ---- CONFIG ----
PIPELINE_SCRIPT  <- "ocm_DAS_reciprocal_pipeline.R"      # path to the reciprocal pipeline script
OUTPUT_DIR       <- "results"
TCGA_READY       <- file.path(OUTPUT_DIR, "tcga_ocm_pipeline_ready.rds")
CGGA_READY       <- file.path(OUTPUT_DIR, "cgga_ocm_pipeline_ready.rds")
SEED_DIR         <- file.path(OUTPUT_DIR, "multiseed")   # one checkpoint file per seed

SEEDS            <- c(11, 22, 33, 44, 55)
N_CORES          <- 1          # >1 runs seeds in parallel (Linux/Mac); each seed runs two 1000-round pipelines
N_TRIALS_OVERRIDE <- NA        # e.g. 20 for a smoke test; NA keeps the pipeline's value (1000)

PRIMARY_MIN_FREQ <- 200        # core rule: selected >= this many rounds in BOTH cohorts, same sign
SENS_MIN_FREQ    <- 100        # sensitivity tier
CURVE_CUTOFFS    <- seq(50, 600, by = 25)
STABLE_FRACTION  <- 0.8        # a gene is "stable" if it passes the core rule in >= 80% of seeds

dir.create(SEED_DIR, showWarnings = FALSE, recursive = TRUE)

## ============================================================
## PART 0 - Load settings and functions from the reciprocal pipeline
## (only top-level function definitions and the named settings are evaluated;
##  nothing else in that script is run)
## ============================================================

setting_names <- c("N_TRIALS", "OUTER_TEST_FRAC", "INNER_TRAIN_FRAC", "P_CUTOFF", "TEST_P",
                   "TOP_N", "COEF_MIN", "VAR_MAX", "RISK_SPLIT")
src <- as.list(parse(file = PIPELINE_SCRIPT, keep.source = FALSE))
for (e in src) {
  if (is.call(e) && identical(e[[1]], as.name("<-"))) {
    is_fun  <- is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))
    is_sett <- is.name(e[[2]]) && as.character(e[[2]]) %in% setting_names
    if (is_fun || is_sett) eval(e, globalenv())
  }
}
if (!is.na(N_TRIALS_OVERRIDE)) N_TRIALS <- N_TRIALS_OVERRIDE
stopifnot(exists("run_das"), exists("eval_sig"), exists("prep_cohort"))
cat("Settings: N_TRIALS =", N_TRIALS, "| outer holdout =", OUTER_TEST_FRAC,
    "| risk split =", RISK_SPLIT, "| seeds =", paste(SEEDS, collapse = ", "), "\n")

## ---- data (same preparation as the pipeline) ----
tc <- readRDS(TCGA_READY)
cg <- readRDS(CGGA_READY)
common_genes <- intersect(colnames(tc$expr_mat), colnames(cg$expr_mat))
TC <- prep_cohort(tc$expr_mat, tc$clinical, common_genes)
CG <- prep_cohort(cg$expr_mat, cg$clinical, common_genes)
cat("TCGA n =", nrow(TC$clin), "| CGGA n =", nrow(CG$clin), "| shared genes =", length(common_genes), "\n")

## ============================================================
## PART 1 - One seed = full reciprocal pipeline + overlap tiers + holdout tests
## ============================================================

run_one_seed <- function(s) {
  ckpt <- file.path(SEED_DIR, sprintf("seed_%s.rds", s))
  if (file.exists(ckpt)) { cat("Seed", s, "already done, loading checkpoint\n"); return(readRDS(ckpt)) }

  fitT <- run_das(TC$expr, TC$clin, paste0("TCGA seed ", s), s)
  fitC <- run_das(CG$expr, CG$clin, paste0("CGGA seed ", s), s + 100)

  gcmp <- full_join(
    fitT$summary %>% rename(coef_TCGA = median_coef, var_TCGA = var_coef, freq_TCGA = freq),
    fitC$summary %>% rename(coef_CGGA = median_coef, var_CGGA = var_coef, freq_CGGA = freq),
    by = "gene")

  ok <- gcmp %>%
    filter(!is.na(freq_TCGA), !is.na(freq_CGGA), sign(coef_TCGA) == sign(coef_CGGA)) %>%
    mutate(coef_comb = (coef_TCGA + coef_CGGA) / 2)

  tiers <- list(
    core     = filter(ok, freq_TCGA >= PRIMARY_MIN_FREQ, freq_CGGA >= PRIMARY_MIN_FREQ),
    extended = filter(ok, freq_TCGA >= SENS_MIN_FREQ,    freq_CGGA >= SENS_MIN_FREQ))

  curve <- data.frame(seed = s, cutoff = CURVE_CUTOFFS,
                      n_genes = vapply(CURVE_CUTOFFS, function(k)
                        sum(ok$freq_TCGA >= k & ok$freq_CGGA >= k), numeric(1)))

  ## each tier tested once on THIS seed's two untouched holdouts (coefficients frozen)
  hold <- bind_rows(lapply(names(tiers), function(nm) {
    co <- tiers[[nm]]
    if (nrow(co) == 0) return(NULL)
    cf <- setNames(co$coef_comb, co$gene)
    bind_rows(eval_sig(cf, fitT$test_expr, fitT$test_clin, "TCGA holdout 20%", nm),
              eval_sig(cf, fitC$test_expr, fitC$test_clin, "CGGA holdout 20%", nm))
  }))
  if (nrow(hold) > 0) hold$seed <- s

  out <- list(seed = s, gcmp = gcmp, curve = curve, hold = hold,
              genes = lapply(tiers, function(t) t$gene),
              n_success = c(TCGA = fitT$n_success, CGGA = fitC$n_success))
  saveRDS(out, ckpt)
  out
}

## ============================================================
## PART 2 - Run all seeds
## ============================================================

res_list <- if (N_CORES > 1) {
  mclapply(SEEDS, run_one_seed, mc.cores = N_CORES, mc.preschedule = FALSE)
} else {
  lapply(SEEDS, run_one_seed)
}
failed <- vapply(res_list, function(r) inherits(r, "try-error") || !is.list(r), logical(1))
if (any(failed)) warning("Seeds failed: ", paste(SEEDS[failed], collapse = ", "),
                         " - re-run the script, finished seeds are loaded from checkpoints")
res_list <- res_list[!failed]
n_seeds  <- length(res_list)
stopifnot(n_seeds >= 2)

## ============================================================
## PART 3 - Stability summaries
## ============================================================

## 3a. per seed: successful rounds and the genes passing each tier
seed_tbl <- bind_rows(lapply(res_list, function(r) data.frame(
  seed = r$seed, success_TCGA = r$n_success[["TCGA"]], success_CGGA = r$n_success[["CGGA"]],
  n_core = length(r$genes$core), core_genes = paste(r$genes$core, collapse = ", "),
  n_extended = length(r$genes$extended), extended_genes = paste(r$genes$extended, collapse = ", "))))
cat("\n=== Per seed ===\n"); print(seed_tbl, row.names = FALSE)

## 3b. per gene: in how many seeds does it pass?
gene_long <- bind_rows(lapply(res_list, function(r) mutate(r$gcmp, seed = r$seed)))
stab <- gene_long %>%
  filter(!is.na(freq_TCGA), !is.na(freq_CGGA), sign(coef_TCGA) == sign(coef_CGGA)) %>%
  group_by(gene) %>%
  summarise(seeds_core     = sum(freq_TCGA >= PRIMARY_MIN_FREQ & freq_CGGA >= PRIMARY_MIN_FREQ),
            seeds_extended = sum(freq_TCGA >= SENS_MIN_FREQ    & freq_CGGA >= SENS_MIN_FREQ),
            median_freq_TCGA = median(freq_TCGA), median_freq_CGGA = median(freq_CGGA),
            median_coef_TCGA = round(median(coef_TCGA), 3), median_coef_CGGA = round(median(coef_CGGA), 3),
            .groups = "drop") %>%
  arrange(desc(seeds_core), desc(seeds_extended), desc(median_freq_TCGA + median_freq_CGGA)) %>%
  mutate(seeds_total = n_seeds)
cat(sprintf("\n=== Gene stability (passes in how many of %d seeds) ===\n", n_seeds))
print(as.data.frame(head(stab, 20)), row.names = FALSE)

stable_core <- stab$gene[stab$seeds_core >= ceiling(STABLE_FRACTION * n_seeds)]
cat(sprintf("\nStable core (core rule in >= %d of %d seeds): %s\n",
            ceiling(STABLE_FRACTION * n_seeds), n_seeds,
            if (length(stable_core)) paste(stable_core, collapse = ", ") else "none"))

## 3c. holdout performance of each tier across seeds
hold_all <- bind_rows(lapply(res_list, `[[`, "hold"))
if (nrow(hold_all) > 0) {
  hold_sum <- hold_all %>%
    group_by(signature, dataset, stratum) %>%
    summarise(seeds = n(), median_n = median(n), median_HR_per_SD = round(median(HR), 2),
              median_p_cox = signif(median(p_cox), 3), worst_p_cox = signif(max(p_cox), 3),
              seeds_p_cox_below_0.05 = sum(p_cox < 0.05), .groups = "drop") %>%
    arrange(signature, dataset, stratum)
  cat("\n=== Holdout performance across seeds (each seed has its own untouched 20% holdouts) ===\n")
  print(as.data.frame(hold_sum), row.names = FALSE)
}

## 3d. threshold curve for every seed (Figure S1 equivalent)
curves <- bind_rows(lapply(res_list, `[[`, "curve"))
p <- ggplot(curves, aes(cutoff, n_genes, colour = factor(seed), group = seed)) +
  geom_step(linewidth = 0.8) +
  geom_vline(xintercept = PRIMARY_MIN_FREQ, linetype = "dashed", colour = "grey40") +
  labs(x = "Minimum selections in each cohort (of 1000 rounds)",
       y = "Genes passing in both cohorts, same sign", colour = "Seed") +
  theme_bw(base_size = 12)
ggsave(file.path(OUTPUT_DIR, "DAS_multiseed_threshold_curves.png"), p, width = 7, height = 4.5, dpi = 300)

## ============================================================
## PART 4 - Save
## ============================================================

write.csv(seed_tbl, file.path(OUTPUT_DIR, "DAS_multiseed_per_seed.csv"), row.names = FALSE)
write.csv(stab,     file.path(OUTPUT_DIR, "DAS_multiseed_gene_stability.csv"), row.names = FALSE)
write.csv(hold_all, file.path(OUTPUT_DIR, "DAS_multiseed_holdout_results.csv"), row.names = FALSE)
write.csv(curves,   file.path(OUTPUT_DIR, "DAS_multiseed_threshold_curves.csv"), row.names = FALSE)
saveRDS(res_list,   file.path(OUTPUT_DIR, "DAS_multiseed_all.rds"))
cat("\nSaved multi-seed results to", OUTPUT_DIR, "\n")
