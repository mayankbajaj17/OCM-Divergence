## ============================================================
## 9-gene weighted OCM signature: two robustness analyses
##
##  A. Multivariable Cox: is the score prognostic AFTER adjusting for age, gender
##     and grade (and IDH status in the pan-glioma group)? Also the added value of the
##     score over the clinical variables (likelihood-ratio test, C-index).
##  B. Leave-one-gene-out: drop each gene from the score (all other weights fixed,
##     nothing refitted) and see how much the HR per SD changes. Shows whether one
##     gene, for example TYMS, is carrying the signature.
##
## Weights are the fixed TCGA median LASSO coefficients. CGGA is z-scored like TCGA.
## TCGA results are in-sample; CGGA is the independent test.
## ============================================================

library(survival)
library(dplyr)
library(ggplot2)

## ---- CONFIG (same files as ocm_final_figures_9gene.R) ----
OUT_DIR        <- "/home/zahara/mayank/R_scripts/10to8"
TCGA_RDS       <- file.path(OUT_DIR, "tcga_ocm_signature_results.rds")   # $expr_mat, $clinical (600)
CGGA_RDS       <- file.path(OUT_DIR, "cgga_ocm_pipeline_ready.rds")      # $expr_mat, $clinical (916)
SIG_CSV        <- "/home/zahara/mayank/R_scripts/OCM_final_9gene_signature.csv"
DAYS_PER_MONTH <- 30.4375
dir.create(OUT_DIR, showWarnings = FALSE)

## ---- weights ----
if (file.exists(SIG_CSV)) {
  sig <- read.csv(SIG_CSV); coefs <- setNames(sig$median_coef, sig$gene)
} else {
  coefs <- c(MTHFD2 = -0.455527542268792, PCYT2 = -0.231918283321296, CEPT1 = 0.243706702149685,
             GLRX = 0.446227818865126, GCLM = 0.356736809005353, SHMT1 = 0.260459459699118,
             AHCY = 0.281259668301507, MTHFS = 0.253168215198106, TYMS = 0.664107051751099)
}
stopifnot(length(coefs) == 9, !"SARDH" %in% names(coefs))
g9 <- names(coefs)

## ---- load ----
if (!exists("expr_mat") || !exists("clinical")) {
  o <- readRDS(TCGA_RDS); expr_mat <- o$expr_mat; clinical <- o$clinical
}
if (!exists("expr_mat_cgga") || !exists("clinical_cgga")) {
  o <- readRDS(CGGA_RDS); expr_mat_cgga <- o$expr_mat; clinical_cgga <- o$clinical
}
stopifnot(all(rownames(expr_mat) == rownames(clinical)),
          all(rownames(expr_mat_cgga) == rownames(clinical_cgga)),
          all(g9 %in% colnames(expr_mat)), all(g9 %in% colnames(expr_mat_cgga)))

## ---- clean covariates (stray spaces or case variants break coxph) ----
clean_gender <- function(x) {
  g <- tolower(trimws(as.character(x)))
  factor(ifelse(g == "female", "Female", ifelse(g == "male", "Male", NA)), levels = c("Female", "Male"))
}
prep_clin <- function(cl, days = FALSE) {
  cl$gender     <- clean_gender(cl$gender)
  cl$grade      <- factor(as.character(cl$grade), levels = c("G2", "G3", "G4"))
  cl$IDH_status <- factor(as.character(cl$IDH_status), levels = c("WT", "MUT"))
  cl$time_months <- if (days) cl$OS_time / DAYS_PER_MONTH else cl$OS_time
  cl
}
clinical      <- prep_clin(clinical, days = FALSE)       # TCGA time in months
clinical_cgga <- prep_clin(clinical_cgga, days = TRUE)   # CGGA time in days -> months
cat("TCGA n =", nrow(clinical), "| CGGA n =", nrow(clinical_cgga), "\n")

## ---- z-scored signature genes, one matrix per cohort ----
zs <- function(df, g) { x <- df[, g, drop = FALSE]; x[] <- lapply(x, function(v) as.numeric(scale(v))); x }
Z_t <- zs(expr_mat, g9); Z_c <- zs(expr_mat_cgga, g9)
score_from <- function(Z, cf) as.numeric(as.matrix(Z[, names(cf), drop = FALSE]) %*% cf)

cohorts <- list(TCGA = list(clin = clinical, Z = Z_t), CGGA = list(clin = clinical_cgga, Z = Z_c))
groups  <- c("Pan-glioma", "WT", "MUT")
group_label <- c("Pan-glioma" = "Pan-glioma", "WT" = "IDH1-wildtype", "MUT" = "IDH1-mutant")

## one analysis group with its own standardised score and median split
make_group <- function(clin, score, group) {
  d <- clin; d$score <- score
  if (group != "Pan-glioma") d <- d[d$IDH_status == group, ]
  d$score_z    <- as.numeric(scale(d$score))                       # HR per 1 SD within the group
  d$risk_group <- factor(ifelse(d$score >= median(d$score), "High", "Low"), levels = c("Low", "High"))
  d
}

## ============================================================
## A. Multivariable Cox
## ============================================================
adj_one <- function(d, cohort, group) {
  covars <- c("age", "gender", "grade", if (group == "Pan-glioma") "IDH_status")
  d <- d[complete.cases(d[, c("time_months", "OS_status", "score_z", covars)]), ]
  d$grade <- droplevels(d$grade); d$gender <- droplevels(d$gender); d$IDH_status <- droplevels(d$IDH_status)
  ## drop a factor covariate that has only one level in this group
  covars <- covars[vapply(covars, function(v) !is.factor(d[[v]]) || nlevels(d[[v]]) >= 2, logical(1))]
  rhs_clin <- paste(covars, collapse = " + ")
  f_full <- as.formula(paste("Surv(time_months, OS_status) ~ score_z +", rhs_clin))
  f_clin <- as.formula(paste("Surv(time_months, OS_status) ~", rhs_clin))
  fit_full <- coxph(f_full, data = d); fit_clin <- coxph(f_clin, data = d)

  ci <- summary(fit_full)$conf.int["score_z", ]
  p  <- summary(fit_full)$coefficients["score_z", "Pr(>|z|)"]
  lr_p <- pchisq(2 * (fit_full$loglik[2] - fit_clin$loglik[2]), df = 1, lower.tail = FALSE)

  coef_tab <- data.frame(cohort = cohort, group = group_label[[group]],
                         term = rownames(summary(fit_full)$coefficients),
                         HR = summary(fit_full)$conf.int[, "exp(coef)"],
                         lower = summary(fit_full)$conf.int[, "lower .95"],
                         upper = summary(fit_full)$conf.int[, "upper .95"],
                         p = summary(fit_full)$coefficients[, "Pr(>|z|)"], row.names = NULL)

  list(summary = data.frame(cohort = cohort, group = group_label[[group]], n = nrow(d), events = sum(d$OS_status),
                            adjusted_for = rhs_clin,
                            adj_HR_per_SD = unname(ci["exp(coef)"]), lower = unname(ci["lower .95"]),
                            upper = unname(ci["upper .95"]), adj_p = p, LR_p_added_value = lr_p,
                            C_clinical_only = summary(fit_clin)$concordance[1],
                            C_clinical_plus_score = summary(fit_full)$concordance[1]),
       coefs = coef_tab)
}

adj_res <- lapply(names(cohorts), function(ch) lapply(groups, function(g) {
  d <- make_group(cohorts[[ch]]$clin, score_from(cohorts[[ch]]$Z, coefs), g)
  adj_one(d, ch, g)
}))
adj_res <- unlist(adj_res, recursive = FALSE)
adj_summary <- bind_rows(lapply(adj_res, `[[`, "summary"))
adj_coefs   <- bind_rows(lapply(adj_res, `[[`, "coefs"))
adj_summary$delta_C <- adj_summary$C_clinical_plus_score - adj_summary$C_clinical_only

cat("\n=== A. Multivariable Cox: score adjusted for age, gender, grade (+IDH in pan-glioma) ===\n")
print(transform(adj_summary,
                adj_HR_per_SD = round(adj_HR_per_SD, 2), lower = round(lower, 2), upper = round(upper, 2),
                adj_p = signif(adj_p, 3), LR_p_added_value = signif(LR_p_added_value, 3),
                C_clinical_only = round(C_clinical_only, 3), C_clinical_plus_score = round(C_clinical_plus_score, 3),
                delta_C = round(delta_C, 3)), row.names = FALSE)
cat("\nNote: TCGA rows are in-sample (score fitted on these patients), so its added value is optimistic.\n")
write.csv(adj_summary, file.path(OUT_DIR, "OCM_9gene_multivariable_summary.csv"), row.names = FALSE)
write.csv(adj_coefs,   file.path(OUT_DIR, "OCM_9gene_multivariable_all_terms.csv"), row.names = FALSE)

## ============================================================
## B. Leave-one-gene-out (weights fixed, no refitting)
## ============================================================
unadj_one <- function(d) {
  lr <- survdiff(Surv(time_months, OS_status) ~ risk_group, data = d)
  cx <- coxph(Surv(time_months, OS_status) ~ score_z, data = d)
  ci <- summary(cx)$conf.int[1, ]
  data.frame(HR = unname(ci["exp(coef)"]), lower = unname(ci["lower .95"]), upper = unname(ci["upper .95"]),
             logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE))
}

loo_sets <- c(list(`none (full 9-gene)` = coefs),
              setNames(lapply(g9, function(g) coefs[names(coefs) != g]), paste0("minus ", g9)))
loo <- bind_rows(lapply(names(loo_sets), function(nm) {
  cf <- loo_sets[[nm]]
  bind_rows(lapply(names(cohorts), function(ch) bind_rows(lapply(groups, function(g) {
    d <- make_group(cohorts[[ch]]$clin, score_from(cohorts[[ch]]$Z, cf), g)
    cbind(dropped = nm, cohort = ch, group = group_label[[g]], n_genes = length(cf), unadj_one(d))
  }))))
}))
full_hr <- loo %>% filter(dropped == "none (full 9-gene)") %>% select(cohort, group, HR_full = HR)
loo <- loo %>% left_join(full_hr, by = c("cohort", "group")) %>%
  mutate(pct_change_HR = 100 * (HR / HR_full - 1))

cat("\n=== B. Leave-one-gene-out: HR per SD when each gene is removed ===\n")
wide <- loo %>% mutate(cell = sprintf("%.2f", HR)) %>%
  select(dropped, cohort, group, cell) %>%
  tidyr::pivot_wider(names_from = c(cohort, group), values_from = cell, names_sep = " | ")
print(as.data.frame(wide), row.names = FALSE)

cat("\nLargest change in HR per SD from dropping any single gene, by group:\n")
print(loo %>% filter(dropped != "none (full 9-gene)") %>% group_by(cohort, group) %>%
        slice_max(abs(pct_change_HR), n = 1) %>%
        transmute(cohort, group, gene_dropped = sub("minus ", "", dropped),
                  HR_full = round(HR_full, 2), HR_after = round(HR, 2), pct_change = round(pct_change_HR, 1)) %>%
        as.data.frame(), row.names = FALSE)
cat("\nIs every leave-one-out HR still significant (log-rank p < 0.05)? \n")
print(loo %>% filter(dropped != "none (full 9-gene)") %>% group_by(cohort, group) %>%
        summarise(all_significant = all(logrank_p < 0.05), worst_p = signif(max(logrank_p), 3), .groups = "drop") %>%
        as.data.frame(), row.names = FALSE)
write.csv(loo, file.path(OUT_DIR, "OCM_9gene_leave_one_out.csv"), row.names = FALSE)

## ---- figure: HR per SD after dropping each gene ----
pdat <- loo %>% filter(dropped != "none (full 9-gene)") %>%
  mutate(gene = sub("minus ", "", dropped),
         panel = paste(cohort, group, sep = ": "),
         panel = factor(panel, levels = c("TCGA: Pan-glioma", "TCGA: IDH1-wildtype", "TCGA: IDH1-mutant",
                                          "CGGA: Pan-glioma", "CGGA: IDH1-wildtype", "CGGA: IDH1-mutant")))
fulldat <- full_hr %>% mutate(panel = factor(paste(cohort, group, sep = ": "), levels = levels(pdat$panel)))
p <- ggplot(pdat, aes(HR, reorder(gene, HR))) +
  geom_vline(data = fulldat, aes(xintercept = HR_full), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 1, color = "grey80") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25, color = "grey55") +
  geom_point(size = 2.4, color = "#2C7FB8") +
  facet_wrap(~panel, scales = "free_x", ncol = 3) +
  labs(title = "Leave-one-gene-out: HR per 1 SD of the score",
       subtitle = "Each point = score without that gene (weights fixed). Dashed line = full 9-gene score.",
       x = "Hazard ratio per 1 SD (95% CI)", y = "Gene removed") +
  theme_bw(base_size = 11)
ggsave(file.path(OUT_DIR, "OCM_9gene_leave_one_out.png"), p, width = 12, height = 7, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_leave_one_out.pdf"), p, width = 12, height = 7)

cat("\nSaved to", OUT_DIR, ":\n  OCM_9gene_multivariable_summary.csv, OCM_9gene_multivariable_all_terms.csv,\n",
    " OCM_9gene_leave_one_out.csv, OCM_9gene_leave_one_out.png/pdf\n")
