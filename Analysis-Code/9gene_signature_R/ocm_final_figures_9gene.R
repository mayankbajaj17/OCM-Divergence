## ============================================================
## Final figures for the 9-gene weighted OCM signature
##   Fig X : gene weights
##   Fig Y : Kaplan-Meier grid (2 cohorts x 3 groups)
##   Fig Z : forest plot, HR per 1 SD of the score
##
## Fixes versus the earlier figure script:
##   1. high/low risk is split at the median INSIDE each group (pan-glioma, WT, MUT)
##   2. CGGA expression is z-scored, like TCGA (each signature gene, within cohort)
##   3. CGGA time (days) is converted to months for plotting (HR/log-rank unaffected)
##   4. HR is per 1 SD of the score within each group (matches the Results table)
## Weights are fixed (TCGA median LASSO coefficients); nothing is refitted.
## ============================================================

library(survival)
library(dplyr)
library(survminer)
library(ggplot2)
library(patchwork)

## ---- CONFIG ----
OUT_DIR       <- "results"
TCGA_RDS      <- file.path(OUT_DIR, "tcga_ocm_signature_results.rds")   # needs $expr_mat, $clinical (full 600)
CGGA_RDS      <- file.path(OUT_DIR, "cgga_ocm_pipeline_ready.rds")      # needs $expr_mat, $clinical (full 916)
SIG_CSV       <- "OCM_final_9gene_signature.csv"                        # gene, median_coef (full precision)
DAYS_PER_MONTH <- 30.4375
dir.create(OUT_DIR, showWarnings = FALSE)

## ---- weights: from the CSV if present, else the values from the 9-gene run ----
if (file.exists(SIG_CSV)) {
  sig <- read.csv(SIG_CSV); coefs <- setNames(sig$median_coef, sig$gene)
} else {
  coefs <- c(MTHFD2 = -0.455527542268792, PCYT2 = -0.231918283321296, CEPT1 = 0.243706702149685,
             GLRX = 0.446227818865126, GCLM = 0.356736809005353, SHMT1 = 0.260459459699118,
             AHCY = 0.281259668301507, MTHFS = 0.253168215198106, TYMS = 0.664107051751099)
}
stopifnot(length(coefs) == 9, !"SARDH" %in% names(coefs))

## ---- load (use objects in memory if you already have them) ----
if (!exists("expr_mat") || !exists("clinical")) {
  o <- readRDS(TCGA_RDS); expr_mat <- o$expr_mat; clinical <- o$clinical
}
if (!exists("expr_mat_cgga") || !exists("clinical_cgga")) {
  o <- readRDS(CGGA_RDS); expr_mat_cgga <- o$expr_mat; clinical_cgga <- o$clinical
}
stopifnot(all(rownames(expr_mat) == rownames(clinical)),
          all(rownames(expr_mat_cgga) == rownames(clinical_cgga)),
          all(names(coefs) %in% colnames(expr_mat)), all(names(coefs) %in% colnames(expr_mat_cgga)))
cat("TCGA n =", nrow(clinical), "| CGGA n =", nrow(clinical_cgga), "\n")

## ---- z-score signature genes within cohort, then the weighted score ----
zs <- function(df, g) { x <- df[, g, drop = FALSE]; x[] <- lapply(x, function(v) as.numeric(scale(v))); x }
g9 <- names(coefs)
clinical$score        <- as.numeric(as.matrix(zs(expr_mat, g9))      %*% coefs)
clinical_cgga$score   <- as.numeric(as.matrix(zs(expr_mat_cgga, g9)) %*% coefs)
clinical$time_months      <- clinical$OS_time                          # TCGA already in months
clinical_cgga$time_months <- clinical_cgga$OS_time / DAYS_PER_MONTH    # CGGA is in days

## ---- one group = one data frame with its OWN median split ----
group_df <- function(clin, group) {
  d <- if (group == "Pan-glioma") clin else clin[clin$IDH_status == group, ]
  d$risk_group <- factor(ifelse(d$score >= median(d$score), "High", "Low"), levels = c("Low", "High"))
  d
}
group_label <- c("Pan-glioma" = "Pan-Glioma", "WT" = "IDH1-Wildtype", "MUT" = "IDH1-Mutant")

## ---- statistics per group ----
stats_row <- function(d, cohort, group) {
  lr <- survdiff(Surv(time_months, OS_status) ~ risk_group, data = d)
  d$score_z <- as.numeric(scale(d$score))
  cx <- coxph(Surv(time_months, OS_status) ~ score_z, data = d)
  ci <- summary(cx)$conf.int
  data.frame(cohort = cohort, stratum = group_label[[group]], n = nrow(d), events = sum(d$OS_status),
             logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
             HR = ci[1, "exp(coef)"], lower = ci[1, "lower .95"], upper = ci[1, "upper .95"],
             cox_p = summary(cx)$coefficients[1, "Pr(>|z|)"])
}
groups <- c("Pan-glioma", "WT", "MUT")
res <- bind_rows(lapply(groups, function(g) stats_row(group_df(clinical, g),       "TCGA", g)),
                 lapply(groups, function(g) stats_row(group_df(clinical_cgga, g),  "CGGA", g)))
cat("\n=== 9-gene signature: log-rank p and HR per SD (compare with Results table 3.2) ===\n")
print(transform(res, logrank_p = signif(logrank_p, 3), HR = round(HR, 2), lower = round(lower, 2),
                upper = round(upper, 2), cox_p = signif(cox_p, 3)), row.names = FALSE)
write.csv(res, file.path(OUT_DIR, "OCM_9gene_final_HR_logrank.csv"), row.names = FALSE)

## ---- Fig Y: Kaplan-Meier grid ----
make_km <- function(d, title) {
  fit <- survfit(Surv(time_months, OS_status) ~ risk_group, data = d)
  ggsurvplot(fit, data = d, pval = TRUE, conf.int = TRUE, risk.table = FALSE,
             legend.title = "Risk group", legend.labs = c("Low", "High"),
             palette = c("#2C7FB8", "#D7191C"), title = title,
             xlab = "Time (months)", ylab = "Survival probability",
             ggtheme = theme_bw(base_size = 11))$plot
}
panels <- c(lapply(groups, function(g) make_km(group_df(clinical, g),
                                                 paste0("TCGA - ", group_label[[g]], " (in-sample)"))),
            lapply(groups, function(g) make_km(group_df(clinical_cgga, g),
                                                 paste0("CGGA - ", group_label[[g]], " (independent)"))))
km_grid <- (panels[[1]] | panels[[2]] | panels[[3]]) / (panels[[4]] | panels[[5]] | panels[[6]])
ggsave(file.path(OUT_DIR, "OCM_9gene_KM_grid.png"), km_grid, width = 15, height = 9, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_KM_grid.pdf"), km_grid, width = 15, height = 9)

## ---- Fig Z: forest plot, HR per 1 SD ----
res$stratum <- factor(res$stratum, levels = c("IDH1-Mutant", "IDH1-Wildtype", "Pan-Glioma"))
res$cohort  <- factor(res$cohort, levels = c("TCGA", "CGGA"))
forest <- ggplot(res, aes(x = HR, y = stratum, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c(TCGA = "#D7191C", CGGA = "#2C7FB8")) +
  scale_x_continuous(trans = "log2", breaks = c(1, 1.5, 2, 3)) +
  labs(title = "9-gene weighted signature: HR per 1 SD (95% CI)",
       subtitle = "TCGA = in-sample | CGGA = independent validation (z-scored, fixed weights)",
       x = "Hazard ratio per 1 SD of score (log scale)", y = NULL, color = "Cohort") +
  theme_bw(base_size = 12) + theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "OCM_9gene_forest.png"), forest, width = 8, height = 4, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_forest.pdf"), forest, width = 8, height = 4)

## ---- Fig X: gene weights ----
wdf <- data.frame(gene = names(coefs), coef = as.numeric(coefs)) %>%
  mutate(direction = ifelse(coef > 0, "Unfavourable", "Protective"), gene = reorder(gene, coef))
wplot <- ggplot(wdf, aes(coef, gene, fill = direction)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0, color = "grey40") +
  scale_fill_manual(values = c(Unfavourable = "#D7191C", Protective = "#2C7FB8"), name = NULL) +
  labs(title = "Weights of the 9-gene OCM signature", x = "Median LASSO Cox coefficient (TCGA)", y = NULL) +
  theme_bw(base_size = 12) + theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "OCM_9gene_weights.png"), wplot, width = 6.5, height = 4, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_weights.pdf"), wplot, width = 6.5, height = 4)

cat("\nSaved to", OUT_DIR, ": OCM_9gene_KM_grid, OCM_9gene_forest, OCM_9gene_weights (png/pdf) and OCM_9gene_final_HR_logrank.csv\n")
