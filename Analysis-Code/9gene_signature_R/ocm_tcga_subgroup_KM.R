## ============================================================
## TCGA: Kaplan-Meier curves by 9-gene risk group INSIDE each clinical subgroup
##   Row 1: younger vs older patients (split at the TCGA median age)
##   Row 2: WHO grade 2, grade 3, grade 4
##   Row 3: male, female
## Same weights, z-scoring and time units as ocm_final_figures_9gene.R.
## High/Low risk = split at the median score INSIDE each panel.
## TCGA = in-sample (weights were derived here). p = log-rank, HR = Cox per 1 SD of score.
## Outputs (in OUT_DIR):
##   OCM_9gene_TCGA_subgroup_KM.png / .pdf   (combined 3-row figure)
##   OCM_9gene_TCGA_subgroup_stats.csv        (n, events, log-rank p, HR per SD, 95% CI)
## ============================================================

library(survival)
library(dplyr)
library(ggplot2)
library(survminer)
library(patchwork)

## ---- CONFIG (same files as the other scripts) ----
OUT_DIR  <- "/home/zahara/mayank/R_scripts/10to8"
TCGA_RDS <- file.path(OUT_DIR, "tcga_ocm_signature_results.rds")   # needs $expr_mat, $clinical
SIG_CSV  <- "/home/zahara/mayank/R_scripts/OCM_final_9gene_signature.csv"
MIN_N      <- 20   # panel needs at least this many patients ...
MIN_N_RISK <- 5    # ... and at least this many per risk group, otherwise "too few patients"
dir.create(OUT_DIR, showWarnings = FALSE)

## ---- weights ----
sig <- read.csv(SIG_CSV); coefs <- setNames(sig$median_coef, sig$gene)
stopifnot(length(coefs) == 9, !"SARDH" %in% names(coefs))
g9 <- names(coefs)

## ---- load (objects in memory are used if present) ----
if (!exists("expr_mat") || !exists("clinical")) {
  o <- readRDS(TCGA_RDS); expr_mat <- o$expr_mat; clinical <- o$clinical
}
stopifnot(all(rownames(expr_mat) == rownames(clinical)), all(g9 %in% colnames(expr_mat)))

## ---- covariates and score ----
g <- tolower(trimws(as.character(clinical$gender)))
clinical$gender <- factor(ifelse(g == "female", "Female", ifelse(g == "male", "Male", NA)),
                          levels = c("Male", "Female"))
clinical$grade  <- factor(as.character(clinical$grade), levels = c("G2", "G3", "G4"))
med_age <- median(clinical$age, na.rm = TRUE)
clinical$age_group <- factor(ifelse(clinical$age >= med_age, "Older", "Younger"),
                             levels = c("Younger", "Older"))
Z <- as.data.frame(lapply(expr_mat[, g9, drop = FALSE], function(v) as.numeric(scale(v))))
clinical$score       <- as.numeric(as.matrix(Z) %*% coefs)
clinical$time_months <- clinical$OS_time          # TCGA already in months
cat("TCGA n =", nrow(clinical), "| median age =", med_age, "\n")

## ---- one panel ----
make_panel <- function(d, title, tag) {
  d <- d[!is.na(d$time_months) & !is.na(d$OS_status) & !is.na(d$score), ]
  n <- nrow(d)
  d$risk <- factor(ifelse(d$score >= median(d$score), "High", "Low"), levels = c("Low", "High"))
  ok <- n >= MIN_N && all(table(d$risk) >= MIN_N_RISK) && sum(d$OS_status) >= 5
  if (!ok) {
    p <- ggplot() + annotate("text", x = 0, y = 0, label = "too few patients", size = 4) +
      labs(title = sprintf("TCGA - %s", title), subtitle = sprintf("n = %d", n)) +
      theme_void(base_size = 11) + theme(plot.title = element_text(size = 11))
    return(list(plot = p, stats = data.frame(subgroup = tag, label = title, n = n, events = sum(d$OS_status),
                                             logrank_p = NA, HR = NA, lower = NA, upper = NA, cox_p = NA)))
  }
  lr <- survdiff(Surv(time_months, OS_status) ~ risk, data = d)
  p_lr <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  d$score_z <- as.numeric(scale(d$score))
  cx <- coxph(Surv(time_months, OS_status) ~ score_z, data = d)
  ci <- summary(cx)$conf.int
  ptxt <- if (p_lr < 0.0001) "p < 0.0001" else sprintf("p = %.2g", p_lr)
  fit <- survfit(Surv(time_months, OS_status) ~ risk, data = d)
  pl <- ggsurvplot(fit, data = d, pval = FALSE, conf.int = TRUE, risk.table = FALSE,
                   legend.title = "Risk group", legend.labs = c("Low", "High"),
                   palette = c("#2C7FB8", "#D7191C"),
                   title = sprintf("TCGA - %s", title),
                   subtitle = sprintf("n = %d, events = %d | log-rank %s | HR/SD %.2f (%.2f-%.2f)",
                                      n, sum(d$OS_status), ptxt, ci[1, 1], ci[1, 3], ci[1, 4]),
                   xlab = "Time (months)", ylab = "Survival probability",
                   ggtheme = theme_bw(base_size = 11))$plot +
    theme(plot.subtitle = element_text(size = 8.5))
  list(plot = pl,
       stats = data.frame(subgroup = tag, label = title, n = n, events = sum(d$OS_status),
                          logrank_p = p_lr, HR = ci[1, 1], lower = ci[1, 3], upper = ci[1, 4],
                          cox_p = summary(cx)$coefficients[1, "Pr(>|z|)"]))
}

## ---- the 7 subgroups ----
specs <- list(
  list(d = clinical[clinical$age_group == "Younger" & !is.na(clinical$age_group), ],
       t = sprintf("Younger (age < %g)", med_age), k = "age"),
  list(d = clinical[clinical$age_group == "Older" & !is.na(clinical$age_group), ],
       t = sprintf("Older (age >= %g)", med_age), k = "age"),
  list(d = clinical[clinical$grade %in% "G2", ], t = "WHO grade 2", k = "grade"),
  list(d = clinical[clinical$grade %in% "G3", ], t = "WHO grade 3", k = "grade"),
  list(d = clinical[clinical$grade %in% "G4", ], t = "WHO grade 4", k = "grade"),
  list(d = clinical[clinical$gender %in% "Male", ],   t = "Male patients",   k = "gender"),
  list(d = clinical[clinical$gender %in% "Female", ], t = "Female patients", k = "gender"))
res <- lapply(specs, function(s) make_panel(s$d, s$t, s$k))
P <- lapply(res, `[[`, "plot")
stats <- bind_rows(lapply(res, `[[`, "stats"))
print(transform(stats, logrank_p = signif(logrank_p, 3), HR = round(HR, 2), lower = round(lower, 2),
                upper = round(upper, 2), cox_p = signif(cox_p, 3)), row.names = FALSE)
write.csv(stats, file.path(OUT_DIR, "OCM_9gene_TCGA_subgroup_stats.csv"), row.names = FALSE)

## ---- layout: age (2 panels) / grade (3) / gender (2) ----
sp <- plot_spacer()
fig <- (P[[1]] | P[[2]] | sp) / (P[[3]] | P[[4]] | P[[5]]) / (P[[6]] | P[[7]] | sp)
ggsave(file.path(OUT_DIR, "OCM_9gene_TCGA_subgroup_KM.png"), fig, width = 15, height = 13.5, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_TCGA_subgroup_KM.pdf"), fig, width = 15, height = 13.5)
cat("\nSaved OCM_9gene_TCGA_subgroup_KM (png/pdf) and OCM_9gene_TCGA_subgroup_stats.csv in", OUT_DIR, "\n")
