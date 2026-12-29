## ============================================================
## Figures for the multivariable analysis of the 9-gene weighted OCM score
##
##  Fig A  Forest plot of EVERY term in the multivariable Cox models
##         (score, age, gender, grade, and IDH status in pan-glioma), per cohort and group.
##  Fig B  Kaplan-Meier curves for each clinical variable on its own (IDH, grade, gender,
##         age), per cohort. Shows how strong each confounder is.
##  Fig C  Kaplan-Meier curves by RISK GROUP inside each WHO grade, within IDH-mutant and
##         within IDH-wildtype. This is the direct picture of "does the score separate
##         patients of the same grade and IDH status?"
##
## Same data, weights and z-scoring as ocm_final_figures_9gene.R.
## TCGA = in-sample; CGGA = independent (fixed TCGA weights).
## ============================================================

library(survival)
library(dplyr)
library(ggplot2)
library(survminer)
library(patchwork)

## ---- CONFIG (same files as the other scripts) ----
OUT_DIR        <- "/home/zahara/mayank/R_scripts/10to8"
TCGA_RDS       <- file.path(OUT_DIR, "tcga_ocm_signature_results.rds")
CGGA_RDS       <- file.path(OUT_DIR, "cgga_ocm_pipeline_ready.rds")
SIG_CSV        <- "/home/zahara/mayank/R_scripts/OCM_final_9gene_signature.csv"
DAYS_PER_MONTH <- 30.4375
MIN_N_PER_PANEL <- 20      # grade panels in Fig C need at least this many patients
MIN_N_PER_RISK  <- 5       # ... and at least this many in each risk group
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

## ---- clean covariates ----
clean_gender <- function(x) {
  g <- tolower(trimws(as.character(x)))
  factor(ifelse(g == "female", "Female", ifelse(g == "male", "Male", NA)), levels = c("Female", "Male"))
}
prep_clin <- function(cl, days = FALSE) {
  cl$gender      <- clean_gender(cl$gender)
  cl$grade       <- factor(as.character(cl$grade), levels = c("G2", "G3", "G4"))
  cl$IDH_status  <- factor(as.character(cl$IDH_status), levels = c("WT", "MUT"))
  cl$time_months <- if (days) cl$OS_time / DAYS_PER_MONTH else cl$OS_time
  cl$age_group   <- factor(ifelse(cl$age >= median(cl$age, na.rm = TRUE), "Age at or above median", "Age below median"),
                           levels = c("Age below median", "Age at or above median"))
  cl
}
clinical      <- prep_clin(clinical, days = FALSE)
clinical_cgga <- prep_clin(clinical_cgga, days = TRUE)

zs <- function(df, g) { x <- df[, g, drop = FALSE]; x[] <- lapply(x, function(v) as.numeric(scale(v))); x }
score_from <- function(Z, cf) as.numeric(as.matrix(Z[, names(cf), drop = FALSE]) %*% cf)
clinical$score      <- score_from(zs(expr_mat, g9), coefs)
clinical_cgga$score <- score_from(zs(expr_mat_cgga, g9), coefs)

cohorts <- list(TCGA = clinical, CGGA = clinical_cgga)
groups  <- c("Pan-glioma", "WT", "MUT")
group_label <- c("Pan-glioma" = "Pan-glioma", "WT" = "IDH1-wildtype", "MUT" = "IDH1-mutant")

make_group <- function(clin, group) {
  d <- if (group == "Pan-glioma") clin else clin[clin$IDH_status == group, ]
  d$score_z    <- as.numeric(scale(d$score))
  d$risk_group <- factor(ifelse(d$score >= median(d$score), "High", "Low"), levels = c("Low", "High"))
  d
}

## ============================================================
## Fig A: every term of the multivariable model
## ============================================================
term_label <- c(score_z = "Weighted score (per 1 SD)", age10 = "Age (per 10 years)",
                genderMale = "Male vs female", gradeG3 = "Grade 3 vs grade 2", gradeG4 = "Grade 4 vs grade 2",
                IDH_statusMUT = "IDH1-mutant vs wildtype")

all_terms <- function(d, cohort, group) {
  d$age10 <- d$age / 10
  covars  <- c("age10", "gender", "grade", if (group == "Pan-glioma") "IDH_status")
  d <- d[complete.cases(d[, c("time_months", "OS_status", "score_z", covars)]), ]
  d$grade <- droplevels(d$grade); d$gender <- droplevels(d$gender); d$IDH_status <- droplevels(d$IDH_status)
  covars <- covars[vapply(covars, function(v) !is.factor(d[[v]]) || nlevels(d[[v]]) >= 2, logical(1))]
  fit <- coxph(as.formula(paste("Surv(time_months, OS_status) ~ score_z +", paste(covars, collapse = " + "))), data = d)
  s <- summary(fit)
  data.frame(cohort = cohort, group = group_label[[group]], n = nrow(d), events = sum(d$OS_status),
             term = rownames(s$conf.int), HR = s$conf.int[, "exp(coef)"],
             lower = s$conf.int[, "lower .95"], upper = s$conf.int[, "upper .95"],
             p = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
}
terms_df <- bind_rows(lapply(names(cohorts), function(ch) bind_rows(lapply(groups, function(g)
  all_terms(make_group(cohorts[[ch]], g), ch, g)))))
terms_df$label <- factor(term_label[terms_df$term], levels = rev(unname(term_label)))
terms_df$cohort <- factor(terms_df$cohort, levels = c("TCGA", "CGGA"))
terms_df$group  <- factor(terms_df$group, levels = c("Pan-glioma", "IDH1-wildtype", "IDH1-mutant"))
terms_df$is_score <- terms_df$term == "score_z"
terms_df$hr_text  <- sprintf("%.2f (%.2f-%.2f)", terms_df$HR, terms_df$lower, terms_df$upper)
write.csv(terms_df, file.path(OUT_DIR, "OCM_9gene_multivariable_forest_data.csv"), row.names = FALSE)
cat("\n=== Multivariable models, all terms ===\n")
print(transform(terms_df, HR = round(HR, 2), lower = round(lower, 2), upper = round(upper, 2), p = signif(p, 3))[
  , c("cohort", "group", "n", "events", "label", "HR", "lower", "upper", "p")], row.names = FALSE)

XLIM <- c(0.1, 30)     # very wide intervals (e.g. few grade 4 in IDH-mutant) are clipped at the axis limits
figA <- ggplot(terms_df, aes(HR, label, colour = is_score)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = pmax(lower, XLIM[1]), xmax = pmin(upper, XLIM[2])), height = 0.25) +
  geom_point(size = 2.6) +
  geom_text(aes(label = hr_text), vjust = -0.9, size = 2.7, colour = "grey20") +
  scale_colour_manual(values = c(`TRUE` = "#D7191C", `FALSE` = "grey40"), guide = "none") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8, 16)) +
  coord_cartesian(xlim = XLIM) +
  facet_grid(group ~ cohort, scales = "free_y", space = "free_y") +
  labs(title = "Multivariable Cox models: all terms",
       subtitle = "Hazard ratio (95% CI). Red = weighted 9-gene score. TCGA in-sample; CGGA independent.",
       x = "Hazard ratio (log scale)", y = NULL) +
  theme_bw(base_size = 11) + theme(strip.text = element_text(face = "bold"))
ggsave(file.path(OUT_DIR, "OCM_9gene_multivariable_forest.png"), figA, width = 11, height = 8, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_multivariable_forest.pdf"), figA, width = 11, height = 8)

## ============================================================
## Fig B: Kaplan-Meier for each clinical variable on its own (pan-glioma)
## ============================================================
km_plot <- function(d, var, title, legend_title) {
  d <- d[!is.na(d[[var]]), ]
  d$grp <- droplevels(factor(d[[var]]))
  fit <- survfit(Surv(time_months, OS_status) ~ grp, data = d)
  ggsurvplot(fit, data = d, pval = TRUE, conf.int = FALSE, risk.table = FALSE, palette = "jco",
             legend.title = legend_title, legend.labs = levels(d$grp), title = title,
             xlab = "Time (months)", ylab = "Survival probability",
             ggtheme = theme_bw(base_size = 10))$plot
}
vars <- list(list("IDH_status", "IDH status"), list("grade", "WHO grade"),
             list("gender", "Gender"), list("age_group", "Age"))
panelsB <- unlist(lapply(names(cohorts), function(ch) lapply(vars, function(v)
  km_plot(cohorts[[ch]], v[[1]], paste0(ch, " - ", v[[2]]), v[[2]]))), recursive = FALSE)
figB <- (panelsB[[1]] | panelsB[[2]] | panelsB[[3]] | panelsB[[4]]) /
        (panelsB[[5]] | panelsB[[6]] | panelsB[[7]] | panelsB[[8]])
ggsave(file.path(OUT_DIR, "OCM_9gene_clinical_variables_KM.png"), figB, width = 18, height = 9, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_clinical_variables_KM.pdf"), figB, width = 18, height = 9)

## ============================================================
## Fig C: risk group (low vs high score) inside each WHO grade
## The risk group is the median split within the IDH stratum, as in the main analysis.
## ============================================================
panel_c <- function(d, grade_value, title) {
  dg <- d[!is.na(d$grade) & d$grade == grade_value, ]
  tab <- table(dg$risk_group)
  if (nrow(dg) < MIN_N_PER_PANEL || any(tab < MIN_N_PER_RISK)) {
    return(ggplot() + theme_void() +
             labs(title = title, subtitle = sprintf("Too few patients (n = %d; low %d / high %d)", nrow(dg), tab[["Low"]], tab[["High"]])))
  }
  fit <- survfit(Surv(time_months, OS_status) ~ risk_group, data = dg)
  ggsurvplot(fit, data = dg, pval = TRUE, conf.int = TRUE, risk.table = FALSE,
             legend.title = "Risk group", legend.labs = c("Low", "High"),
             palette = c("#2C7FB8", "#D7191C"), title = paste0(title, " (n = ", nrow(dg), ")"),
             xlab = "Time (months)", ylab = "Survival probability",
             ggtheme = theme_bw(base_size = 10))$plot
}
make_fig_c <- function(idh) {
  panels <- unlist(lapply(names(cohorts), function(ch) {
    d <- make_group(cohorts[[ch]], idh)
    lapply(c("G2", "G3", "G4"), function(gr) panel_c(d, gr, paste0(ch, " ", group_label[[idh]], ", ", gr)))
  }), recursive = FALSE)
  (panels[[1]] | panels[[2]] | panels[[3]]) / (panels[[4]] | panels[[5]] | panels[[6]])
}
cat("\n=== Patients per grade and risk group (for Fig C) ===\n")
for (idh in c("MUT", "WT")) for (ch in names(cohorts)) {
  d <- make_group(cohorts[[ch]], idh)
  cat(sprintf("\n%s %s:\n", ch, group_label[[idh]])); print(table(grade = d$grade, risk = d$risk_group, useNA = "ifany"))
}
figC_mut <- make_fig_c("MUT"); figC_wt <- make_fig_c("WT")
ggsave(file.path(OUT_DIR, "OCM_9gene_KM_by_grade_IDHmutant.png"), figC_mut, width = 15, height = 9, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_KM_by_grade_IDHmutant.pdf"), figC_mut, width = 15, height = 9)
ggsave(file.path(OUT_DIR, "OCM_9gene_KM_by_grade_IDHwildtype.png"), figC_wt, width = 15, height = 9, dpi = 300)
ggsave(file.path(OUT_DIR, "OCM_9gene_KM_by_grade_IDHwildtype.pdf"), figC_wt, width = 15, height = 9)

cat("\nSaved to", OUT_DIR, ":\n  OCM_9gene_multivariable_forest (png/pdf) + _forest_data.csv\n",
    " OCM_9gene_clinical_variables_KM (png/pdf)\n",
    " OCM_9gene_KM_by_grade_IDHmutant / _IDHwildtype (png/pdf)\n")
