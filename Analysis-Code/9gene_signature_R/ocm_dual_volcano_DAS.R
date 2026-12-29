## ============================================================
## Dual volcano (per-gene HR in IDH1-Mutant vs IDH1-Wildtype) - DAS protocol, 8-gene signature
## Run AFTER ocm_tcga_DAS_full_pipeline.R and cgga_build_analysis_plots_DAS.R
## (objects in memory, or saved RDS files in results/).
##
## To keep the 30% holdouts clean, the diagnostic is computed on the
## 70% outer_train pool of each cohort only - any gene dropped because of
## this plot is then dropped without looking at holdout data.
## ============================================================

library(survival)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

OUTPUT_DIR        <- "results"
TCGA_RESULTS_RDS  <- file.path(OUTPUT_DIR, "tcga_ocm_signature_results.rds")
CGGA_HOLDOUT_RDS  <- file.path(OUTPUT_DIR, "cgga_outer_holdout.rds")
CGGA_READY_RDS    <- file.path(OUTPUT_DIR, "cgga_ocm_pipeline_ready.rds")

## ---- load ----
obj_tcga <- readRDS(TCGA_RESULTS_RDS)
final_genes <- obj_tcga$final_signature$gene            # the 8-gene DAS signature
expr_tcga <- obj_tcga$expr_mat_outer_train
clin_tcga <- obj_tcga$clinical_outer_train

obj_cgga <- readRDS(CGGA_READY_RDS)
ho_cgga  <- readRDS(CGGA_HOLDOUT_RDS)
expr_cgga <- obj_cgga$expr[ho_cgga$cgga_outer_train_idx, , drop = FALSE]
clin_cgga <- obj_cgga$clinical[ho_cgga$cgga_outer_train_idx, ]
stopifnot(all(rownames(expr_cgga) == rownames(clin_cgga)))

cat("Signature genes:", paste(final_genes, collapse = ", "), "\n")
cat("TCGA outer_train n =", nrow(clin_tcga), "| CGGA outer_train n =", nrow(clin_cgga), "\n")

## ---- per-gene adjusted HR within each IDH stratum ----
compute_stratum_hr <- function(expr_df, clin_df, gene_names) {
  ## clean gender labels: stray whitespace / case variants create duplicate factor
  ## levels, which makes coxph rank-deficient (warning -> NULL for every gene)
  g <- tolower(trimws(as.character(clin_df$gender)))
  clin_df$gender <- factor(ifelse(g == "female", "Female", ifelse(g == "male", "Male", NA)),
                           levels = c("Female", "Male"))
  results <- lapply(c("WT", "MUT"), function(idh) {
    sub_clin <- clin_df[clin_df$IDH_status == idh, ]
    sub_expr <- expr_df[rownames(sub_clin), , drop = FALSE]
    per_gene <- lapply(gene_names, function(g) {
      df <- data.frame(expr = sub_expr[[g]], sub_clin)
      fit <- tryCatch(
        coxph(Surv(OS_time, OS_status) ~ expr + age + gender + grade, data = df),
        error = function(e) NULL, warning = function(w) NULL)
      if (is.null(fit) || !("expr" %in% rownames(summary(fit)$coefficients)))
        return(data.frame(gene = g, HR = NA, p = NA))
      s <- summary(fit)
      data.frame(gene = g, HR = s$coefficients["expr", "exp(coef)"],
                 p = s$coefficients["expr", "Pr(>|z|)"])
    })
    out <- bind_rows(per_gene)
    names(out)[2:3] <- paste0(c("HR_", "p_"), idh)
    out
  })
  full_join(results[[1]], results[[2]], by = "gene")
}

prep <- function(expr_df, clin_df) {
  hr <- compute_stratum_hr(expr_df, clin_df, colnames(expr_df)) %>%
    filter(!is.na(HR_WT), !is.na(HR_MUT))
  hr$log2HR_WT  <- log2(hr$HR_WT)
  hr$log2HR_MUT <- log2(hr$HR_MUT)
  hr$in_signature <- hr$gene %in% final_genes
  hr$concordant   <- sign(hr$log2HR_WT) == sign(hr$log2HR_MUT)
  hr
}

hr_tcga <- prep(expr_tcga, clin_tcga)
hr_cgga <- prep(expr_cgga, clin_cgga)

## ---- the key check: signature genes, both cohorts side by side ----
sig_check <- full_join(
  hr_tcga %>% filter(in_signature) %>%
    transmute(gene, TCGA_HR_MUT = round(HR_MUT, 2), TCGA_HR_WT = round(HR_WT, 2),
              TCGA_concordant = concordant),
  hr_cgga %>% filter(in_signature) %>%
    transmute(gene, CGGA_HR_MUT = round(HR_MUT, 2), CGGA_HR_WT = round(HR_WT, 2),
              CGGA_concordant = concordant),
  by = "gene")
cat("\nSignature genes - direction across IDH strata (HR>1 unfavourable, HR<1 protective):\n")
print(as.data.frame(sig_check), row.names = FALSE)
cat("\nAny signature gene discordant in either cohort?:",
    any(!sig_check$TCGA_concordant, !sig_check$CGGA_concordant, na.rm = TRUE), "\n")

## ---- plot ----
make_dual_volcano <- function(df, title) {
  ## text labels (not logicals) so the manual scales match in every ggplot2 version
  df$concordant   <- ifelse(df$concordant, "TRUE", "FALSE")
  df$in_signature <- ifelse(df$in_signature, "TRUE", "FALSE")
  ggplot(df, aes(x = log2HR_MUT, y = log2HR_WT)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey70") +
    geom_point(aes(color = concordant, size = in_signature, alpha = in_signature)) +
    geom_text_repel(data = filter(df, in_signature == "TRUE"), aes(label = gene),
                    size = 3.2, max.overlaps = 20, fontface = "bold") +
    scale_color_manual(values = c("TRUE" = "#2C7FB8", "FALSE" = "#D7191C"),
                       labels = c("TRUE" = "Concordant direction", "FALSE" = "Discordant direction"),
                       name = NULL) +
    scale_size_manual(values = c("TRUE" = 3, "FALSE" = 1.5), guide = "none") +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.5), guide = "none") +
    labs(title = title, x = "log2(HR) in IDH1-Mutant", y = "log2(HR) in IDH1-Wildtype") +
    theme_bw(base_size = 12) + theme(legend.position = "bottom")
}

p <- make_dual_volcano(hr_tcga, "TCGA outer_train - per-gene HR by IDH1 stratum") |
     make_dual_volcano(hr_cgga, "CGGA outer_train - per-gene HR by IDH1 stratum")

ggsave(file.path(OUTPUT_DIR, "OCM_dual_volcano_DAS_8gene.png"), p, width = 14, height = 6.5, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "OCM_dual_volcano_DAS_8gene.pdf"), p, width = 14, height = 6.5)
write.csv(hr_tcga, file.path(OUTPUT_DIR, "OCM_per_gene_HR_by_IDH_stratum_TCGA_DAS.csv"), row.names = FALSE)
write.csv(hr_cgga, file.path(OUTPUT_DIR, "OCM_per_gene_HR_by_IDH_stratum_CGGA_DAS.csv"), row.names = FALSE)
cat("\nSaved volcano plot + per-gene CSVs to", OUTPUT_DIR, "\n")
