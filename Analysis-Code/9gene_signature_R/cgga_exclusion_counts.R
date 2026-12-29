## ============================================================
## CGGA patient flow: how many patients are lost at each step, and why.
## Gives the numbers for Methods 2.1 (replaces the "[CONFIRM]" sentence).
## Uses the same files and the same filters as cgga_build_analysis_plots.R.
## ============================================================

library(dplyr)

## ---- CONFIG (same paths as in cgga_build_analysis_plots.R) ----
EXPR_DIR <- "/home/zahara/mayank/Raw_Data_OCM_Divergence/GlioVis_Raw_Data/Expression_Raw_Data_IDH1status_CGGA"
CLIN_693 <- "/home/zahara/mayank/CGGA_dwld/CGGA.mRNAseq_693_clinical.20200506.txt"
CLIN_325 <- "/home/zahara/mayank/CGGA_dwld/CGGA.mRNAseq_325_clinical.20200506.txt"
stopifnot(dir.exists(EXPR_DIR), file.exists(CLIN_693), file.exists(CLIN_325))

gene_files <- list.files(EXPR_DIR, pattern = "\\.csv$", full.names = TRUE)
stopifnot(length(gene_files) > 0)
first   <- read.csv(gene_files[1])
samples <- first$Sample
stopifnot(!any(duplicated(samples)))

clin_all <- bind_rows(read.delim(CLIN_693), read.delim(CLIN_325))
stopifnot(!any(duplicated(clin_all$CGGA_ID)))
cat("Clinical files: 693 batch + 325 batch =", nrow(clin_all), "patients\n")
cat("Expression files:", length(gene_files), "genes,", length(samples), "patients\n\n")

## ---- same coding as the build script ----
clin <- clin_all %>%
  transmute(
    CGGA_ID,
    OS_time    = as.numeric(OS),
    OS_status  = as.integer(Censor..alive.0..dead.1.),
    IDH_status = case_when(IDH_mutation_status == "Mutant"   ~ "MUT",
                           IDH_mutation_status == "Wildtype" ~ "WT",
                           TRUE ~ NA_character_),
    age   = as.numeric(Age),
    grade = case_when(Grade == "WHO II" ~ "G2", Grade == "WHO III" ~ "G3",
                      Grade == "WHO IV" ~ "G4", TRUE ~ NA_character_))

m <- clin[match(samples, clin$CGGA_ID), ]
m$sample <- samples

## ---- exclusion cascade: each patient is counted once, at the first reason ----
reason <- case_when(
  is.na(m$CGGA_ID)      ~ "1. No match in the two clinical files",
  is.na(m$OS_time)      ~ "2. Missing survival time",
  is.na(m$IDH_status)   ~ "3. Missing IDH status",
  is.na(m$grade)        ~ "4. Missing WHO grade",
  is.na(m$age)          ~ "5. Missing age",
  TRUE                  ~ "Kept")
flow <- as.data.frame(table(reason), stringsAsFactors = FALSE)
names(flow) <- c("step", "patients")
cat("=== Patient flow ===\n"); print(flow, row.names = FALSE)

kept <- m[reason == "Kept", ]
cat("\nFinal CGGA set:", nrow(kept), "patients  (",
    sum(kept$IDH_status == "WT"), "wildtype,", sum(kept$IDH_status == "MUT"), "mutant )\n")
cat("Events (deaths):", sum(kept$OS_status), "| OS_time <= 0:", sum(kept$OS_time <= 0), "\n")

## ---- who was not matched (ID prefix pattern) ----
unm <- samples[is.na(m$CGGA_ID)]
if (length(unm) > 0) {
  cat("\nUnmatched IDs (", length(unm), "): first letters =\n", sep = "")
  print(table(substr(unm, 1, 1)))
  cat("Examples:", paste(head(unm, 10), collapse = ", "), "\n")
}

## ---- IDH agreement with the GlioVis export (only if that file has an IDH column) ----
idh_col <- grep("IDH", names(first), value = TRUE, ignore.case = TRUE)[1]
if (!is.na(idh_col)) {
  g <- tolower(as.character(first[[idh_col]][match(kept$sample, first$Sample)]))
  g <- ifelse(grepl("mut", g), "MUT", ifelse(grepl("wild|wt", g), "WT", NA))
  cat("\nIDH status, official clinical file vs GlioVis export column '", idh_col, "':\n", sep = "")
  print(table(clinical_file = kept$IDH_status, gliovis = g, useNA = "ifany"))
  cat("Agreement:", sum(kept$IDH_status == g, na.rm = TRUE), "of", sum(!is.na(g)), "\n")
} else cat("\n(No IDH column in the GlioVis expression file, so the agreement check is skipped.)\n")

## ---- draft Methods sentence ----
excl <- flow$patients[flow$step != "Kept"]
cat("\n=== Draft sentence for Methods 2.1 ===\n")
cat(sprintf("Of %d CGGA patients with expression data, %d were excluded (%s), leaving %d patients (%d IDH1-wildtype, %d IDH1-mutant).\n",
            length(samples), sum(excl),
            paste(sprintf("%d: %s", flow$patients[flow$step != "Kept"],
                          tolower(sub("^[0-9]+\\. ", "", flow$step[flow$step != "Kept"]))), collapse = "; "),
            nrow(kept), sum(kept$IDH_status == "WT"), sum(kept$IDH_status == "MUT")))
write.csv(flow, "CGGA_patient_flow.csv", row.names = FALSE)
