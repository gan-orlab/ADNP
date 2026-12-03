#!/usr/bin/env Rscript
# ==============================================================================
# 5_FDR_correction.R
# Benjamini-Hochberg FDR correction of SKAT / MetaSKAT gene- and domain-level
# results for ADNP.
#
# Correction is applied within each cohort (or meta-analysis) and test type
# (SKAT-O, Burden), jointly across the 5 variant sets (3 gene-level + 2
# domain-level) and the 3 analyses (Combined, Male, Female) = 15 tests.
# Run once per disease (PD, PSP) so the two are corrected separately.
#
# Usage:
#   Rscript 5_FDR_correction.R <disease_label> <output.tsv> <results_dir> [results_dir ...]
# Example:
#   Rscript 5_FDR_correction.R PD  FDR_PD.tsv  SKAT METASKAT GP2_PD
#   Rscript 5_FDR_correction.R PSP FDR_PSP.tsv GP2_PSP
#
# Input files are the SKAT / MetaSKAT outputs, named
#   <cohort>[_Male|_Female|_Combined].results.<skato|burden>[.txt]
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 5_FDR_correction.R <disease_label> <output.tsv> <results_dir> [results_dir ...]")
}
disease  <- args[1]
out_file <- args[2]
dirs     <- args[3:length(args)]

ADNP_SETS <- c(ADNP_nonsyn = "Non-synonymous",
               ADNP_CADD   = "CADD >= 20",
               ADNP_LOF    = "Loss-of-function",
               ADNP_D1     = "Zinc finger domain",
               ADNP_D2     = "Homeodomain")

files <- unlist(lapply(dirs, function(d) list.files(d, pattern = "\\.results\\.", full.names = TRUE)))
if (length(files) == 0) stop("No *.results.* files found in: ", paste(dirs, collapse = ", "))

rows <- list()
for (f in files) {
  fname <- basename(f)
  test  <- if (grepl("skato", fname, ignore.case = TRUE)) "SKAT-O" else
           if (grepl("burden", fname, ignore.case = TRUE)) "Burden" else NA
  if (is.na(test)) next

  base <- sub("\\.results.*$", "", fname)
  sex  <- if (grepl("_Female$", base)) "Female" else if (grepl("_Male$", base)) "Male" else "Combined"
  cohort <- sub("_(Female|Male|Combined)$", "", base)

  res <- tryCatch(read.table(f, header = TRUE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(res) || !"SetID" %in% names(res)) next
  pcol <- intersect(c("P.value", "p.value"), names(res))[1]
  if (is.na(pcol)) next

  res <- res[res$SetID %in% names(ADNP_SETS), , drop = FALSE]
  if (nrow(res) == 0) next

  rows[[length(rows) + 1]] <- data.frame(
    Disease  = disease,
    Cohort   = cohort,
    Test     = test,
    Sex      = sex,
    SetID    = res$SetID,
    Set      = unname(ADNP_SETS[res$SetID]),
    Level    = ifelse(res$SetID %in% c("ADNP_D1", "ADNP_D2"), "Domain", "Gene"),
    N_Marker_Test = if ("N.Marker.Test" %in% names(res)) res$N.Marker.Test else NA,
    P        = suppressWarnings(as.numeric(res[[pcol]])),
    stringsAsFactors = FALSE)
}
all_res <- do.call(rbind, rows)

# BH within cohort x test type (missing p-values are left out of the correction)
all_res$FDR <- NA_real_
for (g in split(seq_len(nrow(all_res)), list(all_res$Cohort, all_res$Test), drop = TRUE)) {
  ok <- g[!is.na(all_res$P[g])]
  all_res$FDR[ok] <- p.adjust(all_res$P[ok], method = "BH")
}

all_res <- all_res[order(all_res$Cohort, all_res$Test, all_res$Level, all_res$SetID, all_res$Sex), ]
write.table(all_res, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("FDR results written to", out_file, "(", nrow(all_res), "tests )\n")
