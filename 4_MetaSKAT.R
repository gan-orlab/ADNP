wd <- getwd()

# packrat::init("/path/to/SKAT_library")
library(SKAT)
library(MetaSKAT)

setwd(wd)

# Groups: Combined, Male, Female
groups <- c("Combined", "Male", "Female")

for (group in groups) {
  cat("\n=========================================\n")
  cat("Starting Meta-Analysis for:", group, "\n")
  cat("=========================================\n")

  # 1. Cohort mapping
  if (group == "Combined") {
    amp_name    <- "AMP_PD_ADNP"
    ukbb_s_name <- "UKBB_ADNP_small"
    ukbb_p_name <- "UKBB_ADNP_proxy"
    gp2_prefix  <- "GP2_EUR_ADNP"
  } else {
    amp_name    <- paste0("AMP_PD_ADNP_", group)
    ukbb_s_name <- paste0("UKBB_ADNP_small_", group)
    ukbb_p_name <- paste0("UKBB_ADNP_proxy_", group)
    gp2_prefix  <- paste0("GP2_EUR_ADNP_", group)
  }

  cohort_setup <- list(
    "AMP_PD" = list(name = amp_name),
    "UKBB_small" = list(name = ukbb_s_name),
    "UKBB_proxy" = list(name = ukbb_p_name)
  )

  meta_files <- list()
  for (key in names(cohort_setup)) {
    cohort <- cohort_setup[[key]]$name
    meta_files[[key]] <- list(
      Mat = paste0("SKAT/", cohort, ".mat"),
      MInfo = paste0("SKAT/", cohort, ".MInfo")
    )
  }

  # ---------------------------------------------------------
  # 2. GP2 EUR meta files
  # ---------------------------------------------------------
  gp2_mat   <- paste0("METASKAT/", gp2_prefix, ".mat")
  gp2_minfo <- paste0("METASKAT/", gp2_prefix, ".MInfo")
  
  # ---------------------------------------------------------
  # 3. Meta-Analysis 1: AMP_PD + UKBB Small + GP2 EUR
  # ---------------------------------------------------------
  cat("Running Meta-Analysis 1:", group, "(AMP_PD + UKBB Small + GP2 EUR)...\n")
  combo1_Mat  <- c(meta_files[["AMP_PD"]]$Mat, meta_files[["UKBB_small"]]$Mat, gp2_mat)
  combo1_Info <- c(meta_files[["AMP_PD"]]$MInfo, meta_files[["UKBB_small"]]$MInfo, gp2_minfo)

  Cohort.Info.1 <- Open_MSSD_File_2Read(combo1_Mat, combo1_Info)

  meta1_skato  <- MetaSKAT_MSSD_ALL(Cohort.Info.1, method = "optimal")
  meta1_burden <- MetaSKAT_MSSD_ALL(Cohort.Info.1, method = "Burden")

  write.table(meta1_skato, file = paste0("METASKAT/Meta1_AMP_UKBBsmall_GP2_", group, ".results.skato"), col.names = TRUE, row.names = FALSE, quote = FALSE)
  write.table(meta1_burden, file = paste0("METASKAT/Meta1_AMP_UKBBsmall_GP2_", group, ".results.burden"), col.names = TRUE, row.names = FALSE, quote = FALSE)

  # ---------------------------------------------------------
  # 4. Meta-Analysis 2: AMP_PD + UKBB Proxy + GP2 EUR
  # ---------------------------------------------------------
  cat("Running Meta-Analysis 2:", group, "(AMP_PD + UKBB Proxy + GP2 EUR)...\n")
  combo2_Mat  <- c(meta_files[["AMP_PD"]]$Mat, meta_files[["UKBB_proxy"]]$Mat, gp2_mat)
  combo2_Info <- c(meta_files[["AMP_PD"]]$MInfo, meta_files[["UKBB_proxy"]]$MInfo, gp2_minfo)

  Cohort.Info.2 <- Open_MSSD_File_2Read(combo2_Mat, combo2_Info)

  meta2_skato  <- MetaSKAT_MSSD_ALL(Cohort.Info.2, method = "optimal")
  meta2_burden <- MetaSKAT_MSSD_ALL(Cohort.Info.2, method = "Burden")

  write.table(meta2_skato, file = paste0("METASKAT/Meta2_AMP_UKBBproxy_GP2_", group, ".results.skato"), col.names = TRUE, row.names = FALSE, quote = FALSE)
  write.table(meta2_burden, file = paste0("METASKAT/Meta2_AMP_UKBBproxy_GP2_", group, ".results.burden"), col.names = TRUE, row.names = FALSE, quote = FALSE)

  cat("Successfully completed all meta-analyses for:", group, "\n")
}

cat("All processing finished.\n")
