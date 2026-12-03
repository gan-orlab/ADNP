wd <- getwd()

# packrat::init("/path/to/SKAT_library")
library(SKAT)
library(MetaSKAT)

setwd(wd)

# 1. Create Output Directory
if (!dir.exists("METASKAT")) {
  dir.create("METASKAT")
}

# Groups: Combined, Male, Female
groups <- c("Combined", "Male", "Female")

for (group in groups) {
  cat("\n=========================================\n")
  cat("Starting Cohort-Level Analysis for:", group, "\n")
  cat("=========================================\n")

  # 2. Define Cohort Mapping dynamically based on group
  if (group == "Combined") {
    ukbb_s_name <- "UKBB_ADNP_small"
    ukbb_p_name <- "UKBB_ADNP_proxy"
  } else {
    ukbb_s_name <- paste0("UKBB_ADNP_small_", group)
    ukbb_p_name <- paste0("UKBB_ADNP_proxy_", group)
  }

  cohort_setup <- list(
    "UKBB_small" = list(
      name  = ukbb_s_name,
      covar = "covar_UKBB.txt",
      setid = "SKAT/UKBB_ADNP.SETID"
    ),
    "UKBB_proxy" = list(
      name  = ukbb_p_name,
      covar = "covar_UKBB_large_withprox.txt",
      setid = "SKAT/UKBB_ADNP.SETID"
    )
  )

  # ---------------------------------------------------------
  # 3. Run Cohort-Level Analysis & Generate Meta Files
  # ---------------------------------------------------------
  for (key in names(cohort_setup)) {
    cohort <- cohort_setup[[key]]$name
    cat("Processing cohort:", cohort, "\n")
    
    File.Bed <- paste0("SKAT/", cohort, ".bed")
    File.Bim <- paste0("SKAT/", cohort, ".bim")
    File.Fam <- paste0("SKAT/", cohort, ".fam")
    
    File.SetID <- cohort_setup[[key]]$setid
    File.cov   <- cohort_setup[[key]]$covar
    
    File.SSD     <- paste0("SKAT/", cohort, ".SSD")
    File.Info    <- paste0("SKAT/", cohort, ".info")
    File.Mat     <- paste0("SKAT/", cohort, ".mat")
    File.SetInfo <- paste0("SKAT/", cohort, ".MInfo")
    
    File.Results.SKATO  <- paste0("SKAT/", cohort, ".results.skato")
    File.Results.BURDEN <- paste0("SKAT/", cohort, ".results.burden")

    # Generate SSD
    Generate_SSD_SetID(File.Bed, File.Bim, File.Fam, File.SetID, File.SSD, File.Info)
    SSD.INFO <- Open_SSD(File.SSD, File.Info)

    # Read Covariates
    FAM <- Read_Plink_FAM_Cov(File.Fam, File.cov, Is.binary = TRUE, cov_header = TRUE)
    y <- FAM$Phenotype
    Age <- FAM$Age
    Sex <- FAM$Sex.y
    N.Sample <- length(y)
    PCs <- as.matrix(FAM[, paste0("pc", 1:10)])
    
    # Fit Null Model (Handling Sex.y covariate for Combined vs Stratified)
    if (group == "Combined") {
      obj <- SKAT_Null_Model(y ~ Age + Sex + PCs, out_type="D")
    } else {
      obj <- SKAT_Null_Model(y ~ Age + PCs, out_type="D")
    }

    # Run SKAT
    out.skato <- SKATBinary_Robust.SSD.All(SSD.INFO, obj, method="SKATO")
    out.skato.burden <- SKATBinary_Robust.SSD.All(SSD.INFO, obj, method="Burden")
    
    write.table(out.skato$results, file=File.Results.SKATO, col.names = TRUE, row.names = FALSE, quote = FALSE)
    write.table(out.skato.burden$results, file=File.Results.BURDEN, col.names = TRUE, row.names = FALSE, quote = FALSE)

    # Generate Meta Files
    Generate_Meta_Files(obj, File.Bed, File.Bim, File.SetID, File.Mat, File.SetInfo, N.Sample)
    
    Close_SSD()
  }
}
cat("Cohort-level processing finished.\n")
