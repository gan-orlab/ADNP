# ------------- INITIALIZATION -------------
library(SKAT)
library(MetaSKAT)

# Base paths
args <- commandArgs(trailingOnly = TRUE)
COVAR_FILE <- if (length(args) >= 1) args[1] else "/config/covar/covar_EUR.txt"
SETID_FILE <- "SKAT/GP2_EUR.SETID"
OUTPUT_DIR <- "SKAT_RESULTS"

if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR)
}

# Define the analysis groups
analysis_groups <- c("Male", "Female", "Combined")

for (group in analysis_groups) {
  cat("\n=========================================\n")
  cat("Processing Analysis Group:", group, "\n")
  cat("=========================================\n")

  # 1. Define Plink file prefix based on group
  if (group == "Combined") {
    prefix <- "GP2_EUR_ADNP"
  } else {
    prefix <- paste0("GP2_EUR_ADNP_", group)
  }
  
  File.Bed <- paste0("SKAT/", prefix, ".bed")
  File.Bim <- paste0("SKAT/", prefix, ".bim")
  File.Fam <- paste0("SKAT/", prefix, ".fam")
  File.SSD <- paste0("SKAT/", prefix, ".SSD")
  File.Info <- paste0("SKAT/", prefix, ".info")
  
  # Define Meta File output paths
  File.Mat <- paste0(OUTPUT_DIR, "/", prefix, ".mat")
  File.SetInfo <- paste0(OUTPUT_DIR, "/", prefix, ".MInfo")

  # 2. Generate and Open SSD
  cat("Generating SSD for:", prefix, "...\n")
  Generate_SSD_SetID(File.Bed, File.Bim, File.Fam, SETID_FILE, File.SSD, File.Info)
  SSD.INFO <- Open_SSD(File.SSD, File.Info)

  # 3. Read Covariates and merge with FAM
  FAM <- Read_Plink_FAM_Cov(File.Fam, COVAR_FILE, Is.binary = TRUE, cov_header = TRUE)
  
  y <- FAM$Phenotype
  Age <- FAM$Age
  N.Sample <- length(y)
  
  # Dynamically pull the first 10 PCs
  pc_cols <- FAM[, grep("^pc[0-9]+", colnames(FAM))]

  # 4. Fit Null Model
  if (group == "Combined") {
    cat("Fitting Combined Null Model (Age + Sex + PCs)...\n")
    # Sex is included for the combined cohort
    obj <- SKAT_Null_Model(y ~ Age + FAM$Sex.y + as.matrix(pc_cols), out_type="D")
  } else {
    cat(paste0("Fitting Stratified Null Model for ", group, " (Age + PCs)...\n"))
    # Sex is removed for stratified runs
    obj <- SKAT_Null_Model(y ~ Age + as.matrix(pc_cols), out_type="D")
  }

  # 5. Run SKAT-O and Burden
  cat("Running SKAT-O and Burden tests...\n")
  out.skato <- SKATBinary_Robust.SSD.All(SSD.INFO, obj, method="SKATO")
  out.skato.burden <- SKATBinary_Robust.SSD.All(SSD.INFO, obj, method="Burden")
  
  # 6. Save Base SKAT Results
  write.table(out.skato$results, 
              file = paste0(OUTPUT_DIR, "/", prefix, ".results.skato.txt"), 
              col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
              
  write.table(out.skato.burden$results, 
              file = paste0(OUTPUT_DIR, "/", prefix, ".results.burden.txt"), 
              col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

  # 7. Generate Meta Files for downstream integration
  cat("Generating Meta Files for downstream MetaSKAT integration...\n")
  Generate_Meta_Files(obj, File.Bed, File.Bim, SETID_FILE, File.Mat, File.SetInfo, N.Sample)

  # 8. Clean up SSD for the next loop
  Close_SSD()
  cat("Successfully completed group:", group, "\n")
}

cat("\nAll analyses finished. Meta files (.mat and .MInfo) saved in:", OUTPUT_DIR, "\n")