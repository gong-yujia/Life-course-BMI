#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
})

# set parameters
base_dir    <- "/path/03_steiger_filtered"
out_dir     <- file.path(dirname(base_dir), "09_MR_robust_results")
rds_pattern <- "_steiger_filtered\\.rds$"
min_snp     <- 3
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# start batch analysis
subdirs <- list.dirs(base_dir, recursive = FALSE)
subdirs <- subdirs[grepl("_outcome\\.chr1_22\\.filtered_ready$", basename(subdirs))]

for (folder in subdirs) {
  outcome_name <- sub("_outcome\\.chr1_22\\.filtered_ready$", "", basename(folder))
  message("📁 Outcome: ", outcome_name)
  
  res_list <- list()
  # process input files
  for (rds_path in list.files(folder, pattern = rds_pattern, full.names = TRUE)) {
    exposure_name <- sub(rds_pattern, "", basename(rds_path))
    
    # filter SNPs
    dt <- as.data.table(readRDS(rds_path))
    dt <- dt[mr_keep %in% TRUE & steiger_dir %in% TRUE &
               is.finite(beta.exposure) & is.finite(beta.outcome) &
               se.exposure > 0 & se.outcome > 0]
    dt <- unique(dt)
    if (anyDuplicated(dt$SNP)) { message("  ✗ Conflicting duplicate SNPs: ", exposure_name); next }
    if (nrow(dt) < min_snp) next
    
    mr_in <- mr_input(bx = dt$beta.exposure, bxse = dt$se.exposure,
                      by = dt$beta.outcome,  byse = dt$se.outcome,
                      snps = dt$SNP)
    
    # start robust IVW
    res <- tryCatch(mr_ivw(mr_in, model = "random", robust = TRUE),
                    error = function(e) NULL)
    if (is.null(res)) { message("  ✗ Fit failed: ", exposure_name); next }
    
    res_list[[exposure_name]] <- data.table(
      outcome = outcome_name, exposure = exposure_name, nsnp = res@SNPs,
      beta = res@Estimate, se = res@StdError,
      lci = res@CILower, uci = res@CIUpper, pval = res@Pvalue,
      OR = exp(res@Estimate), OR_lci = exp(res@CILower), OR_uci = exp(res@CIUpper),
      method = "IVW (robust, random)"
    )
  }
  
  if (length(res_list) > 0) {
    fwrite(rbindlist(res_list),
           file.path(out_dir, paste0("MR_ivw_robust_", outcome_name, ".csv")))
  }
}

message("Complete: ", out_dir)
