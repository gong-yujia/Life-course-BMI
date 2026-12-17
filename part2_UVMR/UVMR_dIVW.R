#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
})

base_dir <- "/Volumes/Elements/part9_revision_check/s2_UVMR/output/03_steiger_filtered"
out_dir  <- file.path(dirname(base_dir), "07_MR_divw_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rds_pattern <- "_steiger_filtered\\.rds$"
min_snp <- 3

subdirs <- list.dirs(base_dir, recursive = FALSE)
subdirs <- subdirs[
  grepl("_outcome\\.chr1_22\\.filtered_ready$", basename(subdirs))
]
if (!length(subdirs)) stop("No outcome folders found; check base_dir")

for (folder in subdirs) {
  outcome_name <- sub(
    "_outcome\\.chr1_22\\.filtered_ready$",
    "", basename(folder)
  )
  message("\nProcessing outcome: ", outcome_name)
  
  rds_files <- list.files(
    folder, pattern = rds_pattern,
    full.names = TRUE, recursive = TRUE
  )
  if (!length(rds_files)) {
    message("  No *_steiger_filtered.rds files found")
    next
  }
  
  res_list <- list()
  
  # process input files
  for (rds_path in rds_files) {
    exposure_name <- sub(rds_pattern, "", basename(rds_path))
    
    obj <- readRDS(rds_path)
    if (is.list(obj) && !is.data.frame(obj) && is.data.frame(obj$dat)) {
      obj <- obj$dat
    }
    if (!is.data.frame(obj)) {
      stop("RDS is not a data frame: ", rds_path)
    }
    
    dt <- as.data.table(obj)
    required <- c(
      "SNP", "id.exposure", "id.outcome",
      "mr_keep", "steiger_dir",
      "beta.exposure", "se.exposure",
      "beta.outcome", "se.outcome"
    )
    missing_cols <- setdiff(required, names(dt))
    if (length(missing_cols)) {
      stop(
        "Missing required columns in file: ", rds_path, "；",
        paste(missing_cols, collapse = ", ")
      )
    }
    
    dt <- dt[
      mr_keep %in% TRUE & steiger_dir %in% TRUE &
        is.finite(beta.exposure) & is.finite(se.exposure) &
        is.finite(beta.outcome)  & is.finite(se.outcome) &
        se.exposure > 0 & se.outcome > 0
    ]
    
    dt <- unique(dt)  # remove identical rows
    
    if (nrow(dt) < min_snp) {
      message("  Skipping ", exposure_name, ": usable SNP count below ", min_snp)
      next
    }
    if (anyDuplicated(dt$SNP)) {
      stop("Conflicting duplicate SNPs: ", rds_path)
    }
    if (uniqueN(dt[, .(id.exposure, id.outcome)]) != 1L) {
      stop("Multiple exposure-outcome pairs in one RDS: ", rds_path)
    }
    
    mr_in <- mr_input(
      bx   = dt$beta.exposure,
      bxse = dt$se.exposure,
      by   = dt$beta.outcome,
      byse = dt$se.outcome,
      snps = dt$SNP
    )
    
    # start dIVW
    divw <- tryCatch(
      mr_divw(mr_in, over.dispersion = TRUE, alpha = 0.05),
      error = function(e) {
        message("  Fit failed for ", exposure_name, "：", conditionMessage(e))
        NULL
      }
    )
    if (is.null(divw)) next
    
    values <- c(
      divw@Estimate, divw@StdError,
      divw@CILower, divw@CIUpper,
      divw@Pvalue, divw@Condition
    )
    if (!all(is.finite(values)) || divw@StdError <= 0) {
      message("  Skipping ", exposure_name, ": dIVW returned invalid results")
      next
    }
    
    if (divw@Condition <= 20) {
      message(
        "  Note: ", exposure_name,
        "：dIVW Condition = ", round(divw@Condition, 2),
        "; interpret results with caution"
      )
    }
    
    res_list[[length(res_list) + 1L]] <- data.table(
      outcome   = outcome_name,
      exposure  = exposure_name,
      nsnp      = as.integer(divw@SNPs),
      condition = as.numeric(divw@Condition),
      beta      = as.numeric(divw@Estimate),
      se        = as.numeric(divw@StdError),
      lci       = as.numeric(divw@CILower),
      uci       = as.numeric(divw@CIUpper),
      pval      = as.numeric(divw@Pvalue),
      OR        = exp(divw@Estimate),
      OR_lci    = exp(divw@CILower),
      OR_uci    = exp(divw@CIUpper),
      method    = "Debiased IVW"
    )
  }
  
  if (length(res_list)) {
    out_path <- file.path(
      out_dir, paste0("MR_divw_", outcome_name, ".csv")
    )
    fwrite(rbindlist(res_list), out_path)
    message("  Saved: ", out_path)
  }
}

message("\nAll complete: ", out_dir)
