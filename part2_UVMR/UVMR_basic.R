#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
})

base_dir <- "/Volumes/Elements/part9_revision_check/s2_UVMR/output/03_steiger_filtered"
out_dir  <- file.path(dirname(base_dir), "05_MR_basic_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)
subdirs <- subdirs[
  grepl("outcome\\.chr1_22\\.filtered_ready$", basename(subdirs))
]

if (!length(subdirs)) {
  stop("No *_outcome.chr1_22.filtered_ready directories found; check base_dir.")
}

methods <- c(
  "mr_ivw"
)

message("Outcome folders to process: ", length(subdirs))

for (folder in subdirs) {
  outcome_name <- sub("_.*$", "", basename(folder))
  message("\nProcessing outcome: ", outcome_name)
  
  rds_files <- list.files(
    folder,
    pattern = "_filtered\\.rds$",
    full.names = TRUE,
    recursive = TRUE
  )
  message("  Harmonized RDS files found: ", length(rds_files), " files")
  if (!length(rds_files)) next
  
  res_list <- list()
  
  for (rds_path in rds_files) {
    fname <- basename(rds_path)
    exposure_name <- sub("_filtered\\.rds$", "", fname)
    message("  Analyzing: ", fname)
    
    dat <- tryCatch(
      readRDS(rds_path),
      error = function(e) {
        message("    Read failed: ", e$message)
        NULL
      }
    )
    if (is.null(dat)) next
    
    if (is.list(dat) && !is.data.frame(dat) && !is.null(dat$dat)) {
      dat <- dat$dat
    }
    if (!is.data.frame(dat) || nrow(dat) == 0L) {
      message("    Empty data or not a data frame; skipping")
      next
    }
    
    required <- c(
      "SNP", "id.exposure", "id.outcome", "exposure", "outcome",
      "mr_keep", "beta.exposure", "se.exposure",
      "beta.outcome", "se.outcome"
    )
    missing_cols <- setdiff(required, names(dat))
    if (length(missing_cols)) {
      message("    Missing required columns: ", paste(missing_cols, collapse = ", "))
      next
    }
    
    dt <- as.data.table(dat)
    n_raw <- nrow(dt)
    
    if (!is.logical(dt$mr_keep)) {
      message("    mr_keep is not logical; check the RDS; skipping")
      next
    }
    
    # retain usable SNPs
    dt <- dt[mr_keep %in% TRUE]
    n_mr_keep <- nrow(dt)
    
    for (cc in c(
      "beta.exposure", "se.exposure",
      "beta.outcome", "se.outcome"
    )) {
      suppressWarnings(dt[, (cc) := as.numeric(get(cc))])
    }
    
    dt <- dt[
      !is.na(SNP) & nzchar(as.character(SNP)) &
        !is.na(id.exposure) & !is.na(id.outcome) &
        is.finite(beta.exposure) & is.finite(se.exposure) &
        is.finite(beta.outcome) & is.finite(se.outcome) &
        se.exposure > 0 & se.outcome > 0
    ]
    
    # check duplicate SNPs
    dt <- unique(dt)
    key_cols <- c("id.exposure", "id.outcome", "SNP")
    if (anyDuplicated(dt, by = key_cols)) {
      message("    Conflicting duplicate SNP records within an exposure-outcome pair; check data; skipping")
      next
    }
    
    message(
      "    Original rows: ", n_raw,
      "；mr_keep=TRUE：", n_mr_keep,
      "; after numeric checks: ", nrow(dt)
    )
    
    if (nrow(dt) < 2L) {
      message("    Fewer than 2 usable rows; skipping")
      next
    }
    
    # count SNPs by pair
    input_counts <- dt[
      , .(n_input_snps = uniqueN(SNP)),
      by = .(id.exposure, id.outcome)
    ]
    
    # start IVW
    mrdf <- tryCatch(
      TwoSampleMR::mr(as.data.frame(dt), method_list = methods),
      error = function(e) {
        message("    mr() failed: ", e$message)
        NULL
      }
    )
    if (is.null(mrdf) || nrow(mrdf) == 0L) next
    
    mrdf <- as.data.table(mrdf)
    
    # merge SNP counts
    mrdf <- merge(
      mrdf, input_counts,
      by = c("id.exposure", "id.outcome"),
      all.x = TRUE,
      sort = FALSE
    )
    mrdf[, `:=`(
      exposure_file = exposure_name,
      outcome_dir   = outcome_name
    )]
    
    if (any(
      !is.na(mrdf$nsnp) &
      !is.na(mrdf$n_input_snps) &
      mrdf$nsnp != mrdf$n_input_snps
    )) {
      message("    Note: some methods returned nsnp different from the input SNP count; check output")
    }
    
    res_list[[length(res_list) + 1L]] <- mrdf
  }
  
  if (length(res_list)) {
    final_df <- rbindlist(res_list, fill = TRUE)
    out_path <- file.path(
      out_dir, paste0("MR_basic_", outcome_name, ".csv")
    )
    fwrite(final_df, out_path)
    message("  Saved: ", out_path, "（", nrow(final_df), " rows)")
  } else {
    message("  No valid results: ", outcome_name)
  }
}

message("\nAll complete: ", out_dir)
