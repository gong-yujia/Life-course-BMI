suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(mr.raps)
})

# set parameters
base_dir    <- "/path/03_steiger_filtered"
out_dir     <- file.path(dirname(base_dir), "08_MR_raps_results")
rds_pattern <- "_steiger_filtered\\.rds$"
min_snp     <- 3
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# run RAPS with fallback
run_raps <- function(bx, by, sx, sy) {
  small_od <- FALSE
  fit <- tryCatch(
    withCallingHandlers(
      mr.raps.overdispersed.robust(bx, by, sx, sy, loss.function = "huber"),
      warning = function(w) {
        if (grepl("overdispersion parameter is very small", conditionMessage(w))) small_od <<- TRUE
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
  if (!is.null(fit) && !small_od) return(list(fit = fit, model = "RAPS overdispersed robust (Huber)"))
  
  fit <- tryCatch(
    suppressWarnings(mr.raps.simple.robust(bx, by, sx, sy, loss.function = "huber")),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  list(fit = fit, model = "RAPS simple robust (Huber)")
}

# start batch analysis
subdirs <- list.dirs(base_dir, recursive = FALSE)
subdirs <- subdirs[grepl("_outcome\\.chr1_22\\.filtered_ready$", basename(subdirs))]

for (folder in subdirs) {
  outcome_name <- str_remove(basename(folder), "_outcome\\.chr1_22\\.filtered_ready$")
  message("📁 Outcome: ", outcome_name)
  
  res_list <- list()
  # process input files
  for (rds_path in list.files(folder, pattern = rds_pattern, full.names = TRUE)) {
    exposure_name <- str_remove(basename(rds_path), rds_pattern)
    
    dt <- as.data.table(readRDS(rds_path))
    dt <- dt[mr_keep == TRUE]
    dt <- dt[is.finite(beta.exposure) & se.exposure > 0 &
               is.finite(beta.outcome)  & se.outcome  > 0]
    # keep first record per SNP
    dt <- unique(dt, by = "SNP")
    if (nrow(dt) < min_snp) next
    
    res <- run_raps(dt$beta.exposure, dt$beta.outcome, dt$se.exposure, dt$se.outcome)
    if (is.null(res)) { message("  ✗ Fit failed: ", exposure_name); next }
    
    beta <- res$fit$beta.hat
    se   <- res$fit$beta.se
    lci  <- beta - qnorm(0.975) * se
    uci  <- beta + qnorm(0.975) * se
    
    res_list[[exposure_name]] <- data.table(
      outcome = outcome_name, exposure = exposure_name, nsnp = nrow(dt),
      beta = beta, se = se, lci = lci, uci = uci,
      pval = 2 * pnorm(-abs(beta / se)),
      OR = exp(beta), OR_lci = exp(lci), OR_uci = exp(uci),
      method = res$model
    )
  }
  
  if (length(res_list) > 0) {
    fwrite(rbindlist(res_list),
           file.path(out_dir, paste0("MR_raps_", outcome_name, ".csv")))
  }
}

message("Complete: ", out_dir)
