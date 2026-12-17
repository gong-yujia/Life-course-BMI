#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

base_dir <- "/path/03_steiger_filtered"
out_dir <- file.path(dirname(base_dir), "04_MR_Q_Egger")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# calculate I2GX
isq_gx <- function(y, s) {
  w <- 1 / s^2
  mu <- sum(w * y) / sum(w)
  Q <- sum(w * (y - mu)^2)
  if (!is.finite(Q)) return(NA_real_)
  if (Q == 0) return(0)
  max(0, (Q - (length(y) - 1)) / Q)
}

# load filtered inputs
subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)
subdirs <- subdirs[grepl(
  "_outcome\\.chr1_22\\.filtered_ready$", basename(subdirs)
)]
if (!length(subdirs)) stop("no file")

results <- list()

for (folder in subdirs) {
  outcome_name <- sub(
    "_outcome\\.chr1_22\\.filtered_ready$", "", basename(folder)
  )
  files <- list.files(
    folder, pattern = "_steiger_filtered\\.rds$", full.names = TRUE
  )
  
  for (file in files) {
    exposure_name <- sub("_steiger_filtered\\.rds$", "", basename(file))
    
    obj <- tryCatch(
      readRDS(file),
      error = function(e) {
        message("read fail：", file, "；", conditionMessage(e))
        NULL
      }
    )
    if (is.null(obj)) next
    if (is.list(obj) && !is.data.frame(obj) && !is.null(obj$dat)) {
      obj <- obj$dat
    }
    if (!is.data.frame(obj)) next
    
    dt <- as.data.table(obj)
    # check required columns
    needed <- c(
      "SNP", "id.exposure", "id.outcome", "exposure", "outcome",
      "mr_keep", "steiger_dir",
      "beta.exposure", "se.exposure",
      "beta.outcome", "se.outcome"
    )
    if (!all(needed %in% names(dt))) {
      message("no necessary coloum：", file)
      next
    }
    
    dt <- dt[mr_keep == TRUE & steiger_dir == TRUE]
    
    for (cc in c(
      "beta.exposure", "se.exposure",
      "beta.outcome", "se.outcome"
    )) {
      dt[, (cc) := suppressWarnings(as.numeric(get(cc)))]
    }
    
    dt <- dt[
      is.finite(beta.exposure) & is.finite(se.exposure) &
        is.finite(beta.outcome) & is.finite(se.outcome) &
        se.exposure > 0 & se.outcome > 0
    ]
    # check duplicate SNPs
    dt <- unique(dt)
    
    if (anyDuplicated(dt$SNP)) {
      message("duplicated SNP, skip：", file)
      next
    }
    
    if (nrow(dt) < 3) next
    
    if (uniqueN(dt$id.exposure) != 1 ||
        uniqueN(dt$id.outcome) != 1) {
      message("more than one exposure ID and one outcome ID, skip：", file)
      next
    }
    
    dat <- as.data.frame(dt)
    
    # test heterogeneity
    het <- tryCatch(
      mr_heterogeneity(
        dat,
        method_list = c("mr_ivw", "mr_egger_regression")
      ),
      error = function(e) {
        message("Q test fail：", file, "；", conditionMessage(e))
        NULL
      }
    )
    # test Egger intercept
    pleio <- tryCatch(
      mr_pleiotropy_test(dat),
      error = function(e) {
        message("Egger intercept fail：", file, "；", conditionMessage(e))
        NULL
      }
    )
    
    # extract Q statistics
    get_q <- function(method, column) {
      if (is.null(het) || !nrow(het) ||
          !all(c("method", column) %in% names(het))) {
        return(NA_real_)
      }
      i <- which(het$method == method)
      if (!length(i)) return(NA_real_)
      as.numeric(het[[column]][i[1]])
    }
    
    # extract intercept statistics
    get_pleio <- function(column) {
      if (is.null(pleio) || !nrow(pleio) ||
          !column %in% names(pleio)) {
        return(NA_real_)
      }
      as.numeric(pleio[[column]][1])
    }
    
    # calculate I2GX
    bx <- abs(dt$beta.exposure)
    sx <- dt$se.exposure
    sy <- dt$se.outcome
    
    results[[length(results) + 1L]] <- data.table(
      outcome = outcome_name,
      exposure = exposure_name,
      nsnp = nrow(dt),
      I2GX = isq_gx(bx, sx),
      I2GX_weighted = isq_gx(bx / sy, sx / sy),
      Q_ivw = get_q("Inverse variance weighted", "Q"),
      Qp_ivw = get_q("Inverse variance weighted", "Q_pval"),
      Q_egger = get_q("MR Egger", "Q"),
      Qp_egger = get_q("MR Egger", "Q_pval"),
      Egger_intercept = get_pleio("egger_intercept"),
      Egger_intercept_se = get_pleio("se"),
      Egger_intercept_p = get_pleio("pval")
    )
  }
}

if (!length(results)) stop("no analysed file")

res <- rbindlist(results)
# adjust P values
res[, `:=`(
  Qp_ivw_FDR = p.adjust(Qp_ivw, method = "BH"),
  Qp_egger_FDR = p.adjust(Qp_egger, method = "BH"),
  Egger_intercept_FDR = p.adjust(Egger_intercept_p, method = "BH")
), by = outcome]

# save results
fwrite(
  res,
  file.path(out_dir, "Q_and_Egger_intercept_summary.csv")
)
message("completed：", nrow(res), " exposure_outcome")
