#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(FLOWMR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || length(args) > 3) {
  stop("Usage: Rscript step2_flowmr.R <time_point> <p_thres> [outcome_label]")
}

tp <- args[1]
p_thres <- as.numeric(args[2])

base_dir <- "path"
work_root <- file.path(base_dir, "s3_flowmr")
tp_dir <- file.path(work_root, "flowmr_results", paste0("p", p_thres), tp)

labels <- if (length(args) == 3) {
  args[3]
} else {
  list.dirs(tp_dir, recursive = FALSE, full.names = FALSE)
}

for (lab in labels) {
  run_dir <- file.path(tp_dir, lab)
  input_file <- file.path(run_dir, sprintf("flowmr_input_%s_%s.rds", tp, lab))
  message("Start: ", tp, " / ", lab)

  res <- tryCatch({
    inp <- readRDS(input_file)
    RNGkind("L'Ecuyer-CMRG")
    set.seed(2026)
    # start FLOW-MR
    fit <- BayesMediation(
      inp$Gamma_hat, inp$Sd_hat,
      cor = inp$cor_mat, inv = TRUE,
      iter = 15000, warmup = 5000, Raw = TRUE
    )
    saveRDS(fit, file.path(run_dir, sprintf("flowmr_fit_%s_%s.rds", tp, lab)))

    sm <- fit$summary
    raw <- fit$raw
    if (is.null(sm)) sm <- fit$summary_first
    if (is.null(raw)) raw <- fit$raw_first

    rhat_col <- if ("Rhat" %in% colnames(sm)) "Rhat" else "R_hat"
    val <- function(par, col) sm[par, col]

    tot <- total_effect(raw, K = 3, warmup = 5000)
    ind <- indirect_effect(raw, K = 3, path = c(3, 2, 1), warmup = 5000)

    data.table(
      time_point = tp, outcome = lab, p_thres = p_thres, n_snp = inp$n_snp,
      direct_child = val("B[1,3]", "mean"),
      direct_child_l = val("B[1,3]", "2.5%"),
      direct_child_u = val("B[1,3]", "97.5%"),
      direct_child_rhat = val("B[1,3]", rhat_col),
      direct_child_ess = val("B[1,3]", "ESS"),
      direct_adult = val("B[1,2]", "mean"),
      direct_adult_l = val("B[1,2]", "2.5%"),
      direct_adult_u = val("B[1,2]", "97.5%"),
      child_to_adult = val("B[2,3]", "mean"),
      child_to_adult_l = val("B[2,3]", "2.5%"),
      child_to_adult_u = val("B[2,3]", "97.5%"),
      total_child = tot[1, 3, 1],
      total_child_l = tot[1, 3, 2],
      total_child_u = tot[1, 3, 4],
      indirect_child = ind[1, "Mean"],
      indirect_child_l = ind[1, "2.5%"],
      indirect_child_u = ind[1, "97.5%"],
      slab_prop_outcome = val("p[1]", "mean"),
      slab_prop_adult = val("p[2]", "mean"),
      slab_prop_child = val("p[3]", "mean"),
      cor_child_adult = inp$cor_mat[2, 3],
      cor_adult_outcome = inp$cor_mat[1, 2],
      cor_child_outcome = inp$cor_mat[1, 3],
      max_rhat = max(sm[, rhat_col], na.rm = TRUE),
      min_ess = min(sm[, "ESS"], na.rm = TRUE)
    )
  }, error = function(e) {
    message("Failed: ", tp, " / ", lab, "：", conditionMessage(e))
    data.table(time_point = tp, outcome = lab, p_thres = p_thres,
               error = conditionMessage(e))
  })

  fwrite(res, file.path(tp_dir, sprintf("summary_%s_p%s_%s.csv", tp, p_thres, lab)))
  message("Complete: ", tp, " / ", lab)
}
