#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(FLOWMR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3 || length(args) > 4) {
  stop("Usage: Rscript 4.1_flowmr_3exp.R <early_time_point> <p_thres> <7years|8years> [outcome_label]")
}

tp <- args[1]
p_thres <- as.numeric(args[2])
late_tp <- args[3]
pair_id <- paste(tp, late_tp, sep = "_")
base_dir <- "/path"
work_root <- file.path(base_dir, "s3_flowmr")
tp_dir <- file.path(work_root, "flowmr_results_3exp", paste0("p", p_thres), pair_id)

labels <- if (length(args) == 4) {
  args[4]
} else {
  list.dirs(tp_dir, recursive = FALSE, full.names = FALSE)
}

summ <- function(x) {
  c(mean = mean(x), l = unname(quantile(x, 0.025)),
    u = unname(quantile(x, 0.975)))
}

for (lab in labels) {
  run_dir <- file.path(tp_dir, lab)
  input_file <- file.path(run_dir, sprintf("flowmr_input_%s_%s.rds", pair_id, lab))
  message("Start: ", pair_id, " / ", lab)

  res <- tryCatch({
    inp <- readRDS(input_file)
    cor_mat <- inp$cor_mat
    asym <- max(abs(cor_mat - t(cor_mat)))
    if (!is.finite(asym) || asym > 1e-8) {
      stop("Input cor_mat is not symmetric; maximum difference: ", signif(asym, 4))
    }
    cor_mat <- (cor_mat + t(cor_mat)) / 2
    min_eigen <- min(eigen(cor_mat, symmetric = TRUE, only.values = TRUE)$values)
    if (!is.finite(min_eigen) || min_eigen <= 0) {
      stop("Input cor_mat is not positive definite; minimum eigenvalue: ", signif(min_eigen, 4))
    }

   RNGkind("L'Ecuyer-CMRG")
    set.seed(2026)
    # start FLOW-MR
    fit <- BayesMediation(
      inp$Gamma_hat, inp$Sd_hat,
      cor = cor_mat, inv = TRUE,
      iter = 15000, warmup = 5000, Raw = TRUE
    )
    saveRDS(fit, file.path(run_dir, sprintf("flowmr_fit_%s_%s.rds", pair_id, lab)))

    sm <- if (!is.null(fit$summary_first)) fit$summary_first else fit$summary
    raw <- if (!is.null(fit$raw_first)) fit$raw_first else fit$raw
    rhat_col <- if ("Rhat" %in% colnames(sm)) "Rhat" else "R_hat"
    val <- function(par, col) sm[par, col]

    # inv=TRUE: B[i,j] is the direct j-to-i effect
    b <- function(i, j) get_posterior_samples(
      raw, par = "B", K = 4, ind = c(i, j), warmup = 5000
    )
    b12 <- b(1, 2); b13 <- b(1, 3); b14 <- b(1, 4)
    b23 <- b(2, 3); b24 <- b(2, 4); b34 <- b(3, 4)

    direct_late_draw <- b13
    direct_early_draw <- b14
    contrast_draw <- direct_late_draw - direct_early_draw

    if (abs(mean(direct_late_draw) - val("B[1,3]", "mean")) > 0.001 ||
        abs(mean(direct_early_draw) - val("B[1,4]", "mean")) > 0.001) {
      stop("Direct-effect posterior draws do not match the FLOW-MR summary")
    }
	
    contrast <- summ(contrast_draw)
    total_early <- summ(b14 + b12 * b24 + b13 * b34 + b12 * b23 * b34)
    total_late <- summ(b13 + b12 * b23)
    early_via_adult <- summ(b24 * b12)
    early_via_late <- summ(b34 * b13)
    early_via_late_adult <- summ(b34 * b23 * b12)
    late_via_adult <- summ(b23 * b12)

    data.table(
      early_time_point = tp, late_time_point = late_tp,
      outcome = lab, p_thres = p_thres, n_snp = inp$n_snp,
      direct_early = val("B[1,4]", "mean"),
      direct_early_l = val("B[1,4]", "2.5%"),
      direct_early_u = val("B[1,4]", "97.5%"),
      direct_early_rhat = val("B[1,4]", rhat_col),
      direct_early_ess = val("B[1,4]", "ESS"),
      direct_late = val("B[1,3]", "mean"),
      direct_late_l = val("B[1,3]", "2.5%"),
      direct_late_u = val("B[1,3]", "97.5%"),
      direct_late_rhat = val("B[1,3]", rhat_col),
      direct_late_ess = val("B[1,3]", "ESS"),
      direct_adult = val("B[1,2]", "mean"),
      direct_adult_l = val("B[1,2]", "2.5%"),
      direct_adult_u = val("B[1,2]", "97.5%"),
      late_to_adult = val("B[2,3]", "mean"),
      early_to_adult = val("B[2,4]", "mean"),
      early_to_late = val("B[3,4]", "mean"),
      contrast_late_minus_early = contrast["mean"],
      contrast_l = contrast["l"],
      contrast_u = contrast["u"],
      posterior_pr_late_gt_early = mean(contrast_draw > 0),
      posterior_cor_early_late = cor(direct_early_draw, direct_late_draw),
      total_early = total_early["mean"],
      total_early_l = total_early["l"],
      total_early_u = total_early["u"],
      total_late = total_late["mean"],
      total_late_l = total_late["l"],
      total_late_u = total_late["u"],
      indirect_early_via_adult = early_via_adult["mean"],
      indirect_early_via_adult_l = early_via_adult["l"],
      indirect_early_via_adult_u = early_via_adult["u"],
      indirect_early_via_late = early_via_late["mean"],
      indirect_early_via_late_l = early_via_late["l"],
      indirect_early_via_late_u = early_via_late["u"],
      indirect_early_via_late_adult = early_via_late_adult["mean"],
      indirect_early_via_late_adult_l = early_via_late_adult["l"],
      indirect_early_via_late_adult_u = early_via_late_adult["u"],
      indirect_late_via_adult = late_via_adult["mean"],
      indirect_late_via_adult_l = late_via_adult["l"],
      indirect_late_via_adult_u = late_via_adult["u"],
      slab_prop_outcome = val("p[1]", "mean"),
      slab_prop_adult = val("p[2]", "mean"),
      slab_prop_late = val("p[3]", "mean"),
      slab_prop_early = val("p[4]", "mean"),
      cor_early_late = cor_mat[3, 4],
      cor_early_adult = cor_mat[2, 4],
      cor_late_adult = cor_mat[2, 3],
      cor_early_outcome = cor_mat[1, 4],
      cor_late_outcome = cor_mat[1, 3],
      cor_adult_outcome = cor_mat[1, 2],
      max_rhat = max(sm[, rhat_col], na.rm = TRUE),
      min_ess = min(sm[, "ESS"], na.rm = TRUE)
    )
  }, error = function(e) {
    message("Failed: ", pair_id, " / ", lab, "：", conditionMessage(e))
    data.table(early_time_point = tp, late_time_point = late_tp,
               outcome = lab, p_thres = p_thres,
               error = conditionMessage(e))
  })

  fwrite(res, file.path(tp_dir,
    sprintf("summary_%s_p%s_%s.csv", pair_id, p_thres, lab)))
  if (!"error" %in% names(res)) message("Complete: ", pair_id, " / ", lab)
}
