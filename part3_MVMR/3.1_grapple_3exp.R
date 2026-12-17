#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(GRAPPLE)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 1.1_grapple_3exp.R <early_time_point> <p_thres> <7years|8years>")
}
tp <- args[1]
p_thres <- as.numeric(args[2])
late_tp <- args[3]
pair_id <- paste(tp, late_tp, sep = "_")

base_dir <- "path"
work_root <- file.path(base_dir, "s3_flowmr")

data_dir <- "path/s0_data"
moba_dir <- file.path(data_dir, "exposure", "Moba")

sel_child <- file.path(data_dir, "exposure", "EGG", "cleaned_child_bmi_egg.tsv")
sel_adult <- file.path(data_dir, "exposure", "adult_BMI", "cleaned_adult_BMI_rmUKB.tsv")
exp_child <- file.path(
  moba_dir,
  sprintf("cleaned_childhood_bmi_nature_metab_2022_%s.tsv", tp)
)
exp_late <- file.path(
  moba_dir,
  sprintf("cleaned_childhood_bmi_nature_metab_2022_%s.tsv", late_tp)
)
exp_adult <- file.path(data_dir, "exposure", "adult_BMI", "cleaned_adult_bmi_ukb.tsv")

outcome_dir <- file.path(data_dir, "outcome")
plink_path <- "/usr/local/bin/plink"
bfile_path <- "path/s0_data/ref_panel/EUR"
tp_dir <- file.path(
  work_root, "flowmr_results_3exp", paste0("p", p_thres), pair_id
)

std_dir <- file.path(work_root, "grapple_std")

outcome_files <- list.files(
  outcome_dir,
  pattern = "outcome\\.chr1_22\\.filtered\\.tsv$",
  full.names = TRUE
)
out_labels <- sub(
  "[._]?outcome\\.chr1_22\\.filtered\\.tsv$",
  "", basename(outcome_files)
)

dir.create(std_dir, recursive = TRUE, showWarnings = FALSE)

std_input <- function(src, dst, selection = FALSE) {
  if (file.exists(dst)) {
    if (selection || "eaf" %in% names(fread(dst, nrows = 0))) {
      return(dst)
    }
  }

  header <- names(fread(src, nrows = 0))
  wanted <- if (selection) {
    c("SNP", "pval")
  } else {
    c("SNP", "effect_allele", "other_allele", "beta", "se", "pval")
  }
  old_names <- c(
    SNP = "RSID",
    effect_allele = "EA",
    other_allele = "NEA",
    beta = "BETA",
    se = "SE",
    pval = "P"
  )
  from <- ifelse(wanted %in% header, wanted, old_names[wanted])

  if (!selection) {
    freq <- if ("eaf" %in% header) {
      "eaf"
    } else if ("EAF" %in% header) {
      "EAF"
    } else {
      NULL
    }
    if (!is.null(freq)) {
      from <- c(from, freq)
      wanted <- c(wanted, "eaf")
    }
  }

  dat <- fread(src, select = unname(from))
  setnames(dat, old = unname(from), new = wanted)
  if (!selection) {
    dat[, `:=`(
      effect_allele = toupper(effect_allele),
      other_allele = toupper(other_allele)
    )]
    if (!"eaf" %in% names(dat)) dat[, eaf := NA_real_]
  }

  tmp <- tempfile(tmpdir = std_dir, fileext = ".tsv")
  fwrite(dat, tmp, sep = "\t")
  if (!file.rename(tmp, dst)) stop("Cannot write: ", dst)
  dst
}

sel_child <- std_input(
  sel_child, file.path(std_dir, "sel_child.tsv"), selection = TRUE
)
sel_adult <- std_input(
  sel_adult, file.path(std_dir, "sel_adult.tsv"), selection = TRUE
)
exp_child <- std_input(
  exp_child, file.path(std_dir, paste0("exp_child_", tp, ".tsv"))
)
exp_late <- std_input(
  exp_late, file.path(std_dir, paste0("exp_child_", late_tp, ".tsv"))
)
exp_adult <- std_input(
  exp_adult, file.path(std_dir, "exp_adult.tsv")
)

for (j in seq_along(outcome_files)) {
  lab <- out_labels[j]
  out_file <- std_input(
    outcome_files[j], file.path(std_dir, paste0("out_", lab, ".tsv"))
  )
  run_dir <- file.path(tp_dir, lab)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(run_dir)
  message("Start: ", tp, " + ", late_tp, " / ", lab)

  # start GRAPPLE
  data.list <- GRAPPLE::getInput(
    sel.files = c(sel_child, sel_adult),
    exp.files = c(exp_child, exp_late, exp_adult),
    out.files = out_file,
    plink_refdat = bfile_path,
    max.p.thres = p_thres,
    cal.cor = TRUE,
    p.thres.cor = 0.5,
    clump_r2 = 0.001,
    get.marker.candidates = FALSE,
    plink_exe = plink_path
  )

  saveRDS(data.list, sprintf("grapple_input_%s_%s.rds", pair_id, lab))

  used <- c(
    "gamma_out1", "se_out1",
    "gamma_exp3", "se_exp3",
    "gamma_exp2", "se_exp2",
    "gamma_exp1", "se_exp1"
  )
  dat <- data.list$data
  dat <- dat[complete.cases(dat[, used]), , drop = FALSE]

  Gamma_hat <- rbind(
    dat$gamma_out1, dat$gamma_exp3, dat$gamma_exp2, dat$gamma_exp1
  )
  Sd_hat <- rbind(
    dat$se_out1, dat$se_exp3, dat$se_exp2, dat$se_exp1
  )
  cor_mat <- data.list$cor.mat[4:1, 4:1]

  trait_names <- c(
    "outcome", "adult_bmi", paste0("child_bmi_", late_tp),
    paste0("child_bmi_", tp)
  )
  rownames(Gamma_hat) <- trait_names
  rownames(Sd_hat) <- trait_names
  dimnames(cor_mat) <- list(trait_names, trait_names)

  saveRDS(
    list(
      tp = tp, late_tp = late_tp, outcome = lab, p_thres = p_thres,
      n_snp = nrow(dat), snp = dat$SNP,
      Gamma_hat = Gamma_hat, Sd_hat = Sd_hat, cor_mat = cor_mat
    ),
    sprintf("flowmr_input_%s_%s.rds", pair_id, lab)
  )

  fwrite(
    data.table(
      SNP = dat$SNP,
      beta_outcome = dat$gamma_out1, se_outcome = dat$se_out1,
      beta_adult = dat$gamma_exp3, se_adult = dat$se_exp3,
      beta_late = dat$gamma_exp2, se_late = dat$se_exp2,
      beta_early = dat$gamma_exp1, se_early = dat$se_exp1,
      selection_pval = dat$selection_pvals
    ),
    sprintf("flowmr_input_%s_%s.tsv", pair_id, lab),
    sep = "\t"
  )

  fwrite(
    as.data.table(cor_mat, keep.rownames = "trait"),
    sprintf("flowmr_cor_%s_%s.tsv", pair_id, lab),
    sep = "\t"
  )

  message("Complete: ", tp, " + ", late_tp, " / ", lab, "; IV count: ", nrow(dat))
}
