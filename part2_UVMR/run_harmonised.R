# select IVs and harmonize

project_dir <- "/path/part9_revision_check"
child_dir <- file.path(project_dir, "s0_data/exposure/Moba")
adult_file <- file.path(project_dir, "s0_data/exposure/adult_BMI/cleaned_adult_BMI_rmUKB.tsv")
outcome_dir <- file.path(project_dir, "s0_data/outcome")
reference_bfile <- file.path(project_dir, "s0_data/ref_panel/EUR") # PLINK prefix
plink <- "/usr/local/bin/plink"
output_base <- file.path(project_dir, "s2_UVMR/output")

# set parameters
child_p <- 1e-5            # F filter before clumping
adult_p <- 5e-8            # F filter after clumping
ld_r2 <- 0.001
ld_kb <- 10000
f_min <- 10
harmonise_action <- 2
child_min_pval <- 1e-200   
adult_min_pval <- 1e-300   
adult_clump_p2 <- 1        
plink_memory_mb <- 2048
plink_threads <- 2

library(data.table)
library(TwoSampleMR)
setDTthreads(2)
na_values <- c(".", "NA", "")
base_alleles <- c("A", "T", "C", "G")
ages <- c("birth", "6weeks", "3months", "6months", "8months", "1year", "1y5m", "2years", "3years", "5years", "7years", "8years", "adult")
outcomes <- c("AD", "CAD", "CRC", "HF", "MS", "PD", "T2DM", "breastCA", "prostateCA")

# read GWAS data
read_gwas <- function(path) {
  columns <- names(fread(path, nrows = 0))
  needed <- c("RSID", "CHR", "BP", "EA", "NEA", "EAF", "BETA", "SE", "P", "N")
  x <- fread(path, select = columns[toupper(trimws(columns)) %in% needed], na.strings = na_values)
  setnames(x, toupper(trimws(names(x))))
  nums <- intersect(c("BETA", "SE", "P", "N", "EAF"), names(x))
  x[, (nums) := lapply(.SD, as.numeric), .SDcols = nums]
  x[, RSID := tolower(gsub("[[:space:]]", "", RSID))]
  x
}

format_mr <- function(x, type, label, min_p) {
  z <- format_data(as.data.frame(x), type = type, snp_col = "RSID",
    beta_col = "BETA", se_col = "SE", effect_allele_col = "EA", other_allele_col = "NEA",
    eaf_col = "EAF", pval_col = "P", samplesize_col = "N", min_pval = min_p)
  z[[type]] <- label
  z[[paste0("id.", type)]] <- label
  z
}

run_dir <- file.path(output_base, format(Sys.time(), "run_%Y%m%d_%H%M%S"))
if (dir.exists(run_dir)) stop("existence：", run_dir)
iv_dir <- file.path(run_dir, "01_iv")
harmonised_dir <- file.path(run_dir, "02_harmonised")
dir.create(iv_dir, recursive = TRUE)
dir.create(harmonised_dir, recursive = TRUE)

# start IV selection
ivs <- list()
iv_summary <- list()
for (age in ages) {
  message("filter IV：", age)
  exposure_file <- if (age == "adult") adult_file else
    file.path(child_dir, paste0("cleaned_childhood_bmi_nature_metab_2022_", age, ".tsv"))
  dat <- read_gwas(exposure_file)
  p_limit <- if (age == "adult") adult_p else child_p

  if (age == "adult") {
    stopifnot(all(is.finite(dat$P) & dat$P >= 0 & dat$P <= 1))
    candidates <- dat[P <= adult_p]
    # check adult IVs
    stopifnot(!anyDuplicated(candidates$RSID), all(grepl("^rs[0-9]+$", candidates$RSID)),
      all(candidates$EA %in% base_alleles), all(candidates$NEA %in% base_alleles),
      all(candidates$EA != candidates$NEA), all(is.finite(candidates$BETA)),
      all(is.finite(candidates$SE) & candidates$SE > 0),
      all(is.finite(candidates$EAF) & candidates$EAF > 0 & candidates$EAF < 1),
      all(is.finite(candidates$N) & candidates$N > 3))
    clump_dat <- candidates[, .(SNP = RSID, P)]
  } else {
    candidates <- dat[P < child_p]
    candidates[, F_STAT := (BETA / SE)^2]
    # filter childhood IVs
    candidates <- candidates[F_STAT > f_min & EA %in% base_alleles & NEA %in% base_alleles]
    formatted <- as.data.table(format_mr(candidates, "exposure", age, child_min_pval))
    clump_dat <- formatted[, .(SNP, P = pval.exposure)]
  }
  rm(dat); invisible(gc())
  if (!nrow(clump_dat)) stop(age, "Candidates who did not meet the screening criteria SNP")

  clump_input <- file.path(iv_dir, paste0(age, "_clump_input.tsv"))
  prefix <- file.path(iv_dir, age)
  fwrite(clump_dat, clump_input, sep = "\t")
  args <- c("--bfile", reference_bfile, "--clump", clump_input,
    "--clump-p1", p_limit, "--clump-r2", ld_r2, "--clump-kb", ld_kb)
  if (age == "adult") args <- c(args, "--clump-p2", adult_clump_p2)
  args <- c(args, "--memory", plink_memory_mb, "--threads", plink_threads, "--out", prefix)
  status <- system2(plink, vapply(as.character(args), shQuote, character(1)))
  if (status != 0 || !file.exists(paste0(prefix, ".clumped"))) stop(age, " PLINK clumping fail")
  selected <- fread(paste0(prefix, ".clumped"))$SNP
  iv <- candidates[RSID %in% selected][!duplicated(RSID)]
  iv[, F_STAT := (BETA / SE)^2]
  if (age == "adult") iv <- iv[F_STAT > f_min]
  if (!nrow(iv)) stop(age, "Unrestricted IV")
  ivs[[age]] <- iv
  fwrite(iv, file.path(iv_dir, paste0(age, "_IV.tsv")), sep = "\t", na = "NA")
  iv_summary[[age]] <- data.table(age = age, candidates = nrow(clump_dat), clumped = length(selected),
    final_IV = nrow(iv), mean_F = mean(iv$F_STAT), min_F = min(iv$F_STAT))
}
fwrite(rbindlist(iv_summary), file.path(iv_dir, "IV_summary.tsv"), sep = "\t")

# prepare EUR allele frequencies
all_snps <- unique(unlist(lapply(ivs, function(x) x$RSID), use.names = FALSE))
snp_file <- file.path(iv_dir, "all_IV_snps.txt")
writeLines(all_snps, snp_file)
freq_prefix <- file.path(iv_dir, "EUR_IV_frequency")
args <- c("--bfile", reference_bfile, "--extract", snp_file, "--freq", "counts",
  "--memory", plink_memory_mb, "--threads", plink_threads, "--out", freq_prefix)
status <- system2(plink, vapply(as.character(args), shQuote, character(1)))
if (status != 0 || !file.exists(paste0(freq_prefix, ".frq.counts"))) stop("EUR frequency extraction failed")
freq <- fread(paste0(freq_prefix, ".frq.counts"))

# start harmonizing
harmonise_summary <- list()
for (disease in outcomes) {
  message("Coordinated Outcome：", disease)
  y <- read_gwas(file.path(outcome_dir, paste0(disease, "_outcome.chr1_22.filtered.tsv")))
  no_eaf <- !"EAF" %in% names(y)
  if (no_eaf) y[, EAF := NA_real_]
  y <- y[RSID %in% all_snps]
  folder <- file.path(harmonised_dir, paste0(disease, "_outcome.chr1_22.filtered_ready"))
  dir.create(folder)

  for (age in ages) {
    x <- ivs[[age]]
    min_p <- if (age == "adult") adult_min_pval else child_min_pval
    exp_dat <- format_mr(x, "exposure", age, min_p)
    out_dat <- format_mr(y[RSID %in% x$RSID], "outcome", disease, min_p)
    # check effect estimates
    exp_dat <- exp_dat[is.finite(exp_dat$beta.exposure) & is.finite(exp_dat$se.exposure) &
      !is.na(exp_dat$effect_allele.exposure) & !is.na(exp_dat$other_allele.exposure), ]
    out_dat <- out_dat[is.finite(out_dat$beta.outcome) & is.finite(out_dat$se.outcome) &
      !is.na(out_dat$effect_allele.outcome) & !is.na(out_dat$other_allele.outcome), ]
    if (!nrow(exp_dat) || !nrow(out_dat)) stop(age, " / ", disease, "No valid SNP matches found")
    h <- harmonise_data(exp_dat, out_dat, action = harmonise_action)
    h <- h[is.finite(h$beta.exposure) & is.finite(h$se.exposure) &
      is.finite(h$beta.outcome) & is.finite(h$se.outcome), ]
    if (!nrow(h)) stop(age, " / ", disease, " No valid SNP after harmonization")
    h$F.exposure <- (h$beta.exposure / h$se.exposure)^2
    h$eaf.outcome.source <- "outcome_GWAS"

    if (no_eaf) {
      i <- match(h$SNP, freq$SNP)
      ea <- h$effect_allele.outcome; oa <- h$other_allele.outcome
      a1 <- freq$A1[i]; a2 <- freq$A2[i]; af <- freq$C1[i] / (freq$C1[i] + freq$C2[i])
      eaf <- rep(NA_real_, nrow(h))
      for (strand in c("original", "complement")) {
        e <- if (strand == "original") ea else chartr("ACGT", "TGCA", ea)
        o <- if (strand == "original") oa else chartr("ACGT", "TGCA", oa)
        j <- which(is.na(eaf) & e == a1 & o == a2); eaf[j] <- af[j]
        j <- which(is.na(eaf) & e == a2 & o == a1); eaf[j] <- 1 - af[j]
      }
      h$eaf.outcome <- eaf
      h$eaf.outcome.source <- ifelse(is.na(eaf), "unresolved", "EUR_reference_after_harmonisation")
    }

    name <- if (age == "adult") "clumped_adult_bmi_rmukb_harmonised.rds" else
      paste0("clumped_childhood_bmi_nature_metab_2022_", age, "_harmonised.rds")
    saveRDS(h, file.path(folder, name))
    harmonise_summary[[paste(age, disease)]] <- data.table(age = age, outcome = disease,
      selected_IV = nrow(x), matched = nrow(h), usable = sum(h$mr_keep %in% TRUE),
      excluded = sum(!(h$mr_keep %in% TRUE)))
  }
  rm(y); invisible(gc())
}
fwrite(rbindlist(harmonise_summary), file.path(harmonised_dir, "harmonise_summary.tsv"), sep = "\t")
message("results save in：", run_dir)
