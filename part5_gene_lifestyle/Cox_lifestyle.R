suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

read_input <- function(path, columns, id_columns = "eid") {
  if (!file.exists(path)) stop("Missing input file: ", path, call. = FALSE)
  data <- fread(
    path, select = columns, colClasses = list(character = id_columns),
    na.strings = c("", "NA", "NaN"), showProgress = FALSE
  )
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns)) {
    stop("Missing columns in ", path, ": ", paste(missing_columns, collapse = ", "), call. = FALSE)
  }
  for (column in id_columns) {
    ids <- data[[column]]
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("Missing or duplicate IDs in ", path, " (", column, ")", call. = FALSE)
    }
  }
  data
}

check_numeric <- function(data, columns) {
  for (column in columns) {
    x <- data[[column]]
    if (!is.numeric(x) || any(is.infinite(x))) {
      stop("Expected a numeric column with finite observed values: ", column, call. = FALSE)
    }
  }
}

read_original_pgs <- function(archive) {
  if (!file.exists(archive)) stop("Missing PGS archive: ", archive, call. = FALSE)
  score_names <- c("PGS_1y5m", "PGS_adult")
  profiles <- paste0(
    "bothsex_PGS/", c("1y5m", "adult"), "_PRS_score_merged_phi1e2_allchr_zscore.profile"
  )
  members <- untar(archive, list = TRUE)
  if (any(vapply(profiles, function(profile) sum(members == profile), integer(1)) != 1L)) {
    stop("The archive must contain one copy of each named 1y5m and adult profile.", call. = FALSE)
  }
  extract_dir <- tempfile("t2dm_pgs_")
  dir.create(extract_dir)
  on.exit(unlink(extract_dir, recursive = TRUE), add = TRUE)
  if (untar(archive, files = profiles, exdir = extract_dir) != 0L) {
    stop("Could not extract the two PGS profiles.", call. = FALSE)
  }

  scores <- checks <- vector("list", length(profiles))
  for (i in seq_along(profiles)) {
    data <- read_input(file.path(extract_dir, profiles[i]), c("FID", "IID", "PRS_Z"), c("FID", "IID"))
    if (!identical(data$FID, data$IID)) stop("FID and IID disagree in ", profiles[i], call. = FALSE)
    check_numeric(data, "PRS_Z")
    checks[[i]] <- data[, .(
      PGS = score_names[i], Profile = profiles[i], N = .N, Missing = sum(is.na(PRS_Z)),
      Mean = mean(PRS_Z, na.rm = TRUE), SD = sd(PRS_Z, na.rm = TRUE)
    )]
    scores[[i]] <- data[, .(eid = IID, PGS = PRS_Z)]
    setnames(scores[[i]], "PGS", score_names[i])
  }
  # Retain the supplied PRS_Z values and join participants by ID.
  list(data = merge(scores[[1]], scores[[2]], by = "eid", all = TRUE), qc = rbindlist(checks))
}

date_from_input <- function(x) {
  dates <- as.IDate(gsub("/", "-", as.character(x), fixed = TRUE))
  if (any(is.na(dates) != is.na(x))) stop("Unrecognized T2DM or enrollment dates.", call. = FALSE)
  dates
}

build_cohort <- function(data_dir, pgs, lifestyle, covariates) {
  lifestyle_vars <- lifestyle$Variable
  cov <- read_input(file.path(data_dir, "covariants_all.csv"), c("eid", covariates))
  life <- read_input(file.path(data_dir, "Lifestyle_noalcohol.csv"), c("eid", lifestyle_vars))
  outcome <- read_input(
    file.path(data_dir, "outcome_cox", "T2DM_for_cox.csv"),
    c("eid", "enroll_date", "T2DM_date", "T2DM_event", "follow_up_time")
  )
  if (any(!is.na(outcome$T2DM_event) & !outcome$T2DM_event %in% 0:1)) {
    stop("T2DM_event must use 0 and 1.", call. = FALSE)
  }
  # The merged PGS table in the original analysis used a left join to covariates.
  joined <- merge(pgs, cov, by = "eid", all.x = TRUE)
  joined <- merge(merge(joined, outcome, by = "eid"), life, by = "eid")
  categorical_covariates <- c("Sex_num", "Genotype_batch_num", "Education_group")
  numeric_covariates <- setdiff(covariates, categorical_covariates)
  check_numeric(joined, c("PGS_1y5m", "PGS_adult", "follow_up_time", "T2DM_event", numeric_covariates))

  # Use the supplied event flags and follow-up duration, as in the original analysis.
  positive <- joined[!is.na(follow_up_time) & follow_up_time > 0]
  positive[, follow_up_years := follow_up_time / 365.25]
  for (column in categorical_covariates) {
    x <- positive[[column]]
    if (any(!is.na(x) & !x %in% c(1, 2))) stop("Unexpected coding in ", column, call. = FALSE)
    set(positive, j = column, value = factor(x, levels = c(1, 2)))
  }
  for (column in lifestyle_vars) {
    x <- positive[[column]]
    if (any(!is.na(x) & !x %in% c(1, 0))) stop("Unexpected coding in ", column, call. = FALSE)
    # Raw code 1 is favorable. Treatment coding gives unfavorable the model dummy 1.
    set(positive, j = column, value = factor(x, levels = c(1, 0), labels = c("Favorable", "Unfavorable")))
  }

  required <- c("follow_up_years", "T2DM_event", "PGS_1y5m", "PGS_adult", lifestyle_vars, covariates)
  # Require both PGS in one complete-case cohort before fitting either model.
  complete <- positive[complete.cases(positive[, ..required])]
  if (!nrow(complete) || !any(complete$T2DM_event == 1L)) {
    stop("The complete-case cohort is empty or contains no T2DM events.", call. = FALSE)
  }
  diagnosis <- date_from_input(complete$T2DM_date)
  enrollment <- date_from_input(complete$enroll_date)
  is_event <- complete$T2DM_event == 1L
  flow <- data.table(
    N_PGS = nrow(pgs), N_lifestyle_file = nrow(life), N_joined = nrow(joined),
    N_missing_follow_up = sum(is.na(joined$follow_up_time)),
    N_nonpositive_follow_up = sum(joined$follow_up_time <= 0, na.rm = TRUE),
    N_positive_follow_up = nrow(positive), N_incomplete = nrow(positive) - nrow(complete),
    N_common = nrow(complete), Events = sum(is_event),
    Events_on_before_enrollment = sum(is_event & diagnosis <= enrollment, na.rm = TRUE),
    Events_after_2022_10_31 = sum(is_event & diagnosis > as.IDate("2022-10-31"), na.rm = TRUE),
    Events_with_missing_diagnosis_date = sum(is_event & is.na(diagnosis))
  )
  list(data = complete[, ..required], flow = flow)
}

fit_cox <- function(data, terms, model_id) {
  formula <- reformulate(terms, response = "Surv(follow_up_years, T2DM_event)")
  fit <- withCallingHandlers(
    coxph(
      formula, data = data, ties = "efron", na.action = na.fail, y = FALSE,
      control = coxph.control(eps = 1e-9, iter.max = 30)
    ),
    warning = function(w) stop(model_id, ": ", conditionMessage(w), call. = FALSE)
  )
  if (fit$n != nrow(data) || fit$nevent != sum(data$T2DM_event) ||
      any(!is.finite(coef(fit))) || any(!is.finite(vcov(fit)))) {
    stop("Invalid risk set or coefficient estimates in ", model_id, call. = FALSE)
  }
  fit
}

hazard_ratio <- function(fit, terms) {
  beta <- sum(coef(fit)[terms])
  se <- sqrt(sum(vcov(fit)[terms, terms, drop = FALSE]))
  if (!is.finite(beta) || !is.finite(se) || se <= 0) {
    stop("Cannot estimate the contrast: ", paste(terms, collapse = " + "), call. = FALSE)
  }
  ci <- exp(beta + c(-1, 1) * qnorm(0.975) * se)
  data.table(HR = exp(beta), Lower95 = ci[1], Upper95 = ci[2], P_Wald = 2 * pnorm(-abs(beta / se)))
}

summarize_fit <- function(fit, id) {
  fit_summary <- summary(fit)
  term_table <- fit_summary$coefficients
  ci_table <- fit_summary$conf.int
  coefficients <- cbind(id, data.table(
    Term = rownames(term_table), Beta = unname(term_table[, "coef"]),
    SE = unname(term_table[, "se(coef)"]), Wald_z = unname(term_table[, "z"]),
    P_Wald = unname(term_table[, "Pr(>|z|)"]), HR = unname(ci_table[, "exp(coef)"]),
    Lower95 = unname(ci_table[, "lower .95"]), Upper95 = unname(ci_table[, "upper .95"])
  ))
  formula_lines <- deparse(formula(fit), width.cutoff = 100L)
  statistics <- cbind(id, data.table(
    N = fit$n, Events = fit$nevent, Parameters = length(coef(fit)), Iterations = fit$iter,
    LogLik_null = fit$loglik[1], LogLik_fitted = fit$loglik[2], AIC = AIC(fit),
    Apparent_C_index = unname(fit_summary$concordance[1]), C_index_SE = unname(fit_summary$concordance[2]),
    Model_LRT_chisq = unname(fit_summary$logtest["test"]), Model_LRT_P = unname(fit_summary$logtest["pvalue"]),
    Model_Wald_chisq = unname(fit_summary$waldtest["test"]), Model_Wald_P = unname(fit_summary$waldtest["pvalue"]),
    Model_Score_chisq = unname(fit_summary$sctest["test"]), Model_Score_P = unname(fit_summary$sctest["pvalue"]),
    Formula = paste(trimws(formula_lines), collapse = " ")
  ))
  list(
    coefficients = coefficients, statistics = statistics,
    text = c(paste("MODEL", id$Model_ID), formula_lines, capture.output(print(fit_summary, digits = 7L)), "")
  )
}

run_t2dm_lifestyle_cox <- function(project_dir,
                                 output_dir = file.path(project_dir, "results", "T2DM_1y5m_lifestyle_reproduction")) {
  old_options <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old_options), add = TRUE)
  lifestyle <- data.table(
    Variable = c("Sedentary_score", "Smoking_score", "Diet_score", "Physical_score", "Sleep_score"),
    Lifestyle = c("Sedentary time", "Smoking", "Diet", "Physical activity", "Sleep duration"),
    Raw_favorable = 1L, Raw_unfavorable = 0L, Model_dummy_favorable = 0L, Model_dummy_unfavorable = 1L,
    Favorable = c("TV plus computer time below 2 h/day", "Never or former smoker",
                  "At least 5 of 8 diet criteria met", "At least 3000 MET-min/week", "6 to 8 h/day inclusive"),
    Unfavorable = c("TV plus computer time at least 2 h/day", "Current smoker",
                    "0 to 4 of 8 diet criteria met", "Below 3000 MET-min/week", "Below 6 or above 8 h/day")
  )
  covariates <- c("Age", "Sex_num", "Genotype_batch_num", "Education_group", "Townsend_index", paste0("PC", 1:10))
  data_dir <- file.path(project_dir, "data")
  pgs <- read_original_pgs(file.path(data_dir, "bothsex_PGS.tar.gz"))
  cohort <- build_cohort(data_dir, pgs$data, lifestyle, covariates)
  data <- cohort$data
  message("Common cohort: ", nrow(data), " participants, ", sum(data$T2DM_event), " events")

  # Panel C provides the reduced model for each of the five corresponding Panel B tests.
  model1_terms <- c("PGS_1y5m", lifestyle$Variable, covariates)
  model_terms <- list(M1 = model1_terms, M2 = c(model1_terms, "PGS_adult"))
  model_output <- interaction_output <- stratum_output <- list()
  for (model in names(model_terms)) {
    main_id <- paste0(model, "_main")
    main_fit <- fit_cox(data, model_terms[[model]], main_id)
    model_output[[main_id]] <- summarize_fit(main_fit, data.table(
      Model_ID = main_id, Model = model, Interaction_lifestyle = "None"
    ))

    for (i in seq_len(nrow(lifestyle))) {
      variable <- lifestyle$Variable[i]
      model_id <- paste(model, variable, sep = "_")
      interaction <- paste0("PGS_1y5m:", variable)
      fit <- fit_cox(data, c(model_terms[[model]], interaction), model_id)
      term <- paste0(interaction, "Unfavorable")
      if (!identical(grep(":", names(coef(fit)), value = TRUE), term) ||
          length(coef(fit)) != length(coef(main_fit)) + 1L) {
        stop("Expected one child-PGS interaction term in ", model_id, call. = FALSE)
      }

      id <- data.table(Model_ID = model_id, Model = model, Interaction_lifestyle = lifestyle$Lifestyle[i])
      model_output[[model_id]] <- summarize_fit(fit, id)
      lr <- 2 * as.numeric(logLik(fit) - logLik(main_fit))
      if (lr < -1e-7) stop("Negative likelihood gain in ", model_id, call. = FALSE)
      lr <- max(0, lr)
      interaction_output[[model_id]] <- cbind(
        id, data.table(Variable = variable, N = fit$n, Events = fit$nevent),
        hazard_ratio(fit, term),
        data.table(LR_chisq = lr, df = 1L, P_int = pchisq(lr, df = 1L, lower.tail = FALSE))
      )

      favorable <- data[[variable]] == "Favorable"
      stratum_output[[model_id]] <- cbind(id, data.table(Variable = variable), rbind(
        cbind(
          data.table(Group = "Favorable", N = sum(favorable), Events = sum(data$T2DM_event[favorable])),
          hazard_ratio(fit, "PGS_1y5m")
        ),
        cbind(
          data.table(Group = "Unfavorable", N = sum(!favorable), Events = sum(data$T2DM_event[!favorable])),
          hazard_ratio(fit, c("PGS_1y5m", term))
        )
      ))
      message("Completed ", model_id)
    }
  }

  coefficients <- rbindlist(lapply(model_output, "[[", "coefficients"))
  model_fit <- rbindlist(lapply(model_output, "[[", "statistics"))
  interactions <- rbindlist(interaction_output)
  interactions[, FDR_BH5 := p.adjust(P_int, method = "BH"), by = Model]
  strata <- rbindlist(stratum_output)
  stopifnot(nrow(model_fit) == 12L, nrow(interactions) == 10L, nrow(strata) == 20L)

  panel_b <- dcast(
    interactions, Interaction_lifestyle + N + Events ~ Model,
    value.var = c("HR", "Lower95", "Upper95", "P_int", "FDR_BH5")
  )[match(lifestyle$Lifestyle, Interaction_lifestyle)]

  exposure_terms <- c("PGS_1y5m", paste0(lifestyle$Variable, "Unfavorable"), "PGS_adult")
  exposure_names <- c("1.5-year BMI PGS", lifestyle$Lifestyle, "Adult BMI PGS")
  main_results <- coefficients[Interaction_lifestyle == "None" & Term %in% exposure_terms]
  main_results[, Exposure := exposure_names[match(Term, exposure_terms)]]
  main_results[, Contrast := fifelse(Term %in% c("PGS_1y5m", "PGS_adult"), "Per SD", "Unfavorable vs favorable")]
  panel_c <- dcast(
    main_results, Exposure + Contrast ~ Model, value.var = c("HR", "Lower95", "Upper95", "P_Wald")
  )[match(exposure_names, Exposure)]

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  outputs <- list(
    panel_B_interactions = panel_b, panel_C_main_associations = panel_c, all_coefficients = coefficients,
    model_fit = model_fit, PGS_by_lifestyle = strata, sample_flow = cohort$flow,
    original_PGS_QC = pgs$qc, lifestyle_coding = lifestyle
  )
  for (name in names(outputs)) fwrite(outputs[[name]], file.path(output_dir, paste0(name, ".csv")), na = "")
  writeLines(c(
    "Cox model summaries for 1.5-year BMI PGS and incident T2DM",
    paste("Common cohort:", nrow(data), "participants and", sum(data$T2DM_event), "events."),
    "PGS terms use the as-supplied PRS_Z values. Follow-up is the supplied positive number of days / 365.25.",
    "Reference groups are favorable lifestyle, male, Axiom, and the remainder education group.",
    "Interaction HR is the unfavorable-group PGS HR divided by the favorable-group PGS HR.",
    "Interaction P values use a 1-df likelihood-ratio test. BH adjustment uses five tests per model.",
    "In the CSVs, a zero in a P-value column indicates numerical underflow.",
    "", unlist(lapply(model_output, "[[", "text"), use.names = FALSE), capture.output(sessionInfo())
  ), file.path(output_dir, "cox_model_summaries.txt"))
  message("Results saved in ", normalizePath(output_dir))
  invisible(outputs)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  project_dir <- if (length(args)) args[1] else dirname(dirname(normalizePath(script)))
  if (length(args) >= 2L) {
    run_t2dm_lifestyle_cox(project_dir, args[2])
  } else {
    run_t2dm_lifestyle_cox(project_dir)
  }
}
