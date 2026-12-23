#!/usr/bin/env Rscript
#
# Integrated Stage 7 NSAID outcome model analysis CLI.
#
# Runs the primary on-treatment analysis (direct DAG-adjusted and crude Cox
# models, PS-stratified and optional 1:4 PS-matched models, and both primary
# negative-control empirical calibrations), the day-46 GP discharge coding-lag
# landmark sensitivity analysis, and the 365-day ITT reference analysis.
#
# Run from the project root:
#   Rscript scripts/fit-nsaid-outcome-models.R [db_path] \
#     [--out-csv <path>] [--out-nco-csv <path>] \
#     [--out-summary-json <path>] [--out-coefficients-csv <path>]

.cli_usage_text <- function() {
  paste0(
    "Usage: Rscript scripts/fit-nsaid-outcome-models.R [db_path] ",
    "[--out-csv <path>] [--out-nco-csv <path>] ",
    "[--out-summary-json <path>] [--out-coefficients-csv <path>]"
  )
}

.cli_abort <- function(format, ...) {
  stop(sprintf(format, ...), call. = FALSE)
}

.cli_default_db_path <- function() {
  "simulation-output/gp-50000-20261217-v2/omopsim.duckdb"
}

.cli_required_analysis_functions <- function() {
  c(
    "build_review_causal_graph",
    "with_nsaid_study_population",
    "fit_nsaid_outcome_models",
    "create_nsaid_proxy_covariate_settings",
    "fit_nsaid_ps_proxy_models",
    "run_nsaid_negative_control_calibration"
  )
}

.cli_verify_analysis_env <- function(analysis_env) {
  if (!is.environment(analysis_env)) {
    .cli_abort("analysis_env must be an environment.")
  }
  required <- .cli_required_analysis_functions()
  missing <- required[
    !vapply(
      required,
      function(function_name) {
        exists(
          x = function_name,
          envir = analysis_env,
          inherits = TRUE,
          mode = "function"
        )
      },
      logical(1)
    )
  ]
  if (length(missing) > 0L) {
    .cli_abort(
      "Analysis environment is missing required function(s): %s.",
      paste(missing, collapse = ", ")
    )
  }
  invisible(TRUE)
}

.cli_load_analysis_env <- function() {
  source_paths <- c(
    "scripts/generate_simulated_cohorts.R",
    "scripts/review-causal-graph-generation.R",
    "R/dag_baseline_covariates.R",
    "R/nsaid_study_population.R",
    "R/nsaid_outcome_models.R",
    "R/nsaid_ps_proxies.R",
    "R/nsaid_negative_controls.R"
  )
  for (path in source_paths) {
    if (!file.exists(path) || dir.exists(path)) {
      .cli_abort("Required analysis source file is missing: %s.", path)
    }
    if (file.access(path, mode = 4L) != 0L) {
      .cli_abort("Required analysis source file is not readable: %s.", path)
    }
  }
  analysis_env <- new.env(parent = globalenv())
  for (path in source_paths) {
    source_error <- tryCatch(
      {
        source(file = path, local = analysis_env)
        NULL
      },
      error = function(error) error
    )
    if (inherits(source_error, "error")) {
      .cli_abort(
        "Failed to source analysis module %s: %s",
        path,
        conditionMessage(source_error)
      )
    }
  }
  .cli_verify_analysis_env(analysis_env)
  analysis_env
}

.cli_sha256_file <- function(path) {
  connection <- file(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  paste0(as.character(openssl::sha256(connection)))
}

.cli_collect_provenance <- function(db_path) {
  base_spec_path <- "graph/omopsim-spec.json"
  base_spec_exists <- file.exists(base_spec_path) &&
    !dir.exists(base_spec_path)
  base_spec_sha256 <- if (isTRUE(base_spec_exists)) {
    .cli_sha256_file(base_spec_path)
  } else {
    NA_character_
  }

  db_directory <- dirname(db_path)
  effective_spec_path <- file.path(
    db_directory,
    "effective-omopsim-spec.json"
  )
  effective_spec_exists <- file.exists(effective_spec_path) &&
    !dir.exists(effective_spec_path)
  effective_spec_sha256 <- if (isTRUE(effective_spec_exists)) {
    .cli_sha256_file(effective_spec_path)
  } else {
    NA_character_
  }
  effective_spec_seed <- NA_integer_
  effective_spec_n <- NA_integer_
  effective_spec_dgp_version <- NA_integer_
  effective_spec_cdm_version <- NA_character_
  if (isTRUE(effective_spec_exists)) {
    parsed_spec <- tryCatch(
      jsonlite::fromJSON(
        txt = effective_spec_path,
        simplifyVector = FALSE
      ),
      error = function(error) NULL
    )
    if (is.list(parsed_spec)) {
      seed_value <- parsed_spec[["seed"]]
      if (is.numeric(seed_value) && length(seed_value) == 1L &&
          !is.na(seed_value) && is.finite(seed_value) &&
          seed_value == floor(seed_value) &&
          abs(seed_value) <= .Machine$integer.max) {
        effective_spec_seed <- as.integer(seed_value)
      }
      population <- parsed_spec[["population"]]
      population_n <- if (is.list(population)) {
        population[["n"]]
      } else {
        NULL
      }
      if (is.numeric(population_n) && length(population_n) == 1L &&
          !is.na(population_n) && is.finite(population_n) &&
          population_n == floor(population_n) &&
          population_n >= 0 &&
          population_n <= .Machine$integer.max) {
        effective_spec_n <- as.integer(population_n)
      }
      dgp_version <- parsed_spec[["dgp_version"]]
      if (is.numeric(dgp_version) && length(dgp_version) == 1L &&
          !is.na(dgp_version) && is.finite(dgp_version) &&
          dgp_version == floor(dgp_version) &&
          abs(dgp_version) <= .Machine$integer.max) {
        effective_spec_dgp_version <- as.integer(dgp_version)
      }
      cdm_version <- parsed_spec[["cdm_version"]]
      if (!is.null(cdm_version) && length(cdm_version) == 1L &&
          !is.na(cdm_version)) {
        effective_spec_cdm_version <- as.character(cdm_version)
      }
    }
  }

  cohort_summary_path <- file.path(db_directory, "cohort_summary.csv")
  cohort_summary_exists <- file.exists(cohort_summary_path) &&
    !dir.exists(cohort_summary_path)
  cohort_summary_sha256 <- if (isTRUE(cohort_summary_exists)) {
    .cli_sha256_file(cohort_summary_path)
  } else {
    NA_character_
  }

  git_head <- tryCatch(
    {
      git_output <- suppressWarnings(
        system2(
          command = "git",
          args = c("rev-parse", "HEAD"),
          stdout = TRUE,
          stderr = FALSE
        )
      )
      git_status <- attr(git_output, "status")
      if ((!is.null(git_status) && !identical(git_status, 0L)) ||
          length(git_output) < 1L ||
          is.na(git_output[[1L]]) ||
          !nzchar(trimws(git_output[[1L]]))) {
        NA_character_
      } else {
        trimws(git_output[[1L]])
      }
    },
    error = function(error) NA_character_
  )
  git_dirty <- tryCatch(
    {
      status_output <- suppressWarnings(
        system2(
          command = "git",
          args = c("status", "--porcelain=v1"),
          stdout = TRUE,
          stderr = FALSE
        )
      )
      status_code <- attr(status_output, "status")
      if (!is.null(status_code) && !identical(status_code, 0L)) {
        NA
      } else {
        any(nzchar(trimws(status_output)))
      }
    },
    error = function(error) NA
  )
  cli_script_path <- "scripts/fit-nsaid-outcome-models.R"
  cli_script_exists <- file.exists(cli_script_path) &&
    !dir.exists(cli_script_path)
  cli_script_sha256 <- if (isTRUE(cli_script_exists)) {
    .cli_sha256_file(cli_script_path)
  } else {
    NA_character_
  }

  list(
    db_path = db_path,
    db_sha256 = .cli_sha256_file(db_path),
    base_spec_path = base_spec_path,
    base_spec_sha256 = base_spec_sha256,
    effective_spec_path = if (isTRUE(effective_spec_exists)) {
      effective_spec_path
    } else {
      NA_character_
    },
    effective_spec_sha256 = effective_spec_sha256,
    effective_spec_seed = effective_spec_seed,
    effective_spec_n = effective_spec_n,
    effective_spec_dgp_version = effective_spec_dgp_version,
    effective_spec_cdm_version = effective_spec_cdm_version,
    cohort_summary_path = if (isTRUE(cohort_summary_exists)) {
      cohort_summary_path
    } else {
      NA_character_
    },
    cohort_summary_sha256 = cohort_summary_sha256,
    git_head = git_head,
    git_dirty = git_dirty,
    cli_script_path = if (isTRUE(cli_script_exists)) {
      cli_script_path
    } else {
      NA_character_
    },
    cli_script_sha256 = cli_script_sha256,
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    generated_at_utc = format(
      Sys.time(),
      format = "%Y-%m-%dT%H:%M:%SZ",
      tz = "UTC"
    )
  )
}

.cli_is_integrity_error <- function(message) {
  if (!is.character(message) || length(message) != 1L ||
      is.na(message) || !nzchar(message)) {
    return(TRUE)
  }
  patterns <- c(
    "forbidden",
    "instrument",
    "z[- ]?bias",
    "exposure covariate",
    "care[- ]?site",
    "provider",
    "\\bdisagrees\\b",
    "rescaled Cyclops coefficient",
    "cutoff check",
    "profile CI nuisance",
    "nuisance",
    "not stationary under the exact Breslow score",
    "Cyclops fit observed Fisher information",
    "reference verification",
    "outcomeModelLogLikelihood must be one finite numeric value",
    "outcomeModelStratified must be",
    "outcomeModelUseCovariates must be",
    "outcomeModelType must be",
    "outcomeModelTreatmentVarId",
    "must be a CohortMethod OutcomeModel object",
    "parity",
    "andromeda",
    "duckdb",
    "database",
    "connection",
    "\\bsql\\b",
    "parquet",
    "staging",
    "cleanup",
    "ephemeral",
    "cohort_method_data must be a live",
    "study must be",
    "missing required",
    "unexpected result structure",
    "private study database",
    "collect",
    "extract"
  )
  any(vapply(
    patterns,
    function(pattern) {
      grepl(pattern, message, ignore.case = TRUE, perl = TRUE)
    },
    logical(1)
  ))
}

.cli_is_direct_unestimability_error <- function(message) {
  if (!is.character(message) || length(message) != 1L ||
      is.na(message) || !nzchar(message)) {
    return(FALSE)
  }
  if (.cli_is_integrity_error(message)) {
    return(FALSE)
  }
  patterns <- c(
    paste0(
      "has no subjects at risk; the Cox model is unestimable\\."
    ),
    paste0(
      "has no recorded GI bleeding events; the Cox model is unestimable\\."
    ),
    paste0(
      "has no variation in the population; the age adjustment term is ",
      "degenerate and unestimable\\."
    ),
    paste0(
      "has no variation in the population \\(constant level [01]\\); the ",
      "adjustment term is degenerate and unestimable\\."
    ),
    paste0(
      "has no recorded GI bleeding events in level [01]; the adjustment ",
      "term is unestimable \\(monotone likelihood / separation\\)\\."
    ),
    paste0(
      "Adjustment design matrix .* is not full rank .*; planned ",
      "adjustment terms .* are collinear or degenerate\\."
    ),
    paste0(
      "^(Adjusted|Crude) Cox model event risk-set information ",
      "\\(beta = 0\\) (is non-finite; the Cox model term\\(s\\) ",
      "\\[.*\\] are unidentifiable in the event risk sets|",
      "has non-finite eigenvalues; the Cox model term\\(s\\) ",
      "\\[.*\\] are unidentifiable in the event risk sets|",
      "is not positive definite / is ill-conditioned in the event ",
      "risk sets)"
    ),
    paste0(
      "^(Adjusted|Crude) Cox model failed independent Breslow ",
      "finite-MLE validation.*",
      "(risk-set separation / monotone likelihood / non-convergence / ",
      "singular information|non-finite or missing coefficients from ",
      "non-convergence or risk-set separation / monotone likelihood|",
      "non-finite or singular coefficient variance matrix ",
      "\\(non-convergence or singular information\\))"
    ),
    paste0(
      "^(Adjusted|Crude) Cox model independent Breslow reference ",
      "produced a non-finite log-likelihood\\."
    ),
    paste0(
      "^(Adjusted|Crude) Cox model failed independent Breslow ",
      "stationarity check: .*; the fit is unidentifiable or has no ",
      "finite maximum\\."
    )
  )
  any(vapply(
    patterns,
    function(pattern) {
      grepl(pattern, message, ignore.case = TRUE, perl = TRUE)
    },
    logical(1)
  ))
}

.cli_is_ps_unestimability_error <- function(message) {
  if (!is.character(message) || length(message) != 1L ||
      is.na(message) || !nzchar(message)) {
    return(FALSE)
  }
  if (.cli_is_integrity_error(message)) {
    return(FALSE)
  }
  patterns <- c(
    paste0(
      "has no subjects at risk; the propensity-score and Cox models are ",
      "unestimable\\."
    ),
    paste0(
      "has no recorded GI bleeding events; the propensity-score and Cox ",
      "models are unestimable\\."
    ),
    paste0(
      "Propensity-score fit did not succeed: attr\\(ps, 'metaData'\\)",
      "\\$psError is .*, expected 'OK'\\."
    ),
    paste0(
      "Propensity-score stratification collapsed to [0-9]+ stratum; at ",
      "least 2 strata are required"
    ),
    paste0(
      "^PS-stratified stratified Cox reference has no informative ",
      "stratum containing both treatment arms and at least one event; ",
      "the model is unestimable\\."
    ),
    paste0(
      "^PS-stratified stratified Cox reference survival::coxph\\(\\) ",
      "failed or emitted warning\\(s\\) \\(separation / monotone ",
      "likelihood / non-convergence / singular information\\)"
    ),
    paste0(
      "^PS-stratified stratified Cox reference survival::coxph\\(\\) ",
      "produced a non-finite log-likelihood\\.$"
    ),
    paste0(
      "^PS-stratified stratified Cox reference did not produce one ",
      "finite numeric treatment coefficient named 'treatment'\\."
    ),
    paste0(
      "^PS-stratified stratified Cox reference observed Fisher ",
      "information .* must be finite and strictly greater than 1e-6 ",
      "\\(separation / singular information\\)\\."
    ),
    paste0(
      "^PS-stratified stratified Cox reference independent Breslow ",
      "evaluation produced non-finite log-likelihood, score, or ",
      "observed Fisher information\\."
    ),
    paste0(
      "^PS-stratified stratified Cox reference failed independent ",
      "Breslow stationarity check: "
    ),
    paste0(
      "^Propensity-score fitting \\(CohortMethod::createPs\\) ",
      "failed: POOR_BLR_STEP$"
    )
  )
  any(vapply(
    patterns,
    function(pattern) {
      grepl(pattern, message, ignore.case = TRUE, perl = TRUE)
    },
    logical(1)
  ))
}

.cli_is_matched_verification_statistical <- function(reason) {
  if (!is.character(reason) || length(reason) != 1L ||
      is.na(reason) || !nzchar(trimws(reason))) {
    return(FALSE)
  }
  prefix <- "matched_verification_failed: "
  if (!startsWith(reason, prefix)) {
    return(FALSE)
  }
  inner <- substring(reason, nchar(prefix) + 1L)
  if (!nzchar(trimws(inner)) || .cli_is_integrity_error(inner)) {
    return(FALSE)
  }
  patterns <- c(
    paste0(
      "^PS-matched stratified Cox reference has no informative ",
      "stratum containing both treatment arms and at least one event; ",
      "the model is unestimable\\."
    ),
    paste0(
      "^PS-matched stratified Cox reference survival::coxph\\(\\) ",
      "failed or emitted warning\\(s\\) \\(separation / monotone ",
      "likelihood / non-convergence / singular information\\)"
    ),
    paste0(
      "^PS-matched stratified Cox reference survival::coxph\\(\\) ",
      "produced a non-finite log-likelihood\\.$"
    ),
    paste0(
      "^PS-matched stratified Cox reference did not produce one ",
      "finite numeric treatment coefficient named 'treatment'\\."
    ),
    paste0(
      "^PS-matched stratified Cox reference observed Fisher ",
      "information .* must be finite and strictly greater than 1e-6 ",
      "\\(separation / singular information\\)\\."
    ),
    paste0(
      "^PS-matched stratified Cox reference independent Breslow ",
      "evaluation produced non-finite log-likelihood, score, or ",
      "observed Fisher information\\."
    ),
    paste0(
      "^PS-matched stratified Cox reference failed independent ",
      "Breslow stationarity check: "
    ),
    "^PS-matched Cox model did not return status 'OK'; status was .*",
    paste0(
      "^PS-matched Cox model log-scale 95% ",
      "(profile-likelihood CI|confidence interval) "
    ),
    paste0(
      "^PS-matched Cox model hazard ratio and 95% ",
      "(profile-likelihood CI|confidence limits) must be finite, ",
      "strictly positive, and ordered"
    ),
    paste0(
      "^PS-matched Cox model outcomeModelTreatmentEstimate\\$logRr ",
      "must be one finite numeric value; observed (NaN|Inf|-Inf)\\.$"
    ),
    paste0(
      "^PS-matched Cox model outcomeModelTreatmentEstimate\\$seLogRr ",
      "must be finite and positive; observed 0\\.$"
    )
  )
  any(vapply(
    patterns,
    function(pattern) {
      grepl(pattern, inner, ignore.case = TRUE, perl = TRUE)
    },
    logical(1)
  ))
}

.cli_is_genuine_matched_unestimable_reason <- function(reason) {
  if (!is.character(reason) || length(reason) != 1L ||
      is.na(reason) || !nzchar(trimws(reason))) {
    return(FALSE)
  }
  if (.cli_is_integrity_error(reason)) {
    return(FALSE)
  }
  if (startsWith(reason, "matched_verification_failed: ")) {
    return(.cli_is_matched_verification_statistical(reason))
  }
  exact_reasons <- c(
    "no_matched_subjects",
    "single_arm_after_matching",
    "zero_events_in_matched_arm",
    "no_informative_matched_strata"
  )
  reason_prefixes <- c(
    "matchOnPs_failed:",
    "matched_population_invalid:",
    "matched_balance_failed:",
    "matched_outcome_model_failed:"
  )
  reason %in% exact_reasons ||
    any(startsWith(reason, reason_prefixes))
}

.cli_validate_ps_nonfatal_unestimable <- function(
    estimates, matched_diagnostics) {
  if (!is.data.frame(estimates) ||
      !all(c("model", "status", "status_reason") %in% names(estimates)) ||
      nrow(estimates) < 1L) {
    .cli_abort(
      "PS estimates are malformed: expected estimate rows with model, status, and status_reason."
    )
  }
  if (!is.list(matched_diagnostics) || length(matched_diagnostics) == 0L) {
    .cli_abort(
      "PS-matched diagnostics must be a nonempty list for every PS result."
    )
  }
  extract_reason <- function(value, label) {
    if (is.factor(value)) {
      value <- as.character(value)
    }
    if (is.null(value) || length(value) == 0L) {
      return(list(present = FALSE, text = NA_character_, malformed = FALSE))
    }
    if (length(value) != 1L) {
      return(list(present = TRUE, text = NA_character_, malformed = TRUE))
    }
    first <- value[[1L]]
    if (is.null(first) || is.na(first)) {
      return(list(present = FALSE, text = NA_character_, malformed = FALSE))
    }
    if (!is.character(first)) {
      return(list(present = TRUE, text = as.character(first), malformed = TRUE))
    }
    if (!nzchar(trimws(first))) {
      return(list(present = FALSE, text = NA_character_, malformed = FALSE))
    }
    list(present = TRUE, text = first, malformed = FALSE)
  }
  extract_status <- function(value, label) {
    if (is.factor(value)) {
      value <- as.character(value)
    }
    if (is.null(value) || length(value) != 1L || is.na(value) ||
        !is.character(value) || !nzchar(trimws(value))) {
      .cli_abort(
        "%s status must be one nonmissing nonblank character value.",
        label
      )
    }
    value
  }

  reason_info <- vector("list", nrow(estimates))
  for (index in seq_len(nrow(estimates))) {
    model <- as.character(estimates$model[[index]])
    reason_info[[index]] <- extract_reason(
      estimates$status_reason[[index]],
      sprintf("PS estimate row %s status_reason", model)
    )
    if (isTRUE(reason_info[[index]]$malformed)) {
      .cli_abort(
        "PS estimate row %s status_reason must be one nonmissing character value.",
        model
      )
    }
    if (isTRUE(reason_info[[index]]$present) &&
        .cli_is_integrity_error(reason_info[[index]]$text)) {
      status_value <- estimates$status[[index]]
      status_label <- if (is.null(status_value) ||
          length(status_value) != 1L || is.na(status_value)) {
        "NA"
      } else {
        as.character(status_value)
      }
      .cli_abort(
        paste0(
          "PS estimate row %s reports an integrity or ",
          "reference-verification failure that must not be swallowed ",
          "(claimed status %s): %s"
        ),
        model,
        status_label,
        reason_info[[index]]$text
      )
    }
  }
  diagnostic_reason_info <- extract_reason(
    matched_diagnostics$reason,
    "PS-matched diagnostics reason"
  )
  if (isTRUE(diagnostic_reason_info$malformed)) {
    .cli_abort(
      "PS-matched diagnostics reason must be one nonmissing character value."
    )
  }
  if (isTRUE(diagnostic_reason_info$present) &&
      .cli_is_integrity_error(diagnostic_reason_info$text)) {
    .cli_abort(
      paste0(
        "PS-matched diagnostics report an integrity or ",
        "reference-verification failure that must not be swallowed ",
        "(claimed status %s): %s"
      ),
      if (is.null(matched_diagnostics$status) ||
          length(matched_diagnostics$status) != 1L ||
          is.na(matched_diagnostics$status)) {
        "NA"
      } else {
        as.character(matched_diagnostics$status)
      },
      diagnostic_reason_info$text
    )
  }

  for (index in seq_len(nrow(estimates))) {
    model <- as.character(estimates$model[[index]])
    if (!(model %in% c("PS-stratified", "PS-matched"))) {
      .cli_abort(
        "PS estimate row has unexpected model label '%s'.",
        model
      )
    }
    status <- extract_status(
      estimates$status[[index]],
      sprintf("PS estimate row %s", model)
    )
    if (!(status %in% c("OK", "UNESTIMABLE"))) {
      .cli_abort(
        "PS estimate row %s has unexpected status '%s'.",
        model,
        status
      )
    }
    present <- isTRUE(reason_info[[index]]$present)
    if (identical(status, "OK")) {
      if (present) {
        .cli_abort(
          paste0(
            "PS estimate row %s with status 'OK' must not carry a ",
            "status_reason: %s"
          ),
          model,
          reason_info[[index]]$text
        )
      }
      next
    }
    if (!present) {
      .cli_abort(
        "Non-OK PS estimate row %s must provide a status_reason.",
        model
      )
    }
    if (identical(model, "PS-matched") &&
        !.cli_is_genuine_matched_unestimable_reason(
          reason_info[[index]]$text
        )) {
      .cli_abort(
        paste0(
          "PS-matched UNESTIMABLE reason could not be verified as ",
          "genuine statistical matching unestimability: %s"
        ),
        reason_info[[index]]$text
      )
    }
  }

  diagnostic_status <- extract_status(
    matched_diagnostics$status,
    "PS-matched diagnostics"
  )
  if (!(diagnostic_status %in%
      c("OK", "UNESTIMABLE", "NOT_REQUESTED"))) {
    .cli_abort(
      "PS-matched diagnostics has unexpected status '%s'.",
      diagnostic_status
    )
  }
  diagnostic_present <- isTRUE(diagnostic_reason_info$present)
  diagnostic_reason <- diagnostic_reason_info$text
  if (identical(diagnostic_status, "OK")) {
    if (diagnostic_present) {
      .cli_abort(
        paste0(
          "PS-matched diagnostics with status 'OK' must not provide a ",
          "reason: %s"
        ),
        diagnostic_reason
      )
    }
  } else if (identical(diagnostic_status, "NOT_REQUESTED")) {
    if (diagnostic_present &&
        !identical(diagnostic_reason, "include_matched = FALSE")) {
      .cli_abort(
        paste0(
          "PS-matched diagnostics with status 'NOT_REQUESTED' must ",
          "report reason 'include_matched = FALSE'; observed: %s"
        ),
        diagnostic_reason
      )
    }
  } else {
    if (!diagnostic_present) {
      .cli_abort(
        paste0(
          "PS-matched diagnostics with status 'UNESTIMABLE' must ",
          "provide a reason."
        )
      )
    }
    if (!.cli_is_genuine_matched_unestimable_reason(diagnostic_reason)) {
      .cli_abort(
        paste0(
          "PS-matched diagnostics reason could not be verified as ",
          "genuine statistical matching unestimability: %s"
        ),
        diagnostic_reason
      )
    }
  }

  matched_rows <- which(as.character(estimates$model) == "PS-matched")
  if (length(matched_rows) > 1L) {
    .cli_abort(
      "PS estimates contain multiple PS-matched rows."
    )
  }
  if (length(matched_rows) == 1L) {
    matched_status <- as.character(estimates$status[[matched_rows[[1L]]]])
    matched_reason <- reason_info[[matched_rows[[1L]]]]$text
    if (identical(diagnostic_status, "NOT_REQUESTED")) {
      .cli_abort(
        paste0(
          "PS-matched estimate row is present but matched_diagnostics ",
          "status is 'NOT_REQUESTED'."
        )
      )
    }
    if (!identical(matched_status, diagnostic_status)) {
      .cli_abort(
        paste0(
          "PS-matched estimate status '%s' contradicts ",
          "matched_diagnostics status '%s'."
        ),
        matched_status,
        diagnostic_status
      )
    }
    if (identical(matched_status, "UNESTIMABLE") &&
        !identical(matched_reason, diagnostic_reason)) {
      .cli_abort(
        paste0(
          "PS-matched UNESTIMABLE estimate status_reason contradicts ",
          "matched_diagnostics reason."
        )
      )
    }
  } else if (!identical(diagnostic_status, "NOT_REQUESTED")) {
    .cli_abort(
      paste0(
        "matched_diagnostics status '%s' contradicts absence of a ",
        "PS-matched estimate row."
      ),
      diagnostic_status
    )
  }
  invisible(TRUE)
}

.cli_arm_counts <- function(arm_summary) {
  if (!is.data.frame(arm_summary) ||
      !all(c(
        "cohort_definition_id", "n_at_risk", "n_events"
      ) %in% names(arm_summary))) {
    .cli_abort("study$arm_summary must be a data.frame with arm counts.")
  }
  ids <- as.integer(arm_summary$cohort_definition_id)
  celecoxib_index <- match(1L, ids)
  comparator_index <- match(2L, ids)
  list(
    celecoxib_n = if (is.na(celecoxib_index)) {
      NA_integer_
    } else {
      as.integer(arm_summary$n_at_risk[[celecoxib_index]])
    },
    celecoxib_events = if (is.na(celecoxib_index)) {
      NA_integer_
    } else {
      as.integer(arm_summary$n_events[[celecoxib_index]])
    },
    comparator_n = if (is.na(comparator_index)) {
      NA_integer_
    } else {
      as.integer(arm_summary$n_at_risk[[comparator_index]])
    },
    comparator_events = if (is.na(comparator_index)) {
      NA_integer_
    } else {
      as.integer(arm_summary$n_events[[comparator_index]])
    }
  )
}

.cli_direct_estimate_row <- function(
    model,
    status,
    status_reason,
    follow_up_mode,
    risk_window_start,
    hazard_ratio = NA_real_,
    ci_95_lower = NA_real_,
    ci_95_upper = NA_real_,
    log_hr = NA_real_,
    se_log_hr = NA_real_,
    celecoxib_n = NA_integer_,
    celecoxib_events = NA_integer_,
    comparator_n = NA_integer_,
    comparator_events = NA_integer_) {
  data.frame(
    model = as.character(model),
    status = as.character(status),
    status_reason = as.character(status_reason),
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    hazard_ratio = as.double(hazard_ratio),
    ci_95_lower = as.double(ci_95_lower),
    ci_95_upper = as.double(ci_95_upper),
    log_hr = as.double(log_hr),
    se_log_hr = as.double(se_log_hr),
    celecoxib_n = as.integer(celecoxib_n),
    celecoxib_events = as.integer(celecoxib_events),
    comparator_n = as.integer(comparator_n),
    comparator_events = as.integer(comparator_events),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_normalize_direct_estimates <- function(estimates) {
  required <- c(
    "model", "follow_up_mode", "risk_window_start", "hazard_ratio",
    "ci_95_lower", "ci_95_upper", "log_hr", "se_log_hr",
    "celecoxib_n", "celecoxib_events", "comparator_n",
    "comparator_events"
  )
  missing_columns <- setdiff(required, names(estimates))
  if (!is.data.frame(estimates) || length(missing_columns) > 0L) {
    .cli_abort(
      paste0(
        "fit_nsaid_outcome_models() estimates are malformed; missing ",
        "column(s): %s."
      ),
      paste(missing_columns, collapse = ", ")
    )
  }
  data.frame(
    model = as.character(estimates$model),
    status = rep("OK", nrow(estimates)),
    status_reason = rep(NA_character_, nrow(estimates)),
    follow_up_mode = as.character(estimates$follow_up_mode),
    risk_window_start = as.integer(estimates$risk_window_start),
    hazard_ratio = as.double(estimates$hazard_ratio),
    ci_95_lower = as.double(estimates$ci_95_lower),
    ci_95_upper = as.double(estimates$ci_95_upper),
    log_hr = as.double(estimates$log_hr),
    se_log_hr = as.double(estimates$se_log_hr),
    celecoxib_n = as.integer(estimates$celecoxib_n),
    celecoxib_events = as.integer(estimates$celecoxib_events),
    comparator_n = as.integer(estimates$comparator_n),
    comparator_events = as.integer(estimates$comparator_events),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_build_unestimable_direct_estimates <- function(study, reason) {
  follow_up_mode <- if (!is.null(study$follow_up_mode)) {
    as.character(study$follow_up_mode[[1L]])
  } else {
    NA_character_
  }
  risk_window_start <- if (!is.null(study$risk_window_start)) {
    as.integer(study$risk_window_start[[1L]])
  } else {
    NA_integer_
  }
  counts <- .cli_arm_counts(study$arm_summary)
  rows <- lapply(
    c("Adjusted", "Crude"),
    function(model) {
      .cli_direct_estimate_row(
        model = model,
        status = "UNESTIMABLE",
        status_reason = reason,
        follow_up_mode = follow_up_mode,
        risk_window_start = risk_window_start,
        celecoxib_n = counts$celecoxib_n,
        celecoxib_events = counts$celecoxib_events,
        comparator_n = counts$comparator_n,
        comparator_events = counts$comparator_events
      )
    }
  )
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

.cli_empty_coefficients <- function() {
  data.frame(
    analysis = character(), model = character(), outcome = character(),
    term = character(), coefficient = double(), stringsAsFactors = FALSE
  )
}

.cli_coefficient_rows <- function(
    analysis, model, outcome, coefficients, treatment_key = NULL) {
  fail <- function(detail) {
    .cli_abort(
      "Coefficient export: %s/%s: %s",
      paste(analysis, collapse = ","), paste(model, collapse = ","), detail
    )
  }
  scalar <- function(x, blank = FALSE) {
    is.character(x) && length(x) == 1L && !is.na(x) &&
      (blank || nzchar(trimws(x)))
  }
  analyses <- c("primary_on_treatment", "day46_sensitivity", "itt_365_reference")
  models <- c(
    "propensity_score", "crude_cox", "dag_adjusted_cox",
    "ps_stratified_cox", "ps_matched_cox",
    "ps_stratified_calibration", "dag_adjusted_calibration"
  )
  if (!scalar(analysis) || !analysis %in% analyses ||
      !scalar(model) || !model %in% models || !scalar(outcome, TRUE)) {
    fail("invalid analysis, model, or outcome identifier.")
  }
  pooled <- model %in% c(
    "propensity_score", "ps_stratified_calibration",
    "dag_adjusted_calibration"
  )
  if ((pooled && outcome != "") ||
      (!pooled && !(outcome == "gi_bleeding" ||
        grepl("^nco:[0-9]+$", outcome)))) {
    fail("outcome does not match model.")
  }
  terms <- names(coefficients)
  if (!is.numeric(coefficients) || !is.null(dim(coefficients)) ||
      length(coefficients) == 0L || any(!is.finite(coefficients)) ||
      is.null(terms) || anyNA(terms) || any(!nzchar(trimws(terms))) ||
      anyDuplicated(terms)) {
    fail("coefficients must be finite numeric values with unique named terms.")
  }
  if (!is.null(treatment_key)) {
    if (!scalar(treatment_key) || sum(terms == treatment_key) != 1L) {
      fail("treatment key must match exactly one coefficient.")
    }
    terms[terms == treatment_key] <- "treatment"
    if (anyDuplicated(terms)) {
      fail("treatment term collides with another coefficient.")
    }
  }
  if (model == "propensity_score" && !"(Intercept)" %in% terms) {
    fail("propensity score coefficients must include (Intercept).")
  }
  data.frame(
    analysis = analysis, model = model, outcome = outcome, term = terms,
    coefficient = as.double(coefficients), stringsAsFactors = FALSE
  )
}

.cli_call_with_coefficient_recorder <- function(
    fit, args, record_coefficients) {
  if (is.function(record_coefficients)) {
    args$record_coefficients <- record_coefficients
  }
  do.call(fit, args)
}

.cli_run_direct_models <- function(analysis, study, record_coefficients = NULL) {
  fit_error <- NULL
  result <- tryCatch(
    {
      .cli_call_with_coefficient_recorder(
        fit = analysis$fit_nsaid_outcome_models,
        args = list(study = study),
        record_coefficients = record_coefficients
      )
    },
    error = function(error) {
      fit_error <<- error
      NULL
    }
  )
  if (inherits(fit_error, "error")) {
    error_message <- conditionMessage(fit_error)
    if (startsWith(error_message, "Coefficient export:") ||
        !.cli_is_direct_unestimability_error(error_message)) {
      stop(fit_error)
    }
    estimates <- .cli_build_unestimable_direct_estimates(
      study = study,
      reason = error_message
    )
    return(list(
      estimates = estimates,
      diagnostics = list(
        status = "UNESTIMABLE",
        status_reason = error_message
      )
    ))
  }
  if (!is.list(result) || !is.data.frame(result$estimates)) {
    .cli_abort(
      "fit_nsaid_outcome_models() returned an unexpected result structure."
    )
  }
  estimates <- .cli_normalize_direct_estimates(result$estimates)
  non_ok <- estimates$status != "OK"
  list(
    estimates = estimates,
    diagnostics = list(
      status = if (any(non_ok)) "UNESTIMABLE" else "OK",
      status_reason = if (any(non_ok)) {
        estimates$status_reason[which(non_ok)[[1L]]]
      } else {
        NA_character_
      }
    )
  )
}

.cli_ps_estimate_row <- function(
    model,
    status,
    status_reason,
    follow_up_mode,
    risk_window_start,
    hazard_ratio = NA_real_,
    ci_95_lower = NA_real_,
    ci_95_upper = NA_real_,
    log_hr = NA_real_,
    se_log_hr = NA_real_,
    celecoxib_n = NA_integer_,
    celecoxib_events = NA_integer_,
    comparator_n = NA_integer_,
    comparator_events = NA_integer_,
    max_abs_smd_before = NA_real_,
    max_abs_smd_after = NA_real_,
    equipoise_fraction = NA_real_) {
  data.frame(
    model = as.character(model),
    status = as.character(status),
    status_reason = as.character(status_reason),
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    hazard_ratio = as.double(hazard_ratio),
    ci_95_lower = as.double(ci_95_lower),
    ci_95_upper = as.double(ci_95_upper),
    log_hr = as.double(log_hr),
    se_log_hr = as.double(se_log_hr),
    celecoxib_n = as.integer(celecoxib_n),
    celecoxib_events = as.integer(celecoxib_events),
    comparator_n = as.integer(comparator_n),
    comparator_events = as.integer(comparator_events),
    max_abs_smd_before = as.double(max_abs_smd_before),
    max_abs_smd_after = as.double(max_abs_smd_after),
    equipoise_fraction = as.double(equipoise_fraction),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_normalize_ps_estimates <- function(estimates) {
  required <- c(
    "model", "status", "status_reason", "follow_up_mode",
    "risk_window_start", "hazard_ratio", "ci_95_lower", "ci_95_upper",
    "log_hr", "se_log_hr", "celecoxib_n", "celecoxib_events",
    "comparator_n", "comparator_events", "max_abs_smd_before",
    "max_abs_smd_after", "equipoise_fraction"
  )
  missing_columns <- setdiff(required, names(estimates))
  if (!is.data.frame(estimates) || length(missing_columns) > 0L) {
    .cli_abort(
      paste0(
        "fit_nsaid_ps_proxy_models() estimates are malformed; missing ",
        "column(s): %s."
      ),
      paste(missing_columns, collapse = ", ")
    )
  }
  data.frame(
    model = as.character(estimates$model),
    status = as.character(estimates$status),
    status_reason = as.character(estimates$status_reason),
    follow_up_mode = as.character(estimates$follow_up_mode),
    risk_window_start = as.integer(estimates$risk_window_start),
    hazard_ratio = as.double(estimates$hazard_ratio),
    ci_95_lower = as.double(estimates$ci_95_lower),
    ci_95_upper = as.double(estimates$ci_95_upper),
    log_hr = as.double(estimates$log_hr),
    se_log_hr = as.double(estimates$se_log_hr),
    celecoxib_n = as.integer(estimates$celecoxib_n),
    celecoxib_events = as.integer(estimates$celecoxib_events),
    comparator_n = as.integer(estimates$comparator_n),
    comparator_events = as.integer(estimates$comparator_events),
    max_abs_smd_before = as.double(estimates$max_abs_smd_before),
    max_abs_smd_after = as.double(estimates$max_abs_smd_after),
    equipoise_fraction = as.double(estimates$equipoise_fraction),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_build_unestimable_ps_estimates <- function(
    study, reason, include_matched) {
  follow_up_mode <- if (!is.null(study$follow_up_mode)) {
    as.character(study$follow_up_mode[[1L]])
  } else {
    NA_character_
  }
  risk_window_start <- if (!is.null(study$risk_window_start)) {
    as.integer(study$risk_window_start[[1L]])
  } else {
    NA_integer_
  }
  counts <- .cli_arm_counts(study$arm_summary)
  model_names <- if (isTRUE(include_matched)) {
    c("PS-stratified", "PS-matched")
  } else {
    "PS-stratified"
  }
  rows <- lapply(
    model_names,
    function(model) {
      .cli_ps_estimate_row(
        model = model,
        status = "UNESTIMABLE",
        status_reason = reason,
        follow_up_mode = follow_up_mode,
        risk_window_start = risk_window_start,
        celecoxib_n = counts$celecoxib_n,
        celecoxib_events = counts$celecoxib_events,
        comparator_n = counts$comparator_n,
        comparator_events = counts$comparator_events
      )
    }
  )
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

.cli_strip_heavy_diagnostics <- function(diagnostics) {
  if (!is.list(diagnostics)) {
    return(diagnostics)
  }
  diagnostics$matched_population <- NULL
  diagnostics$balance_matched <- NULL
  diagnostics
}

.cli_run_ps_models <- function(
    analysis, study, number_of_strata, include_matched, seed,
    record_coefficients = NULL) {
  fit_error <- NULL
  result <- tryCatch(
    {
      .cli_call_with_coefficient_recorder(
        fit = analysis$fit_nsaid_ps_proxy_models,
        args = list(
          study = study, number_of_strata = number_of_strata,
          include_matched = include_matched, seed = seed
        ),
        record_coefficients = record_coefficients
      )
    },
    error = function(error) {
      fit_error <<- error
      NULL
    }
  )
  if (inherits(fit_error, "error")) {
    error_message <- conditionMessage(fit_error)
    if (startsWith(error_message, "Coefficient export:") ||
        !.cli_is_ps_unestimability_error(error_message)) {
      stop(fit_error)
    }
    follow_up_mode <- if (!is.null(study$follow_up_mode)) {
      as.character(study$follow_up_mode[[1L]])
    } else {
      NA_character_
    }
    risk_window_start <- if (!is.null(study$risk_window_start)) {
      as.integer(study$risk_window_start[[1L]])
    } else {
      NA_integer_
    }
    estimates <- .cli_build_unestimable_ps_estimates(
      study = study,
      reason = error_message,
      include_matched = include_matched
    )
    ps_diagnostics <- list(
      follow_up_mode = follow_up_mode,
      risk_window_start = risk_window_start,
      seed = as.integer(seed),
      ps_auc = NA_real_,
      equipoise_fraction = NA_real_,
      number_of_strata_requested = as.integer(number_of_strata),
      number_of_strata_created = NA_integer_,
      n_covariates_extracted = NA_integer_,
      n_nonzero_ps_coefficients = NA_integer_,
      ps_prior_variance = NA_real_,
      max_abs_smd_before = NA_real_,
      max_abs_smd_after = NA_real_,
      status = "UNESTIMABLE",
      status_reason = error_message
    )
    matched_diagnostics <- list(
      status = if (isTRUE(include_matched)) {
        "UNESTIMABLE"
      } else {
        "NOT_REQUESTED"
      },
      reason = if (isTRUE(include_matched)) {
        error_message
      } else {
        "include_matched = FALSE"
      },
      n_matched_celecoxib = NA_integer_,
      n_matched_comparator = NA_integer_,
      n_events_celecoxib = NA_integer_,
      n_events_comparator = NA_integer_,
      n_matched_strata = NA_integer_,
      max_abs_smd_before = NA_real_,
      max_abs_smd_after = NA_real_,
      raw_outcome_model_status = NA_character_
    )
    return(list(
      estimates = estimates,
      stratum_assignments = NULL,
      ps_diagnostics = ps_diagnostics,
      matched_diagnostics = .cli_strip_heavy_diagnostics(
        matched_diagnostics
      )
    ))
  }
  if (!is.list(result) || !is.data.frame(result$estimates)) {
    .cli_abort(
      "fit_nsaid_ps_proxy_models() returned an unexpected result structure."
    )
  }
  estimates <- .cli_normalize_ps_estimates(result$estimates)
  .cli_validate_ps_nonfatal_unestimable(
    estimates = estimates,
    matched_diagnostics = result$matched_diagnostics
  )
  list(
    estimates = estimates,
    stratum_assignments = result$stratum_assignments,
    ps_diagnostics = result$ps_diagnostics,
    matched_diagnostics = .cli_strip_heavy_diagnostics(
      result$matched_diagnostics
    )
  )
}

.cli_empty_nco_estimates <- function() {
  data.frame(
    outcome_id = integer(0),
    concept_id = integer(0),
    concept_name = character(0),
    status = character(0),
    skip_reason = character(0),
    skip_detail = character(0),
    celecoxib_n = integer(0),
    celecoxib_events = integer(0),
    comparator_n = integer(0),
    comparator_events = integer(0),
    log_hr = double(0),
    se_log_hr = double(0),
    hazard_ratio = double(0),
    ci_95_lower = double(0),
    ci_95_upper = double(0),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_empty_skip_reason_counts <- function() {
  data.frame(
    skip_reason = character(0),
    n = integer(0),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_build_primary_unestimable_calibration <- function(
    method, follow_up_mode, risk_window_start, min_estimable,
    primary_reason) {
  reason <- sprintf(
    "primary estimator is UNESTIMABLE: %s",
    if (is.character(primary_reason) && length(primary_reason) == 1L &&
        !is.na(primary_reason) && nzchar(primary_reason)) {
      primary_reason
    } else {
      "<unknown primary status_reason>"
    }
  )
  calibrated <- data.frame(
    method = as.character(method),
    status = "PRIMARY_UNESTIMABLE",
    status_reason = reason,
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    n_nco_total = NA_integer_,
    n_nco_estimable = NA_integer_,
    n_nco_skipped = NA_integer_,
    min_estimable = as.integer(min_estimable),
    null_mean = NA_real_,
    null_sd = NA_real_,
    uncalibrated_hr = NA_real_,
    uncalibrated_ci_lower = NA_real_,
    uncalibrated_ci_upper = NA_real_,
    uncalibrated_log_hr = NA_real_,
    uncalibrated_se_log_hr = NA_real_,
    uncalibrated_p = NA_real_,
    calibrated_hr = NA_real_,
    calibrated_ci_lower = NA_real_,
    calibrated_ci_upper = NA_real_,
    calibrated_log_hr = NA_real_,
    calibrated_se_log_hr = NA_real_,
    calibrated_p = NA_real_,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  diagnostics <- list(
    method = as.character(method),
    status = "PRIMARY_UNESTIMABLE",
    reason = reason,
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    n_nco_total = NA_integer_,
    n_nco_estimable = NA_integer_,
    n_nco_skipped = NA_integer_,
    min_estimable = as.integer(min_estimable),
    skip_reason_counts = .cli_empty_skip_reason_counts(),
    staged_table_name = NA_character_,
    stratum_input_source = NA_character_,
    n_aligned_subjects = NA_integer_
  )
  list(
    nco_estimates = .cli_empty_nco_estimates(),
    null = NULL,
    error_model = NULL,
    calibrated = calibrated,
    calibration_diagnostics = diagnostics
  )
}

.cli_strip_calibration <- function(calibration) {
  if (!is.list(calibration) ||
      !is.data.frame(calibration$nco_estimates) ||
      !is.data.frame(calibration$calibrated) ||
      nrow(calibration$calibrated) != 1L ||
      !is.list(calibration$calibration_diagnostics)) {
    .cli_abort(
      paste0(
        "run_nsaid_negative_control_calibration() returned an unexpected ",
        "result structure."
      )
    )
  }
  list(
    nco_estimates = calibration$nco_estimates,
    calibrated = calibration$calibrated,
    calibration_diagnostics = calibration$calibration_diagnostics
  )
}

.cli_run_analysis_pass <- function(
    analysis, graph, db_path, proxy_settings, pass_spec,
    number_of_strata, include_matched, seed, min_estimable,
    pass_key, collect_coefficients) {
  run_pass <- function(study) {
    blocks <- list()
    recorder <- NULL
    if (collect_coefficients) {
      recorder <- function(model, outcome, coefficients, treatment_key = NULL) {
        block <- .cli_coefficient_rows(
          analysis = pass_key, model = model, outcome = outcome,
          coefficients = coefficients, treatment_key = treatment_key
        )
        blocks[[length(blocks) + 1L]] <<- block
        invisible(NULL)
      }
    }
    direct <- .cli_run_direct_models(
      analysis = analysis, study = study, record_coefficients = recorder
    )
    ps <- .cli_run_ps_models(
      analysis = analysis,
      study = study,
      number_of_strata = number_of_strata,
      include_matched = include_matched,
      seed = seed,
      record_coefficients = recorder
    )

    calibrations <- NULL
    if (isTRUE(pass_spec$run_calibration)) {
      calibrations <- list()

      ps_primary <- ps$estimates[
        ps$estimates$model == "PS-stratified",
        ,
        drop = FALSE
      ]
      if (nrow(ps_primary) != 1L) {
        .cli_abort(
          paste0(
            "Primary pass PS estimates are missing a single ",
            "'PS-stratified' row."
          )
        )
      }
      if (identical(as.character(ps_primary$status[[1L]]), "OK")) {
        calibration <- .cli_call_with_coefficient_recorder(
          fit = analysis$run_nsaid_negative_control_calibration,
          args = list(
            study = study, primary_estimate = ps_primary,
            method = "ps_stratified",
            stratum_assignments = ps$stratum_assignments,
            stratified_population = NULL, min_estimable = min_estimable
          ),
          record_coefficients = recorder
        )
        calibrations$ps_stratified <- .cli_strip_calibration(calibration)
      } else {
        primary_reason <- as.character(ps_primary$status_reason[[1L]])
        calibrations$ps_stratified <-
          .cli_strip_calibration(
            .cli_build_primary_unestimable_calibration(
              method = "ps_stratified",
              follow_up_mode = study$follow_up_mode,
              risk_window_start = study$risk_window_start,
              min_estimable = min_estimable,
              primary_reason = primary_reason
            )
          )
      }

      adjusted_primary <- direct$estimates[
        direct$estimates$model == "Adjusted",
        ,
        drop = FALSE
      ]
      if (nrow(adjusted_primary) != 1L) {
        .cli_abort(
          paste0(
            "Primary pass direct estimates are missing a single ",
            "'Adjusted' row."
          )
        )
      }
      if (identical(as.character(adjusted_primary$status[[1L]]), "OK")) {
        calibration <- .cli_call_with_coefficient_recorder(
          fit = analysis$run_nsaid_negative_control_calibration,
          args = list(
            study = study, primary_estimate = adjusted_primary,
            method = "dag_adjusted", stratum_assignments = NULL,
            stratified_population = NULL, min_estimable = min_estimable
          ),
          record_coefficients = recorder
        )
        calibrations$dag_adjusted <- .cli_strip_calibration(calibration)
      } else {
        primary_reason <- as.character(adjusted_primary$status_reason[[1L]])
        calibrations$dag_adjusted <-
          .cli_strip_calibration(
            .cli_build_primary_unestimable_calibration(
              method = "dag_adjusted",
              follow_up_mode = study$follow_up_mode,
              risk_window_start = study$risk_window_start,
              min_estimable = min_estimable,
              primary_reason = primary_reason
            )
          )
      }
    }

    result <- list(
      label = pass_spec$label,
      follow_up_mode = as.character(study$follow_up_mode),
      risk_window_start = as.integer(study$risk_window_start),
      arm_summary = study$arm_summary,
      direct_estimates = direct$estimates,
      ps_estimates = ps$estimates,
      ps_diagnostics = ps$ps_diagnostics,
      matched_diagnostics = ps$matched_diagnostics,
      calibrations = calibrations
    )
    if (collect_coefficients) {
      result$coefficients <- if (length(blocks)) {
        do.call(rbind, blocks)
      } else {
        .cli_empty_coefficients()
      }
      rownames(result$coefficients) <- NULL
    }
    result
  }

  analysis$with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    run = run_pass,
    follow_up_mode = pass_spec$follow_up_mode,
    risk_window_start = pass_spec$risk_window_start,
    extra_covariate_settings = proxy_settings
  )
}

parse_fit_outcome_args <- function(args) {
  usage <- .cli_usage_text()
  abort_with_usage <- function(detail) {
    .cli_abort("%s\n%s", usage, detail)
  }
  if (!is.character(args)) {
    abort_with_usage("args must be a character vector.")
  }
  if (anyNA(args)) {
    abort_with_usage("CLI arguments must not contain NA values.")
  }
  if (any(!nzchar(trimws(args)))) {
    abort_with_usage("CLI arguments must not contain blank tokens.")
  }

  flag_names <- c(
    "--out-csv", "--out-nco-csv", "--out-summary-json",
    "--out-coefficients-csv"
  )
  flag_values <- list(
    "--out-csv" = NULL,
    "--out-nco-csv" = NULL,
    "--out-summary-json" = NULL,
    "--out-coefficients-csv" = NULL
  )
  positional <- character(0)
  index <- 1L
  n_tokens <- length(args)
  while (index <= n_tokens) {
    token <- args[[index]]
    matched_flag <- NULL
    inline_value <- NULL
    if (startsWith(token, "--")) {
      for (flag in flag_names) {
        if (identical(token, flag)) {
          matched_flag <- flag
          break
        }
        prefix <- paste0(flag, "=")
        if (startsWith(token, prefix)) {
          matched_flag <- flag
          inline_value <- substring(token, nchar(prefix) + 1L)
          break
        }
      }
      if (is.null(matched_flag)) {
        abort_with_usage(sprintf("Unknown option: %s.", token))
      }
      if (!is.null(flag_values[[matched_flag]])) {
        abort_with_usage(
          sprintf("Option %s may be specified only once.", matched_flag)
        )
      }
      if (!is.null(inline_value)) {
        if (!nzchar(trimws(inline_value))) {
          abort_with_usage(
            sprintf(
              "Option %s requires a nonblank path value.",
              matched_flag
            )
          )
        }
        flag_values[[matched_flag]] <- inline_value
      } else {
        if (index == n_tokens) {
          abort_with_usage(
            sprintf("Option %s requires a path value.", matched_flag)
          )
        }
        next_token <- args[[index + 1L]]
        if (startsWith(next_token, "-")) {
          abort_with_usage(
            sprintf(
              "Option %s requires a path value not starting with '-'.",
              matched_flag
            )
          )
        }
        if (!nzchar(trimws(next_token))) {
          abort_with_usage(
            sprintf(
              "Option %s requires a nonblank path value.",
              matched_flag
            )
          )
        }
        flag_values[[matched_flag]] <- next_token
        index <- index + 1L
      }
    } else if (startsWith(token, "-")) {
      abort_with_usage(sprintf("Unknown option: %s.", token))
    } else {
      positional <- c(positional, token)
      if (length(positional) > 1L) {
        abort_with_usage(
          "Expected at most one positional db_path argument."
        )
      }
    }
    index <- index + 1L
  }

  db_path <- if (length(positional) == 1L) {
    positional[[1L]]
  } else {
    .cli_default_db_path()
  }
  if (!file.exists(db_path)) {
    abort_with_usage(
      sprintf("Database file does not exist: %s.", db_path)
    )
  }
  if (dir.exists(db_path)) {
    abort_with_usage(
      sprintf(
        "Database path is a directory, not a regular file: %s.",
        db_path
      )
    )
  }
  if (file.access(db_path, mode = 4L) != 0L) {
    abort_with_usage(
      sprintf("Database file is not readable: %s.", db_path)
    )
  }

  out_csv <- flag_values[["--out-csv"]]
  out_nco_csv <- flag_values[["--out-nco-csv"]]
  out_summary_json <- flag_values[["--out-summary-json"]]
  out_coefficients_csv <- flag_values[["--out-coefficients-csv"]]
  if (is.null(out_coefficients_csv)) {
    out_coefficients_csv <- file.path(
      dirname(db_path),
      paste0(tools::file_path_sans_ext(basename(db_path)),
             "-nsaid-model-coefficients.csv")
    )
  }

  canonical_db_path <- normalizePath(db_path, mustWork = TRUE)
  canonical_outputs <- list()
  output_path_identity <- function(path) {
    if (file.exists(path) || dir.exists(path)) {
      return(normalizePath(path, mustWork = TRUE))
    }
    file.path(
      normalizePath(dirname(path), mustWork = TRUE),
      basename(path)
    )
  }
  validate_output_path <- function(path, label) {
    if (dir.exists(path)) {
      abort_with_usage(
        sprintf("%s path is an existing directory: %s.", label, path)
      )
    }
    parent <- dirname(path)
    if (!dir.exists(parent)) {
      abort_with_usage(
        sprintf(
          "%s parent directory does not exist: %s.",
          label,
          parent
        )
      )
    }
    if (file.access(parent, mode = 2L) != 0L) {
      abort_with_usage(
        sprintf(
          "%s parent directory is not writable: %s.",
          label,
          parent
        )
      )
    }
    canonical <- output_path_identity(path)
    if (identical(canonical, canonical_db_path)) {
      abort_with_usage(
        sprintf(
          "%s output path must not resolve to db_path: %s.",
          label,
          path
        )
      )
    }
    if (length(canonical_outputs) > 0L) {
      collisions <- names(canonical_outputs)[vapply(
        canonical_outputs,
        function(existing) identical(existing, canonical),
        logical(1)
      )]
      if (length(collisions) > 0L) {
        abort_with_usage(
          sprintf(
            "%s output path collides with %s output path: %s.",
            label,
            collisions[[1L]],
            path
          )
        )
      }
    }
    canonical_outputs[[label]] <<- canonical
    canonical
  }

  if (!is.null(out_csv)) {
    validate_output_path(out_csv, "out_csv")
  }
  if (!is.null(out_nco_csv)) {
    validate_output_path(out_nco_csv, "out_nco_csv")
  }
  if (!is.null(out_summary_json)) {
    validate_output_path(out_summary_json, "out_summary_json")
  }
  validate_output_path(out_coefficients_csv, "out_coefficients_csv")

  list(
    db_path = db_path,
    out_csv = out_csv,
    out_nco_csv = out_nco_csv,
    out_summary_json = out_summary_json,
    out_coefficients_csv = out_coefficients_csv
  )
}

run_nsaid_analysis_suite <- function(
    db_path,
    analysis_env = NULL,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L,
    min_estimable = 5L,
    collect_coefficients = FALSE) {
  if (!is.character(db_path) || length(db_path) != 1L ||
      is.na(db_path) || !nzchar(trimws(db_path))) {
    .cli_abort("db_path must be a nonempty character scalar path.")
  }
  if (!file.exists(db_path)) {
    .cli_abort("Database file does not exist: %s.", db_path)
  }
  if (dir.exists(db_path)) {
    .cli_abort(
      "Database path is a directory, not a regular file: %s.",
      db_path
    )
  }
  if (file.access(db_path, mode = 4L) != 0L) {
    .cli_abort("Database file is not readable: %s.", db_path)
  }
  if (!is.numeric(number_of_strata) ||
      length(number_of_strata) != 1L ||
      is.na(number_of_strata) ||
      !is.finite(number_of_strata) ||
      number_of_strata != floor(number_of_strata) ||
      number_of_strata < 2 ||
      number_of_strata > .Machine$integer.max) {
    .cli_abort(
      paste0(
        "number_of_strata must be a single finite whole number ",
        ">= 2 within integer range."
      )
    )
  }
  if (!is.logical(include_matched) ||
      length(include_matched) != 1L ||
      is.na(include_matched)) {
    .cli_abort(
      "include_matched must be a single nonmissing logical value."
    )
  }
  if (!is.logical(collect_coefficients) ||
      length(collect_coefficients) != 1L || is.na(collect_coefficients)) {
    .cli_abort("collect_coefficients must be a single nonmissing logical value.")
  }
  if (!is.numeric(seed) ||
      length(seed) != 1L ||
      is.na(seed) ||
      !is.finite(seed) ||
      seed != floor(seed) ||
      seed < -.Machine$integer.max ||
      seed > .Machine$integer.max) {
    .cli_abort(
      paste0(
        "seed must be a single finite whole number within integer range."
      )
    )
  }
  if (!is.numeric(min_estimable) ||
      length(min_estimable) != 1L ||
      is.na(min_estimable) ||
      !is.finite(min_estimable) ||
      min_estimable != floor(min_estimable) ||
      min_estimable < 1 ||
      min_estimable > .Machine$integer.max) {
    .cli_abort(
      paste0(
        "min_estimable must be a single finite whole number >= 1 ",
        "within integer range."
      )
    )
  }
  number_of_strata <- as.integer(unname(number_of_strata))
  include_matched <- unname(include_matched)
  seed <- as.integer(unname(seed))
  min_estimable <- as.integer(unname(min_estimable))

  if (is.null(analysis_env)) {
    analysis <- .cli_load_analysis_env()
  } else {
    .cli_verify_analysis_env(analysis_env)
    analysis <- analysis_env
  }

  provenance <- .cli_collect_provenance(db_path = db_path)
  graph <- analysis$build_review_causal_graph()
  proxy_settings <- analysis$create_nsaid_proxy_covariate_settings()

  pass_specs <- list(
    primary_on_treatment = list(
      follow_up_mode = "on_treatment",
      risk_window_start = 1L,
      run_calibration = TRUE,
      label = paste0(
        "Primary analysis: On-treatment follow-up ",
        "(days 1+, 60-day refill persistence gap)"
      )
    ),
    day46_sensitivity = list(
      follow_up_mode = "on_treatment",
      risk_window_start = 46L,
      run_calibration = FALSE,
      label = paste0(
        "Sensitivity analysis: On-treatment day-46 landmark ",
        "(days 46+, GP discharge coding lag)"
      )
    ),
    itt_365_reference = list(
      follow_up_mode = "itt_365",
      risk_window_start = 1L,
      run_calibration = FALSE,
      label = "Reference analysis: 365-day ITT follow-up (days 1-365)"
    )
  )

  passes <- list()
  for (pass_key in names(pass_specs)) {
    passes[[pass_key]] <- .cli_run_analysis_pass(
      analysis = analysis,
      graph = graph,
      db_path = db_path,
      proxy_settings = proxy_settings,
      pass_spec = pass_specs[[pass_key]],
      number_of_strata = number_of_strata,
      include_matched = include_matched,
      seed = seed,
      min_estimable = min_estimable,
      pass_key = pass_key,
      collect_coefficients = collect_coefficients
    )
  }

  if (collect_coefficients) {
    coefficient_tables <- lapply(passes, function(pass) pass$coefficients)
    coefficients <- do.call(rbind, coefficient_tables)
    rownames(coefficients) <- NULL
    for (pass_key in names(passes)) {
      passes[[pass_key]]$coefficients <- NULL
    }
  }
  primary_calibrations <- passes$primary_on_treatment$calibrations
  if (!is.list(primary_calibrations) ||
      !all(c("ps_stratified", "dag_adjusted") %in%
        names(primary_calibrations))) {
    .cli_abort(
      "Primary analysis pass is missing required calibration results."
    )
  }
  calibrations <- do.call(
    rbind,
    list(
      primary_calibrations$ps_stratified$calibrated,
      primary_calibrations$dag_adjusted$calibrated
    )
  )
  rownames(calibrations) <- NULL

  report_prefix <- list(
    provenance = provenance,
    passes = passes
  )
  estimates <- build_nsaid_estimates_table(report_prefix)
  nco_audit <- build_nsaid_nco_audit_table(report_prefix)
  report <- list(
    provenance = provenance,
    passes = passes,
    estimates = estimates,
    calibrations = calibrations,
    nco_audit = nco_audit,
    arm_summary = passes$primary_on_treatment$arm_summary
  )
  if (collect_coefficients) report$coefficients <- coefficients
  report
}

.cli_p_value_from_log_hr <- function(status, log_hr, se_log_hr) {
  if (!identical(as.character(status), "OK") ||
      !is.numeric(log_hr) || length(log_hr) != 1L ||
      !is.numeric(se_log_hr) || length(se_log_hr) != 1L ||
      is.na(log_hr) || is.na(se_log_hr) ||
      !is.finite(log_hr) || !is.finite(se_log_hr) ||
      se_log_hr <= 0) {
    return(NA_real_)
  }
  as.double(2 * stats::pnorm(-abs(log_hr / se_log_hr)))
}

.cli_estimates_row <- function(
    analysis,
    follow_up_mode,
    risk_window_start,
    model,
    estimator_type,
    status,
    status_reason,
    hazard_ratio,
    ci_95_lower,
    ci_95_upper,
    log_hr,
    se_log_hr,
    p_value,
    celecoxib_n,
    celecoxib_events,
    comparator_n,
    comparator_events,
    max_abs_smd_before,
    max_abs_smd_after,
    equipoise_fraction,
    ps_auc,
    n_nco_total,
    n_nco_estimable,
    n_nco_skipped,
    null_mean,
    null_sd) {
  data.frame(
    analysis = as.character(analysis),
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    model = as.character(model),
    estimator_type = as.character(estimator_type),
    status = as.character(status),
    status_reason = as.character(status_reason),
    hazard_ratio = as.double(hazard_ratio),
    ci_95_lower = as.double(ci_95_lower),
    ci_95_upper = as.double(ci_95_upper),
    log_hr = as.double(log_hr),
    se_log_hr = as.double(se_log_hr),
    p_value = as.double(p_value),
    celecoxib_n = as.integer(celecoxib_n),
    celecoxib_events = as.integer(celecoxib_events),
    comparator_n = as.integer(comparator_n),
    comparator_events = as.integer(comparator_events),
    max_abs_smd_before = as.double(max_abs_smd_before),
    max_abs_smd_after = as.double(max_abs_smd_after),
    equipoise_fraction = as.double(equipoise_fraction),
    ps_auc = as.double(ps_auc),
    n_nco_total = as.integer(n_nco_total),
    n_nco_estimable = as.integer(n_nco_estimable),
    n_nco_skipped = as.integer(n_nco_skipped),
    null_mean = as.double(null_mean),
    null_sd = as.double(null_sd),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cli_scalar_or_na_double <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return(NA_real_)
  }
  first <- value[[1L]]
  if (is.na(first) || !is.finite(first)) {
    return(NA_real_)
  }
  as.double(first)
}

.cli_scalar_or_na_integer <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return(NA_integer_)
  }
  first <- value[[1L]]
  if (is.na(first) || !is.finite(first)) {
    return(NA_integer_)
  }
  as.integer(first)
}

.cli_scalar_or_na_character <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return(NA_character_)
  }
  first <- value[[1L]]
  if (is.na(first)) {
    return(NA_character_)
  }
  as.character(first)
}

.cli_require_estimate_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    .cli_abort("%s must be a data.frame.", label)
  }
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns) > 0L) {
    .cli_abort(
      "%s is missing required column(s): %s.",
      label,
      paste(missing_columns, collapse = ", ")
    )
  }
  invisible(TRUE)
}

build_nsaid_estimates_table <- function(report) {
  expected_passes <- c(
    "primary_on_treatment", "day46_sensitivity", "itt_365_reference"
  )
  if (!is.list(report) || !is.list(report$passes) ||
      !all(expected_passes %in% names(report$passes))) {
    .cli_abort(
      "report$passes is missing one or more required analysis passes: %s.",
      paste(
        setdiff(expected_passes, names(report$passes)),
        collapse = ", "
      )
    )
  }
  rows <- list()
  for (pass_key in expected_passes) {
    pass <- report$passes[[pass_key]]
    if (!is.list(pass)) {
      .cli_abort("report$passes$%s must be a list.", pass_key)
    }
    direct <- pass$direct_estimates
    ps <- pass$ps_estimates
    .cli_require_estimate_columns(
      direct,
      c(
        "model", "status", "status_reason", "follow_up_mode",
        "risk_window_start", "hazard_ratio", "ci_95_lower",
        "ci_95_upper", "log_hr", "se_log_hr", "celecoxib_n",
        "celecoxib_events", "comparator_n", "comparator_events"
      ),
      sprintf("Pass %s direct_estimates", pass_key)
    )
    .cli_require_estimate_columns(
      ps,
      c(
        "model", "status", "status_reason", "follow_up_mode",
        "risk_window_start", "hazard_ratio", "ci_95_lower",
        "ci_95_upper", "log_hr", "se_log_hr", "celecoxib_n",
        "celecoxib_events", "comparator_n", "comparator_events",
        "max_abs_smd_before", "max_abs_smd_after",
        "equipoise_fraction"
      ),
      sprintf("Pass %s ps_estimates", pass_key)
    )
    ps_auc <- if (is.list(pass$ps_diagnostics)) {
      .cli_scalar_or_na_double(pass$ps_diagnostics$ps_auc)
    } else {
      NA_real_
    }

    for (model_name in c("Adjusted", "Crude")) {
      row_index <- which(direct$model == model_name)
      if (length(row_index) != 1L) {
        .cli_abort(
          "Pass %s direct_estimates must contain exactly one %s row.",
          pass_key,
          model_name
        )
      }
      row <- direct[row_index, , drop = FALSE]
      status <- .cli_scalar_or_na_character(row$status)
      log_hr <- .cli_scalar_or_na_double(row$log_hr)
      se_log_hr <- .cli_scalar_or_na_double(row$se_log_hr)
      rows[[length(rows) + 1L]] <- .cli_estimates_row(
        analysis = pass_key,
        follow_up_mode = .cli_scalar_or_na_character(row$follow_up_mode),
        risk_window_start = .cli_scalar_or_na_integer(
          row$risk_window_start
        ),
        model = model_name,
        estimator_type = "direct",
        status = status,
        status_reason = .cli_scalar_or_na_character(row$status_reason),
        hazard_ratio = .cli_scalar_or_na_double(row$hazard_ratio),
        ci_95_lower = .cli_scalar_or_na_double(row$ci_95_lower),
        ci_95_upper = .cli_scalar_or_na_double(row$ci_95_upper),
        log_hr = log_hr,
        se_log_hr = se_log_hr,
        p_value = .cli_p_value_from_log_hr(status, log_hr, se_log_hr),
        celecoxib_n = .cli_scalar_or_na_integer(row$celecoxib_n),
        celecoxib_events = .cli_scalar_or_na_integer(
          row$celecoxib_events
        ),
        comparator_n = .cli_scalar_or_na_integer(row$comparator_n),
        comparator_events = .cli_scalar_or_na_integer(
          row$comparator_events
        ),
        max_abs_smd_before = NA_real_,
        max_abs_smd_after = NA_real_,
        equipoise_fraction = NA_real_,
        ps_auc = NA_real_,
        n_nco_total = NA_integer_,
        n_nco_estimable = NA_integer_,
        n_nco_skipped = NA_integer_,
        null_mean = NA_real_,
        null_sd = NA_real_
      )
    }

    ps_models <- intersect(
      c("PS-stratified", "PS-matched"),
      as.character(ps$model)
    )
    for (model_name in ps_models) {
      row_index <- which(ps$model == model_name)
      if (length(row_index) != 1L) {
        .cli_abort(
          "Pass %s ps_estimates must contain exactly one %s row.",
          pass_key,
          model_name
        )
      }
      row <- ps[row_index, , drop = FALSE]
      status <- .cli_scalar_or_na_character(row$status)
      log_hr <- .cli_scalar_or_na_double(row$log_hr)
      se_log_hr <- .cli_scalar_or_na_double(row$se_log_hr)
      rows[[length(rows) + 1L]] <- .cli_estimates_row(
        analysis = pass_key,
        follow_up_mode = .cli_scalar_or_na_character(row$follow_up_mode),
        risk_window_start = .cli_scalar_or_na_integer(
          row$risk_window_start
        ),
        model = model_name,
        estimator_type = "ps_proxy",
        status = status,
        status_reason = .cli_scalar_or_na_character(row$status_reason),
        hazard_ratio = .cli_scalar_or_na_double(row$hazard_ratio),
        ci_95_lower = .cli_scalar_or_na_double(row$ci_95_lower),
        ci_95_upper = .cli_scalar_or_na_double(row$ci_95_upper),
        log_hr = log_hr,
        se_log_hr = se_log_hr,
        p_value = .cli_p_value_from_log_hr(status, log_hr, se_log_hr),
        celecoxib_n = .cli_scalar_or_na_integer(row$celecoxib_n),
        celecoxib_events = .cli_scalar_or_na_integer(
          row$celecoxib_events
        ),
        comparator_n = .cli_scalar_or_na_integer(row$comparator_n),
        comparator_events = .cli_scalar_or_na_integer(
          row$comparator_events
        ),
        max_abs_smd_before = .cli_scalar_or_na_double(
          row$max_abs_smd_before
        ),
        max_abs_smd_after = .cli_scalar_or_na_double(
          row$max_abs_smd_after
        ),
        equipoise_fraction = .cli_scalar_or_na_double(
          row$equipoise_fraction
        ),
        ps_auc = ps_auc,
        n_nco_total = NA_integer_,
        n_nco_estimable = NA_integer_,
        n_nco_skipped = NA_integer_,
        null_mean = NA_real_,
        null_sd = NA_real_
      )
    }

    if (identical(pass_key, "primary_on_treatment")) {
      calibrations <- pass$calibrations
      if (!is.list(calibrations) ||
          !all(c("ps_stratified", "dag_adjusted") %in%
            names(calibrations))) {
        .cli_abort(
          paste0(
            "Pass primary_on_treatment is missing required calibration ",
            "results."
          )
        )
      }
      calibration_specs <- list(
        list(
          method = "ps_stratified",
          model = "PS-stratified (calibrated)",
          primary_source = "ps",
          primary_model = "PS-stratified"
        ),
        list(
          method = "dag_adjusted",
          model = "Adjusted (calibrated)",
          primary_source = "direct",
          primary_model = "Adjusted"
        )
      )
      for (spec in calibration_specs) {
        calibration <- calibrations[[spec$method]]
        if (!is.list(calibration) ||
            !is.data.frame(calibration$calibrated) ||
            nrow(calibration$calibrated) != 1L) {
          .cli_abort(
            "Primary calibration for method %s is malformed.",
            spec$method
          )
        }
        calibrated <- calibration$calibrated
        .cli_require_estimate_columns(
          calibrated,
          c(
            "method", "status", "status_reason", "follow_up_mode",
            "risk_window_start", "n_nco_total", "n_nco_estimable",
            "n_nco_skipped", "null_mean", "null_sd", "calibrated_hr",
            "calibrated_ci_lower", "calibrated_ci_upper",
            "calibrated_log_hr", "calibrated_se_log_hr",
            "calibrated_p"
          ),
          sprintf("Calibration %s calibrated", spec$method)
        )
        primary_frame <- if (identical(spec$primary_source, "ps")) {
          ps
        } else {
          direct
        }
        primary_index <- which(primary_frame$model == spec$primary_model)
        if (length(primary_index) != 1L) {
          .cli_abort(
            "Primary estimate row %s is missing for calibrated row %s.",
            spec$primary_model,
            spec$model
          )
        }
        primary_row <- primary_frame[primary_index, , drop = FALSE]
        balance_before <- if ("max_abs_smd_before" %in%
            names(primary_row)) {
          .cli_scalar_or_na_double(primary_row$max_abs_smd_before)
        } else {
          NA_real_
        }
        balance_after <- if ("max_abs_smd_after" %in%
            names(primary_row)) {
          .cli_scalar_or_na_double(primary_row$max_abs_smd_after)
        } else {
          NA_real_
        }
        equipoise <- if ("equipoise_fraction" %in% names(primary_row)) {
          .cli_scalar_or_na_double(primary_row$equipoise_fraction)
        } else {
          NA_real_
        }
        calibrated_ps_auc <- if (identical(spec$method, "ps_stratified")) {
          ps_auc
        } else {
          NA_real_
        }
        rows[[length(rows) + 1L]] <- .cli_estimates_row(
          analysis = pass_key,
          follow_up_mode = .cli_scalar_or_na_character(
            calibrated$follow_up_mode
          ),
          risk_window_start = .cli_scalar_or_na_integer(
            calibrated$risk_window_start
          ),
          model = spec$model,
          estimator_type = "calibrated",
          status = .cli_scalar_or_na_character(calibrated$status),
          status_reason = .cli_scalar_or_na_character(
            calibrated$status_reason
          ),
          hazard_ratio = .cli_scalar_or_na_double(
            calibrated$calibrated_hr
          ),
          ci_95_lower = .cli_scalar_or_na_double(
            calibrated$calibrated_ci_lower
          ),
          ci_95_upper = .cli_scalar_or_na_double(
            calibrated$calibrated_ci_upper
          ),
          log_hr = .cli_scalar_or_na_double(
            calibrated$calibrated_log_hr
          ),
          se_log_hr = .cli_scalar_or_na_double(
            calibrated$calibrated_se_log_hr
          ),
          p_value = .cli_scalar_or_na_double(calibrated$calibrated_p),
          celecoxib_n = .cli_scalar_or_na_integer(
            primary_row$celecoxib_n
          ),
          celecoxib_events = .cli_scalar_or_na_integer(
            primary_row$celecoxib_events
          ),
          comparator_n = .cli_scalar_or_na_integer(
            primary_row$comparator_n
          ),
          comparator_events = .cli_scalar_or_na_integer(
            primary_row$comparator_events
          ),
          max_abs_smd_before = balance_before,
          max_abs_smd_after = balance_after,
          equipoise_fraction = equipoise,
          ps_auc = calibrated_ps_auc,
          n_nco_total = .cli_scalar_or_na_integer(
            calibrated$n_nco_total
          ),
          n_nco_estimable = .cli_scalar_or_na_integer(
            calibrated$n_nco_estimable
          ),
          n_nco_skipped = .cli_scalar_or_na_integer(
            calibrated$n_nco_skipped
          ),
          null_mean = .cli_scalar_or_na_double(calibrated$null_mean),
          null_sd = .cli_scalar_or_na_double(calibrated$null_sd)
        )
      }
    }
  }
  if (length(rows) == 0L) {
    .cli_abort("No estimate rows could be assembled from report$passes.")
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

.cli_empty_nco_audit_table <- function() {
  data.frame(
    calibration_method = character(0),
    follow_up_mode = character(0),
    risk_window_start = integer(0),
    outcome_id = integer(0),
    concept_id = integer(0),
    concept_name = character(0),
    status = character(0),
    skip_reason = character(0),
    skip_detail = character(0),
    celecoxib_n = integer(0),
    celecoxib_events = integer(0),
    comparator_n = integer(0),
    comparator_events = integer(0),
    log_hr = double(0),
    se_log_hr = double(0),
    hazard_ratio = double(0),
    ci_95_lower = double(0),
    ci_95_upper = double(0),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

build_nsaid_nco_audit_table <- function(report) {
  if (!is.list(report) || !is.list(report$passes) ||
      !("primary_on_treatment" %in% names(report$passes))) {
    .cli_abort(
      "report$passes is missing required primary_on_treatment pass."
    )
  }
  primary_pass <- report$passes[["primary_on_treatment"]]
  calibrations <- if (is.list(primary_pass)) {
    primary_pass$calibrations
  } else {
    NULL
  }
  if (!is.list(calibrations) ||
      !all(c("ps_stratified", "dag_adjusted") %in% names(calibrations))) {
    .cli_abort(
      "Primary calibration structure is malformed or incomplete."
    )
  }
  nco_columns <- c(
    "outcome_id", "concept_id", "concept_name", "status",
    "skip_reason", "skip_detail", "celecoxib_n", "celecoxib_events",
    "comparator_n", "comparator_events", "log_hr", "se_log_hr",
    "hazard_ratio", "ci_95_lower", "ci_95_upper"
  )
  tables <- list()
  for (method in c("ps_stratified", "dag_adjusted")) {
    calibration <- calibrations[[method]]
    if (!is.list(calibration) ||
        !is.data.frame(calibration$nco_estimates) ||
        !is.data.frame(calibration$calibrated) ||
        nrow(calibration$calibrated) != 1L) {
      .cli_abort(
        "Primary calibration structure for method %s is malformed.",
        method
      )
    }
    missing_columns <- setdiff(
      nco_columns,
      names(calibration$nco_estimates)
    )
    if (length(missing_columns) > 0L) {
      .cli_abort(
        "Calibration %s nco_estimates is missing required column(s): %s.",
        method,
        paste(missing_columns, collapse = ", ")
      )
    }
    calibrated <- calibration$calibrated
    .cli_require_estimate_columns(
      calibrated,
      c("follow_up_mode", "risk_window_start"),
      sprintf("Calibration %s calibrated", method)
    )
    nco <- calibration$nco_estimates
    n_rows <- nrow(nco)
    if (n_rows == 0L) {
      table <- .cli_empty_nco_audit_table()
      table$calibration_method <- character(0)
      tables[[method]] <- table
      next
    }
    table <- data.frame(
      calibration_method = rep(as.character(method), n_rows),
      follow_up_mode = rep(
        .cli_scalar_or_na_character(calibrated$follow_up_mode),
        n_rows
      ),
      risk_window_start = rep(
        .cli_scalar_or_na_integer(calibrated$risk_window_start),
        n_rows
      ),
      outcome_id = as.integer(nco$outcome_id),
      concept_id = as.integer(nco$concept_id),
      concept_name = as.character(nco$concept_name),
      status = as.character(nco$status),
      skip_reason = as.character(nco$skip_reason),
      skip_detail = as.character(nco$skip_detail),
      celecoxib_n = as.integer(nco$celecoxib_n),
      celecoxib_events = as.integer(nco$celecoxib_events),
      comparator_n = as.integer(nco$comparator_n),
      comparator_events = as.integer(nco$comparator_events),
      log_hr = as.double(nco$log_hr),
      se_log_hr = as.double(nco$se_log_hr),
      hazard_ratio = as.double(nco$hazard_ratio),
      ci_95_lower = as.double(nco$ci_95_lower),
      ci_95_upper = as.double(nco$ci_95_upper),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    tables[[method]] <- table
  }
  result <- do.call(rbind, tables)
  rownames(result) <- NULL
  result
}

.cli_format_estimate <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return("NA")
  }
  first <- value[[1L]]
  if (is.na(first) || !is.finite(first)) {
    return("NA")
  }
  fixed <- sprintf("%.4f", first)
  if (is.finite(first) && first > 0 && grepl("^0\\.0+$", fixed)) {
    return(sprintf("%.4e", first))
  }
  fixed
}

.cli_format_pvalue <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return("NA")
  }
  first <- value[[1L]]
  if (is.na(first) || !is.finite(first)) {
    return("NA")
  }
  if (first == 0) {
    return("<1e-16")
  }
  if (first >= 0.0001) {
    return(sprintf("%.4f", first))
  }
  sprintf("%.2e", first)
}

.cli_format_count <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return("NA")
  }
  first <- value[[1L]]
  if (is.na(first) || !is.finite(first)) {
    return("NA")
  }
  format(
    first,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

.cli_format_scalar <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return("NA")
  }
  first <- value[[1L]]
  if (is.na(first)) {
    return("NA")
  }
  if (is.character(first) && !nzchar(trimws(first))) {
    return("NA")
  }
  as.character(first)
}

.cli_format_hr_block <- function(hr, lo, hi, p_value) {
  sprintf(
    "%s (%s to %s, p=%s)",
    .cli_format_estimate(hr),
    .cli_format_estimate(lo),
    .cli_format_estimate(hi),
    .cli_format_pvalue(p_value)
  )
}

.cli_format_pass_section <- function(pass, pass_key) {
  labels <- c(
    primary_on_treatment = paste0(
      "Primary analysis: On-treatment follow-up ",
      "(days 1+, 60-day refill persistence gap)"
    ),
    day46_sensitivity = paste0(
      "Sensitivity analysis: On-treatment day-46 landmark ",
      "(days 46+, GP discharge coding lag)"
    ),
    itt_365_reference = paste0(
      "Reference analysis: 365-day ITT follow-up (days 1-365)"
    )
  )
  if (!is.list(pass)) {
    .cli_abort("Analysis pass %s must be a list.", pass_key)
  }
  label <- if (!is.null(pass$label) && length(pass$label) == 1L &&
      !is.na(pass$label) && nzchar(trimws(pass$label))) {
    as.character(pass$label)
  } else {
    labels[[pass_key]]
  }
  direct <- pass$direct_estimates
  ps <- pass$ps_estimates
  .cli_require_estimate_columns(
    direct,
    c(
      "model", "status", "status_reason", "hazard_ratio",
      "ci_95_lower", "ci_95_upper", "celecoxib_n",
      "celecoxib_events", "comparator_n", "comparator_events"
    ),
    paste("Pass", pass_key, "direct_estimates")
  )
  .cli_require_estimate_columns(
    ps,
    c(
      "model", "status", "status_reason", "hazard_ratio",
      "ci_95_lower", "ci_95_upper", "celecoxib_n",
      "celecoxib_events", "comparator_n", "comparator_events"
    ),
    paste("Pass", pass_key, "ps_estimates")
  )
  if (!is.data.frame(pass$arm_summary)) {
    .cli_abort(
      "Pass %s arm_summary must be a data.frame.",
      pass_key
    )
  }
  follow_up_text <- switch(
    pass_key,
    primary_on_treatment = paste0(
      "Follow-up: uncapped on-treatment follow-up (not capped at 365 ",
      "days; 60-day refill persistence gap; days 1+)."
    ),
    day46_sensitivity = paste0(
      "Follow-up: uncapped on-treatment day-46 landmark (not capped at ",
      "365 days; GP discharge coding lag; days 46+)."
    ),
    itt_365_reference = paste0(
      "Follow-up: 365-day ITT follow-up (days 1-365)."
    ),
    paste0("Follow-up: ", .cli_format_scalar(pass$follow_up_mode), ".")
  )
  lines <- c(
    sprintf("=== %s ===", label),
    sprintf(
      "Follow-up mode: %s; risk_window_start: %s; %s",
      .cli_format_scalar(pass$follow_up_mode),
      .cli_format_count(pass$risk_window_start),
      follow_up_text
    ),
    paste(
      "Model | Status | Cause-specific HR | 95% profile-likelihood CI |",
      "Celecoxib events/at-risk | Pooled comparator events/at-risk"
    )
  )
  append_model_row <- function(
      model, status, status_reason, hazard_ratio, ci_95_lower,
      ci_95_upper, celecoxib_events, celecoxib_n,
      comparator_events, comparator_n) {
    model_text <- .cli_format_scalar(model)
    status_text <- .cli_format_scalar(status)
    lines <<- c(
      lines,
      sprintf(
        paste0(
          "%-13s  %-12s  %s  %s to %s  %s / %s  %s / %s"
        ),
        model_text,
        status_text,
        .cli_format_estimate(hazard_ratio),
        .cli_format_estimate(ci_95_lower),
        .cli_format_estimate(ci_95_upper),
        .cli_format_count(celecoxib_events),
        .cli_format_count(celecoxib_n),
        .cli_format_count(comparator_events),
        .cli_format_count(comparator_n)
      )
    )
    if (!identical(status_text, "OK")) {
      lines <<- c(
        lines,
        sprintf(
          "  Reason (%s): %s",
          model_text,
          .cli_format_scalar(status_reason)
        )
      )
    }
  }

  for (model_name in c("Adjusted", "Crude")) {
    row_index <- which(direct$model == model_name)
    if (length(row_index) != 1L) {
      .cli_abort(
        "Pass %s direct_estimates must contain exactly one %s row.",
        pass_key,
        model_name
      )
    }
    row <- direct[row_index, , drop = FALSE]
    append_model_row(
      model = model_name,
      status = row$status,
      status_reason = row$status_reason,
      hazard_ratio = row$hazard_ratio,
      ci_95_lower = row$ci_95_lower,
      ci_95_upper = row$ci_95_upper,
      celecoxib_events = row$celecoxib_events,
      celecoxib_n = row$celecoxib_n,
      comparator_events = row$comparator_events,
      comparator_n = row$comparator_n
    )
  }
  ps_models <- intersect(
    c("PS-stratified", "PS-matched"),
    as.character(ps$model)
  )
  for (model_name in ps_models) {
    row_index <- which(ps$model == model_name)
    if (length(row_index) != 1L) {
      .cli_abort(
        "Pass %s ps_estimates must contain exactly one %s row.",
        pass_key,
        model_name
      )
    }
    row <- ps[row_index, , drop = FALSE]
    append_model_row(
      model = model_name,
      status = row$status,
      status_reason = row$status_reason,
      hazard_ratio = row$hazard_ratio,
      ci_95_lower = row$ci_95_lower,
      ci_95_upper = row$ci_95_upper,
      celecoxib_events = row$celecoxib_events,
      celecoxib_n = row$celecoxib_n,
      comparator_events = row$comparator_events,
      comparator_n = row$comparator_n
    )
  }

  arms <- pass$arm_summary
  if (nrow(arms) > 0L) {
    lines <- c(lines, "Exclusion accounting:")
    arm_fields <- c(
      "n_prepared", "n_ingested", "n_zero_days_at_risk",
      "n_excluded_early_bleed", "n_excluded_short_follow_up",
      "n_at_risk", "n_events", "n_prior_gi_bleed_at_risk"
    )
    for (arm_index in seq_len(nrow(arms))) {
      arm_value <- if ("arm" %in% names(arms)) {
        as.character(arms$arm[[arm_index]])
      } else if ("cohort_definition_id" %in% names(arms)) {
        as.character(arms$cohort_definition_id[[arm_index]])
      } else {
        as.character(arm_index)
      }
      arm_label <- switch(
        arm_value,
        celecoxib = "Celecoxib",
        non_selective_nsaid = "Pooled non-selective NSAIDs",
        arm_value
      )
      fields_present <- intersect(arm_fields, names(arms))
      field_text <- paste(
        vapply(
          fields_present,
          function(field) {
            sprintf(
              "%s=%s",
              field,
              .cli_format_count(arms[[field]][[arm_index]])
            )
          },
          character(1)
        ),
        collapse = ", "
      )
      lines <- c(
        lines,
        sprintf("  %s: %s", arm_label, field_text)
      )
    }
  }

  ps_diagnostics <- pass$ps_diagnostics
  if (is.list(ps_diagnostics)) {
    if (!is.null(ps_diagnostics$status)) {
      lines <- c(
        lines,
        sprintf(
          "PS status: %s; reason: %s",
          .cli_format_scalar(ps_diagnostics$status),
          .cli_format_scalar(ps_diagnostics$status_reason)
        )
      )
    }
    lines <- c(
      lines,
      sprintf(
        paste0(
          "PS diagnostics: AUC=%s; equipoise fraction=%s; ",
          "strata=%s/%s; seed=%s; covariates extracted=%s; ",
          "nonzero PS coefficients=%s; prior variance=%s"
        ),
        .cli_format_estimate(ps_diagnostics$ps_auc),
        .cli_format_estimate(ps_diagnostics$equipoise_fraction),
        .cli_format_count(ps_diagnostics$number_of_strata_created),
        .cli_format_count(ps_diagnostics$number_of_strata_requested),
        .cli_format_count(ps_diagnostics$seed),
        .cli_format_count(ps_diagnostics$n_covariates_extracted),
        .cli_format_count(
          ps_diagnostics$n_nonzero_ps_coefficients
        ),
        .cli_format_estimate(ps_diagnostics$ps_prior_variance)
      ),
      sprintf(
        paste0(
          "PS-stratified balance: max |SMD| before=%s; after=%s"
        ),
        .cli_format_estimate(ps_diagnostics$max_abs_smd_before),
        .cli_format_estimate(ps_diagnostics$max_abs_smd_after)
      )
    )
  }
  matched_diagnostics <- pass$matched_diagnostics
  if (is.list(matched_diagnostics) && length(matched_diagnostics) > 0L) {
    raw_status <- matched_diagnostics$raw_outcome_model_status
    raw_suffix <- if (!is.null(raw_status) &&
        length(raw_status) == 1L &&
        !is.na(raw_status) &&
        nzchar(trimws(as.character(raw_status)))) {
      sprintf("; raw outcome model status=%s", as.character(raw_status))
    } else {
      ""
    }
    lines <- c(
      lines,
      sprintf(
        paste0(
          "PS-matched diagnostics: status=%s; reason=%s; ",
          "matched celecoxib n=%s; matched comparator n=%s; ",
          "matched events celecoxib=%s; matched comparator=%s; ",
          "matched strata=%s; max |SMD| before=%s; after=%s%s"
        ),
        .cli_format_scalar(matched_diagnostics$status),
        .cli_format_scalar(matched_diagnostics$reason),
        .cli_format_count(matched_diagnostics$n_matched_celecoxib),
        .cli_format_count(matched_diagnostics$n_matched_comparator),
        .cli_format_count(matched_diagnostics$n_events_celecoxib),
        .cli_format_count(matched_diagnostics$n_events_comparator),
        .cli_format_count(matched_diagnostics$n_matched_strata),
        .cli_format_estimate(matched_diagnostics$max_abs_smd_before),
        .cli_format_estimate(matched_diagnostics$max_abs_smd_after),
        raw_suffix
      )
    )
  }
  if (identical(pass_key, "primary_on_treatment")) {
    lines <- c(
      lines,
      .cli_format_calibration_section(pass$calibrations)
    )
  }
  lines
}

.cli_format_calibration_section <- function(calibrations) {
  if (!is.list(calibrations) ||
      !all(c("ps_stratified", "dag_adjusted") %in%
        names(calibrations))) {
    .cli_abort(
      "Primary analysis pass is missing required calibration results."
    )
  }
  lines <- c(
    "Empirical calibration (primary analysis):",
    paste0(
      "Interpretation caveat: Empirical calibration reflects residual ",
      "systematic error captured by the selected synthetic ",
      "negative-control outcomes under EmpiricalCalibration ",
      "assumptions; it does not directly measure individual ",
      "unmeasured confounders (u_unobs or u_unobs_3) or prove causal ",
      "identification."
    ),
    paste0(
      "Method | Status | NCOs (ok/total) | Null mean (SD) | ",
      "Uncalibrated HR (95% CI, p) | Calibrated HR (95% CI, p)"
    )
  )
  for (method in c("ps_stratified", "dag_adjusted")) {
    calibration <- calibrations[[method]]
    if (!is.list(calibration) ||
        !is.data.frame(calibration$calibrated) ||
        nrow(calibration$calibrated) != 1L) {
      .cli_abort(
        "Primary calibration for method %s is malformed.",
        method
      )
    }
    calibrated <- calibration$calibrated
    .cli_require_estimate_columns(
      calibrated,
      c(
        "status", "status_reason", "n_nco_total", "n_nco_estimable",
        "n_nco_skipped", "null_mean", "null_sd", "uncalibrated_hr",
        "uncalibrated_ci_lower", "uncalibrated_ci_upper",
        "uncalibrated_p", "calibrated_hr", "calibrated_ci_lower",
        "calibrated_ci_upper", "calibrated_p"
      ),
      sprintf("Calibration %s calibrated", method)
    )
    status <- .cli_scalar_or_na_character(calibrated$status)
    reason <- .cli_scalar_or_na_character(calibrated$status_reason)
    n_ok <- .cli_scalar_or_na_integer(calibrated$n_nco_estimable)
    n_total <- .cli_scalar_or_na_integer(calibrated$n_nco_total)
    n_skipped <- .cli_scalar_or_na_integer(calibrated$n_nco_skipped)
    null_text <- sprintf(
      "%s (%s)",
      .cli_format_estimate(calibrated$null_mean),
      .cli_format_estimate(calibrated$null_sd)
    )
    uncalibrated_text <- .cli_format_hr_block(
      hr = calibrated$uncalibrated_hr,
      lo = calibrated$uncalibrated_ci_lower,
      hi = calibrated$uncalibrated_ci_upper,
      p_value = calibrated$uncalibrated_p
    )
    calibrated_text <- .cli_format_hr_block(
      hr = calibrated$calibrated_hr,
      lo = calibrated$calibrated_ci_lower,
      hi = calibrated$calibrated_ci_upper,
      p_value = calibrated$calibrated_p
    )
    lines <- c(
      lines,
      sprintf(
        "%s | %s | %s/%s | %s | %s | %s",
        method,
        .cli_format_scalar(status),
        .cli_format_count(n_ok),
        .cli_format_count(n_total),
        null_text,
        uncalibrated_text,
        calibrated_text
      )
    )
    if (!identical(status, "OK")) {
      lines <- c(
        lines,
        sprintf(
          "Calibration reason (%s): %s",
          method,
          .cli_format_scalar(reason)
        )
      )
    }
    diagnostics <- calibration$calibration_diagnostics
    skip_counts <- if (is.list(diagnostics)) {
      diagnostics$skip_reason_counts
    } else {
      NULL
    }
    skip_text <- ""
    if (is.data.frame(skip_counts) && nrow(skip_counts) > 0L &&
        all(c("skip_reason", "n") %in% names(skip_counts))) {
      skip_text <- paste(
        sprintf(
          "%s=%s",
          as.character(skip_counts$skip_reason),
          vapply(
            skip_counts$n,
            .cli_format_count,
            character(1)
          )
        ),
        collapse = ", "
      )
    }
    audit_line <- sprintf(
      "NCO audit (%s): %s/%s estimable, %s skipped",
      method,
      .cli_format_count(n_ok),
      .cli_format_count(n_total),
      .cli_format_count(n_skipped)
    )
    if (!is.na(n_skipped) && n_skipped > 0L && nzchar(skip_text)) {
      audit_line <- paste0(audit_line, " (", skip_text, ")")
    }
    lines <- c(lines, audit_line)
  }
  lines
}

format_nsaid_analysis_report <- function(report) {
  expected_passes <- c(
    "primary_on_treatment", "day46_sensitivity", "itt_365_reference"
  )
  if (!is.list(report) ||
      !is.list(report$provenance) ||
      !is.list(report$passes) ||
      !all(expected_passes %in% names(report$passes))) {
    .cli_abort(
      "report is missing required provenance or analysis pass sections."
    )
  }
  provenance <- report$provenance
  lines <- c(
    "NSAID outcome model analysis report",
    paste0(
      "Contrast: celecoxib versus pooled diclofenac, naproxen, and ",
      "ibuprofen"
    ),
    paste0(
      "Endpoint: first recorded GI bleeding; model-based ",
      "cause-specific hazard ratio associations; death without a ",
      "bleed ends follow-up."
    ),
    "Provenance:",
    sprintf(
      "  Database: %s",
      .cli_format_scalar(provenance$db_path)
    ),
    sprintf(
      "  Database SHA-256: %s",
      .cli_format_scalar(provenance$db_sha256)
    ),
    sprintf(
      "  Base spec SHA-256: %s",
      .cli_format_scalar(provenance$base_spec_sha256)
    ),
    sprintf(
      paste0(
        "  Effective spec SHA-256: %s; seed=%s; n=%s; ",
        "dgp_version=%s; cdm_version=%s"
      ),
      .cli_format_scalar(provenance$effective_spec_sha256),
      .cli_format_scalar(provenance$effective_spec_seed),
      .cli_format_scalar(provenance$effective_spec_n),
      .cli_format_scalar(provenance$effective_spec_dgp_version),
      .cli_format_scalar(provenance$effective_spec_cdm_version)
    ),
    sprintf(
      "  Cohort summary SHA-256: %s",
      .cli_format_scalar(provenance$cohort_summary_sha256)
    ),
    sprintf(
      "  Git HEAD: %s",
      .cli_format_scalar(provenance$git_head)
    ),
    sprintf(
      "  Git dirty: %s",
      .cli_format_scalar(provenance$git_dirty)
    ),
    sprintf(
      "  CLI script SHA-256: %s",
      .cli_format_scalar(provenance$cli_script_sha256)
    ),
    sprintf(
      "  R version: %s",
      .cli_format_scalar(provenance$r_version)
    ),
    sprintf(
      "  Generated (UTC): %s",
      .cli_format_scalar(provenance$generated_at_utc)
    )
  )
  for (pass_key in expected_passes) {
    lines <- c(
      lines,
      "",
      .cli_format_pass_section(
        pass = report$passes[[pass_key]],
        pass_key = pass_key
      )
    )
  }
  paste0(paste(lines, collapse = "\n"), "\n")
}

.cli_write_atomic <- function(path, writer_fn) {
  if (!is.character(path) || length(path) != 1L ||
      is.na(path) || !nzchar(trimws(path))) {
    .cli_abort("Output path must be a nonempty character scalar.")
  }
  if (!is.function(writer_fn)) {
    .cli_abort("writer_fn must be a function.")
  }
  if (dir.exists(path)) {
    .cli_abort("Output path is an existing directory: %s.", path)
  }
  parent <- dirname(path)
  if (!dir.exists(parent)) {
    .cli_abort("Output parent directory does not exist: %s.", parent)
  }
  if (file.access(parent, mode = 2L) != 0L) {
    .cli_abort("Output parent directory is not writable: %s.", parent)
  }
  temporary_path <- tempfile(
    pattern = paste0(".", basename(path), "-"),
    tmpdir = parent
  )
  remove_temporary <- TRUE
  on.exit(
    {
      if (isTRUE(remove_temporary) && file.exists(temporary_path)) {
        unlink(temporary_path, force = TRUE)
      }
    },
    add = TRUE
  )
  write_error <- tryCatch(
    {
      writer_fn(temporary_path)
      NULL
    },
    error = function(error) error
  )
  if (inherits(write_error, "error")) {
    .cli_abort(
      "Failed to write temporary output for %s: %s",
      path,
      conditionMessage(write_error)
    )
  }
  if (!file.exists(temporary_path)) {
    .cli_abort(
      "Writer did not create the temporary output file for %s.",
      path
    )
  }
  size <- file.info(temporary_path)$size[[1L]]
  if (is.na(size) || !is.finite(size) || size <= 0) {
    .cli_abort(
      "Temporary output for %s is empty.",
      path
    )
  }
  rename_error <- NULL
  renamed <- tryCatch(
    {
      value <- suppressWarnings(file.rename(temporary_path, path))
      if (!isTRUE(value)) {
        rename_error <<- "file.rename() returned FALSE"
      }
      isTRUE(value)
    },
    error = function(error) {
      rename_error <<- conditionMessage(error)
      FALSE
    }
  )
  if (!isTRUE(renamed)) {
    .cli_abort(
      "Could not atomically rename temporary output to %s: %s",
      path,
      if (!is.null(rename_error)) rename_error else "unknown error"
    )
  }
  remove_temporary <- FALSE
  normalizePath(path, mustWork = TRUE)
}

write_nsaid_analysis_outputs <- function(
    report,
    out_csv = NULL,
    out_nco_csv = NULL,
    out_summary_json = NULL,
    out_coefficients_csv = NULL) {
  if (!is.null(out_coefficients_csv)) {
    coefficients <- report[["coefficients"]]
    template <- .cli_empty_coefficients()
    if (!is.data.frame(coefficients) ||
        !identical(names(coefficients), names(template)) ||
        !all(vapply(coefficients[1:4], is.character, logical(1))) ||
        !is.double(coefficients$coefficient) ||
        anyNA(coefficients) || any(!is.finite(coefficients$coefficient)) ||
        anyDuplicated(coefficients[1:4])) {
      .cli_abort("Coefficient export: invalid coefficient table or duplicate key.")
    }
    if (nrow(coefficients) > 0L) {
      groups <- unique(coefficients[1:3])
      for (index in seq_len(nrow(groups))) {
        group <- groups[index, ]
        rows <- coefficients[
          coefficients$analysis == group$analysis &
            coefficients$model == group$model &
            coefficients$outcome == group$outcome, , drop = FALSE
        ]
        values <- setNames(rows$coefficient, rows$term)
        .cli_coefficient_rows(
          analysis = group$analysis, model = group$model,
          outcome = group$outcome, coefficients = values
        )
        if (endsWith(group$model, "_cox") &&
            !"treatment" %in% rows$term) {
          .cli_abort("Coefficient export: Cox model lacks treatment term.")
        }
        if (endsWith(group$model, "_calibration") &&
            !setequal(rows$term, c("mean", "sd"))) {
          .cli_abort("Coefficient export: invalid calibration terms.")
        }
      }
    }
  }
  written <- character(0)
  if (!is.null(out_csv)) {
    estimates_table <- build_nsaid_estimates_table(report)
    written[["out_csv"]] <- .cli_write_atomic(
      path = out_csv,
      writer_fn = function(tmp_path) {
        readr::write_csv(
          x = estimates_table,
          file = tmp_path,
          na = "NA"
        )
      }
    )
  }
  if (!is.null(out_nco_csv)) {
    nco_table <- build_nsaid_nco_audit_table(report)
    written[["out_nco_csv"]] <- .cli_write_atomic(
      path = out_nco_csv,
      writer_fn = function(tmp_path) {
        readr::write_csv(
          x = nco_table,
          file = tmp_path,
          na = "NA"
        )
      }
    )
  }
  if (!is.null(out_summary_json)) {
    summary_report <- report
    summary_report[["coefficients"]] <- NULL
    written[["out_summary_json"]] <- .cli_write_atomic(
      path = out_summary_json,
      writer_fn = function(tmp_path) {
        jsonlite::write_json(
          x = summary_report,
          path = tmp_path,
          auto_unbox = TRUE,
          pretty = TRUE,
          digits = NA,
          na = "null"
        )
      }
    )
  }
  if (!is.null(out_coefficients_csv)) {
    written[["out_coefficients_csv"]] <- .cli_write_atomic(
      path = out_coefficients_csv,
      writer_fn = function(tmp_path) {
        readr::write_csv(x = coefficients, file = tmp_path, na = "NA")
      }
    )
  }
  invisible(written)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  parsed <- parse_fit_outcome_args(args)
  report <- run_nsaid_analysis_suite(
    db_path = parsed$db_path, collect_coefficients = TRUE
  )
  cat(format_nsaid_analysis_report(report), sep = "")
  write_nsaid_analysis_outputs(
    report = report,
    out_csv = parsed$out_csv,
    out_nco_csv = parsed$out_nco_csv,
    out_summary_json = parsed$out_summary_json,
    out_coefficients_csv = parsed$out_coefficients_csv
  )
  invisible(report)
}

if (sys.nframe() == 0L) {
  main()
}
