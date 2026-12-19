#!/usr/bin/env Rscript
#
# Acceptance checks for the direct NSAID outcome Cox models.
# Run from the restored project root with:
#   Rscript tests/check-nsaid-outcome-models.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")
source("R/nsaid_outcome_models.R")

fixture_env <- new.env(parent = globalenv())
sys.source("tests/check-nsaid-study-population.R", envir = fixture_env)
create_fixture_db <- fixture_env$create_fixture_db
read_source_snapshot <- fixture_env$read_source_snapshot

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  invisible(TRUE)
}

capture_error <- function(expression) {
  tryCatch({ force(expression); NULL }, error = function(error) error)
}

expect_error_matching <- function(
    expression, pattern, message, mentions = character(0)) {
  error_condition <- capture_error(expression)
  if (is.null(error_condition)) stop(message, call. = FALSE)
  observed <- conditionMessage(error_condition)
  missing_mentions <- mentions[
    !vapply(
      mentions,
      function(token) grepl(tolower(token), tolower(observed), fixed = TRUE),
      logical(1)
    )
  ]
  if (!grepl(pattern, observed, ignore.case = TRUE) ||
      length(missing_mentions) > 0L) {
    stop(paste0(message, " Observed error: ", observed), call. = FALSE)
  }
  invisible(observed)
}

source_md5 <- function(path) unname(tools::md5sum(path))

outcome_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  add_row <- function(
      person_id, cohort_definition_id, index_date, year_of_birth,
      obs_end_offset, bleed_offset, raw_gi_offsets, raw_ulcer_offsets) {
    row_index <<- row_index + 1L
    rows[[row_index]] <<- data.frame(
      person_id = as.character(person_id),
      cohort_definition_id = as.integer(cohort_definition_id),
      index_date = as.Date(index_date),
      year_of_birth = as.integer(year_of_birth),
      obs_end_offset = as.integer(obs_end_offset),
      death_offset = NA_integer_,
      bleed_offset = as.integer(bleed_offset),
      spell_style = "single",
      stringsAsFactors = FALSE
    )
    rows[[row_index]]$raw_gi_offsets <<- list(as.integer(raw_gi_offsets))
    rows[[row_index]]$raw_ulcer_offsets <<- list(as.integer(raw_ulcer_offsets))
  }
  person_id <- 1000L
  for (arm in c(1L, 0L)) {
    cohort_definition_id <- if (arm == 1L) 1L else 2L
    for (ulcer in 0:1) {
      event_target <- 7L + 5L * (arm == 1L) + 6L * ulcer
      for (r in 1:32) {
        person_id <- person_id + 1L
        age <- 35 + ((17 * r + 13 * arm + 7 * ulcer) %% 51)
        index_date <- as.Date("2020-01-01") +
          ((17 * r + 13 * arm + 7 * ulcer) %% 350)
        has_event <- r <= event_target
        event_day <- 20 + 10 * ((r + 3 * arm + ulcer) %% 12)
        obs_end_offset <- 365L
        if (!has_event && r > 24 && r %% 4 == 0) {
          obs_end_offset <- 200L
        }
        add_row(
          person_id = person_id,
          cohort_definition_id = cohort_definition_id,
          index_date = index_date,
          year_of_birth = 2020L - age,
          obs_end_offset = obs_end_offset,
          bleed_offset = if (has_event) event_day else NA_integer_,
          raw_gi_offsets = if (has_event) event_day else integer(0),
          raw_ulcer_offsets = if (ulcer == 1L) -60L else integer(0)
        )
      }
    }
  }
  for (arm in c(1L, 0L)) {
    person_id <- person_id + 1L
    add_row(
      person_id = person_id,
      cohort_definition_id = if (arm == 1L) 1L else 2L,
      index_date = as.Date("2020-07-01"),
      year_of_birth = 2020L - (50L + 10L * arm),
      obs_end_offset = 0L,
      bleed_offset = NA_integer_,
      raw_gi_offsets = integer(0),
      raw_ulcer_offsets = integer(0)
    )
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

age_separation_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 2000L
  for (age in c(48L, 70L)) {
    for (ulcer in 0:1) {
      for (arm in c(1L, 0L)) {
        day <- if (age == 70L) 10L else 30L
        n_bleeds <- 2L + ulcer + as.integer(arm == 1L)
        for (r in seq_len(8L)) {
          person_id <- person_id + 1L
          has_bleed <- r <= n_bleeds
          row_index <- row_index + 1L
          rows[[row_index]] <- data.frame(
            person_id = as.character(person_id),
            cohort_definition_id = if (arm == 1L) 1L else 2L,
            index_date = as.Date("2020-01-01"),
            year_of_birth = 2020L - age,
            obs_end_offset = day,
            death_offset = NA_integer_,
            bleed_offset = if (has_bleed) day else NA_integer_,
            spell_style = "single",
            stringsAsFactors = FALSE
          )
          rows[[row_index]]$raw_gi_offsets <- list(
            if (has_bleed) as.integer(day) else integer(0)
          )
          rows[[row_index]]$raw_ulcer_offsets <- list(
            if (ulcer == 1L) -60L else integer(0)
          )
        }
      }
    }
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

risk_set_collinearity_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 3000L
  for (age in c(50L, 70L)) {
    for (arm in c(1L, 0L)) {
      for (ulcer in 0:1) {
        for (r in seq_len(4L)) {
          person_id <- person_id + 1L
          if (age == 70L) {
            obs_end_offset <- 5L
            bleed_offset <- NA_integer_
            raw_gi_offsets <- integer(0)
          } else if (r <= 2L) {
            bleed_day <- if (r == 1L) 20L else 30L
            obs_end_offset <- bleed_day
            bleed_offset <- bleed_day
            raw_gi_offsets <- as.integer(bleed_day)
          } else {
            obs_end_offset <- 40L
            bleed_offset <- NA_integer_
            raw_gi_offsets <- integer(0)
          }
          row_index <- row_index + 1L
          rows[[row_index]] <- data.frame(
            person_id = as.character(person_id),
            cohort_definition_id = if (arm == 1L) 1L else 2L,
            index_date = as.Date("2020-01-01"),
            year_of_birth = 2020L - age,
            obs_end_offset = obs_end_offset,
            death_offset = NA_integer_,
            bleed_offset = bleed_offset,
            spell_style = "single",
            stringsAsFactors = FALSE
          )
          rows[[row_index]]$raw_gi_offsets <- list(raw_gi_offsets)
          rows[[row_index]]$raw_ulcer_offsets <- list(
            if (ulcer == 1L) -60L else integer(0)
          )
        }
      }
    }
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

independent_breslow_profile_drop <- function(beta1, X, time, status, ll_hat) {
  X <- as.matrix(X)
  p <- ncol(X)
  df <- data.frame(
    time = as.numeric(time),
    status = as.integer(status),
    stringsAsFactors = FALSE
  )
  for (j in seq_len(p)) {
    df[[paste0("x_", j)]] <- as.numeric(X[, j])
  }
  if (p == 1L) {
    fit <- survival::coxph(
      survival::Surv(time, status) ~ offset(beta1 * x_1),
      data = df,
      ties = "breslow"
    )
    profile_ll <- fit$loglik[[1L]]
  } else {
    rhs <- c(
      paste0("x_", seq_len(p)[-1L]),
      "offset(beta1 * x_1)"
    )
    profile_formula <- stats::as.formula(
      paste("survival::Surv(time, status) ~", paste(rhs, collapse = " + ")),
      env = environment()
    )
    captured_warnings <- character(0)
    fit <- withCallingHandlers(
      survival::coxph(
        profile_formula,
        data = df,
        ties = "breslow",
        control = survival::coxph.control(eps = 1e-09, iter.max = 50L)
      ),
      warning = function(w) {
        captured_warnings <<- c(captured_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(captured_warnings) > 0L) {
      stop(paste0(
        "Independent Breslow profile fit emitted warning(s): ",
        paste(captured_warnings, collapse = "; "), "."
      ), call. = FALSE)
    }
    profile_ll <- fit$loglik[[2L]]
  }
  as.numeric(ll_hat - profile_ll)
}

fixture_payload_subset <- function(study, keep) {
  modified <- study
  population <- study$population[keep, , drop = FALSE]
  attr(population, "metaData") <- attr(study$population, "metaData")
  modified$population <- population
  arm_summary <- study$arm_summary
  for (index in seq_len(nrow(arm_summary))) {
    treatment_value <- as.numeric(arm_summary$arm[[index]] == "celecoxib")
    in_arm <- as.numeric(population$treatment) == treatment_value
    n_at_risk <- as.integer(sum(in_arm))
    n_events <- as.integer(
      sum(in_arm & as.integer(population$outcomeCount) == 1L)
    )
    arm_summary$n_prepared[[index]] <- n_at_risk
    arm_summary$n_ingested[[index]] <- n_at_risk
    arm_summary$n_zero_days_at_risk[[index]] <- 0L
    arm_summary$n_at_risk[[index]] <- n_at_risk
    arm_summary$n_events[[index]] <- n_events
  }
  modified$arm_summary <- arm_summary
  modified
}

run_nsaid_outcome_model_checks <- function() {
  required_packages <- c(
    "CohortMethod", "Cyclops", "Andromeda", "DBI", "duckdb", "dplyr",
    "survival"
  )
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages) > 0L) {
    stop(
      paste0(
        "Missing required package(s): ",
        paste(missing_packages, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  scratch_root <- tempfile("nsaid-outcome-models-")
  dir.create(scratch_root, mode = "0700")
  Sys.chmod(scratch_root, mode = "0700")
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)
  old_options <- options(errorReportFileLocation = scratch_root)
  on.exit(options(old_options), add = TRUE)

  subjects <- outcome_fixture_subjects()
  zero_person_ids <- subjects$person_id[subjects$obs_end_offset == 0L]
  derived <- fixture_env$fixture_derived(subjects)
  retained <- derived$available_follow_up_end_date > derived$index_date
  events <- !is.na(derived$recorded_gi_bleed_date)
  assert_true(
    nrow(subjects) == 130L &&
      all(format(subjects$index_date, "%Y") == "2020") &&
      all(subjects$spell_style == "single") &&
      length(zero_person_ids) == 2L &&
      sum(retained) == 128L &&
      all(as.integer(table(
        derived$cohort_definition_id[retained]
      )) == 64L) &&
      sum(
        retained & events & derived$cohort_definition_id == 1L
      ) == 30L &&
      sum(
        retained & events & derived$cohort_definition_id == 2L
      ) == 20L &&
      all(as.integer(table(
        derived$cohort_definition_id[!retained]
      )) == 1L) &&
      any(
        subjects$obs_end_offset > 0L & subjects$obs_end_offset < 365L &
          is.na(subjects$bleed_offset)
      ),
    "Fixture generator must produce 64 at-risk subjects and 30/20 events per arm with one zero-time row per arm."
  )

  graph <- build_review_causal_graph()
  db_path <- file.path(scratch_root, "fixture.duckdb")
  create_fixture_db(db_path = db_path, subjects = subjects)
  Sys.chmod(db_path, mode = "0444")
  source_hash_before <- source_md5(db_path)
  source_snapshot_before <- read_source_snapshot(db_path)

  main_result <- with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    run = function(study) {
      assert_true(
        isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)) &&
          !is.null(attr(study$population, "metaData")),
        "Fixture callback must receive a live handle and population metadata."
      )

      planned <- resolve_nsaid_cox_covariates(study)
      age_id <- as.integer(study$covariate_map$covariate_id[
        study$covariate_map$node == "Age at initiation"
      ])
      ulcer_id <- as.integer(study$covariate_map$covariate_id[
        study$covariate_map$node == "Recorded prior peptic ulcer disease"
      ])
      expected_ids <- c(age = age_id, prior_ulcer = ulcer_id)
      assert_true(
        length(age_id) == 1L && length(ulcer_id) == 1L &&
          age_id != ulcer_id && is.integer(planned) &&
          length(planned) == 2L &&
          identical(names(planned), c("age", "prior_ulcer")) &&
          identical(unname(planned), unname(expected_ids)),
        "resolve_nsaid_cox_covariates() must return the two named planned integer IDs."
      )

      cohorts <- as.data.frame(
        dplyr::collect(study$cohort_method_data$cohorts)
      )
      covariates <- as.data.frame(
        dplyr::collect(study$cohort_method_data$covariates)
      )
      population <- as.data.frame(study$population)
      zero_rows <- cohorts[
        cohorts$personId %in% zero_person_ids, , drop = FALSE
      ]
      assert_true(
        nrow(population) == 128L && !anyDuplicated(population$rowId) &&
          nrow(zero_rows) == 2L &&
          !any(zero_rows$rowId %in% population$rowId),
        "Zero-time fixture rows must be excluded from the fitted population."
      )

      age_rows <- covariates[covariates$covariateId == age_id, , drop = FALSE]
      ulcer_rows <- covariates[
        covariates$covariateId == ulcer_id, , drop = FALSE
      ]
      reference_data <- data.frame(
        treatment = as.numeric(population$treatment),
        survivalTime = as.numeric(population$survivalTime),
        outcomeCount = as.integer(population$outcomeCount),
        age = age_rows$covariateValue[
          match(population$rowId, age_rows$rowId)
        ],
        prior_ulcer = as.integer(
          population$rowId %in%
            ulcer_rows$rowId[ulcer_rows$covariateValue == 1]
        ),
        stringsAsFactors = FALSE
      )
      assert_true(
        !anyDuplicated(age_rows$rowId) && all(ulcer_rows$covariateValue == 1) &&
          !anyNA(reference_data) &&
          all(is.finite(reference_data$age)) &&
          length(unique(reference_data$age)) > 1L &&
          length(unique(reference_data$prior_ulcer)) == 2L,
        "Fixture covariates must align to the population by rowId and vary."
      )

      adjusted_reference <- survival::coxph(
        survival::Surv(survivalTime, outcomeCount) ~
          treatment + age + prior_ulcer,
        data = reference_data,
        ties = "breslow"
      )
      crude_reference <- survival::coxph(
        survival::Surv(survivalTime, outcomeCount) ~ treatment,
        data = reference_data,
        ties = "breslow"
      )
      reference_log_hr <- c(
        stats::coef(adjusted_reference)[["treatment"]],
        stats::coef(crude_reference)[["treatment"]]
      )
      assert_true(
        all(c("treatment", "age", "prior_ulcer") %in%
          names(stats::coef(adjusted_reference))) &&
          all(is.finite(reference_log_hr)),
        "Independent Breslow Cox references must estimate finite treatment terms."
      )

      result <- fit_nsaid_outcome_models(study)
      expected_columns <- c(
        "model", "hazard_ratio", "ci_95_lower", "ci_95_upper",
        "celecoxib_n", "celecoxib_events", "comparator_n",
        "comparator_events"
      )
      assert_true(
        is.list(result) &&
          identical(names(result), c("estimates", "arm_summary")) &&
          is.data.frame(result$estimates) &&
          identical(names(result$estimates), expected_columns) &&
          nrow(result$estimates) == 2L &&
          identical(result$estimates$model, c("Adjusted", "Crude")),
        "fit_nsaid_outcome_models() must return two ordered estimate rows with the planned schema."
      )
      estimates <- result$estimates
      assert_true(
        is.character(estimates$model) &&
          all(vapply(
            estimates[c("hazard_ratio", "ci_95_lower", "ci_95_upper")],
            is.double, logical(1)
          )) &&
          all(vapply(
            estimates[c(
              "celecoxib_n", "celecoxib_events", "comparator_n",
              "comparator_events"
            )],
            is.integer, logical(1)
          )),
        "Estimate columns must use the planned double and integer types."
      )
      assert_true(
        is.data.frame(result$arm_summary) &&
          nrow(result$arm_summary) == 2L &&
          identical(result$arm_summary, study$arm_summary),
        "fit_nsaid_outcome_models() must return the original Task 006 arm summary."
      )

      celecoxib_row <- result$arm_summary[
        result$arm_summary$cohort_definition_id == 1L, , drop = FALSE
      ]
      comparator_row <- result$arm_summary[
        result$arm_summary$cohort_definition_id == 2L, , drop = FALSE
      ]
      expected_counts <- c(
        celecoxib_n = celecoxib_row$n_at_risk[[1L]],
        celecoxib_events = celecoxib_row$n_events[[1L]],
        comparator_n = comparator_row$n_at_risk[[1L]],
        comparator_events = comparator_row$n_events[[1L]]
      )
      for (column in names(expected_counts)) {
        assert_true(
          all(estimates[[column]] == expected_counts[[column]]),
          sprintf(
            "Estimate column %s must match arm_summary for both models.",
            column
          )
        )
      }
      assert_true(
        all(unname(expected_counts) == c(64, 30, 64, 20)),
        "Fixture arm_summary must reconcile to 64 at-risk subjects and 30/20 events."
      )
      assert_true(
        all(is.finite(as.matrix(estimates[c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper"
        )]))) &&
          all(estimates$hazard_ratio > 0) &&
          all(estimates$ci_95_lower > 0) &&
          all(estimates$ci_95_upper > 0) &&
          all(estimates$ci_95_lower < estimates$hazard_ratio) &&
          all(estimates$hazard_ratio < estimates$ci_95_upper),
        "Hazard ratios and profile intervals must be finite, positive and ordered around the estimate."
      )

      observed_log_hr <- log(estimates$hazard_ratio)
      max_difference <- max(abs(observed_log_hr - reference_log_hr))
      assert_true(
        all(is.finite(observed_log_hr)) &&
          max_difference <= 2e-05,
        sprintf(
          "Production treatment log HRs must agree with survival::coxph Breslow references within 2e-05 (max difference %.6g).",
          max_difference
        )
      )

      assert_true(
        anyDuplicated(
          population$survivalTime[population$outcomeCount == 1L]
        ) > 0L,
        "The 128-person fixture must contain tied event times for profile-likelihood CI cutoff parity."
      )
      target_profile_drop <- 0.5 * stats::qchisq(0.95, df = 1)
      profile_X <- cbind(
        treatment = reference_data$treatment,
        age = (reference_data$age - mean(reference_data$age)) /
          stats::sd(reference_data$age),
        prior_ulcer = reference_data$prior_ulcer
      )
      profile_specs <- list(
        list(
          name = "Adjusted lower",
          beta1 = log(estimates$ci_95_lower[estimates$model == "Adjusted"]),
          X = profile_X,
          ll_hat = adjusted_reference$loglik[[2L]]
        ),
        list(
          name = "Adjusted upper",
          beta1 = log(estimates$ci_95_upper[estimates$model == "Adjusted"]),
          X = profile_X,
          ll_hat = adjusted_reference$loglik[[2L]]
        ),
        list(
          name = "Crude lower",
          beta1 = log(estimates$ci_95_lower[estimates$model == "Crude"]),
          X = profile_X[, "treatment", drop = FALSE],
          ll_hat = crude_reference$loglik[[2L]]
        ),
        list(
          name = "Crude upper",
          beta1 = log(estimates$ci_95_upper[estimates$model == "Crude"]),
          X = profile_X[, "treatment", drop = FALSE],
          ll_hat = crude_reference$loglik[[2L]]
        )
      )
      profile_residuals <- vapply(profile_specs, function(spec) {
        drop <- independent_breslow_profile_drop(
          beta1 = spec$beta1,
          X = spec$X,
          time = reference_data$survivalTime,
          status = reference_data$outcomeCount,
          ll_hat = spec$ll_hat
        )
        abs(drop - target_profile_drop)
      }, numeric(1))
      assert_true(
        all(is.finite(profile_residuals)) &&
          all(profile_residuals <= 5e-3),
        sprintf(
          "All four tied-event treatment profile-likelihood CI endpoints must satisfy the independent Breslow cutoff within 5e-3 (max residual %.6g).",
          max(profile_residuals)
        )
      )

      no_arm_population <- study$population
      no_arm_population$outcomeCount[
        no_arm_population$treatment == 0
      ] <- 0L
      attr(no_arm_population, "metaData") <-
        attr(study$population, "metaData")
      no_arm_summary <- study$arm_summary
      no_arm_summary$n_events[
        no_arm_summary$cohort_definition_id == 2L
      ] <- 0L
      no_arm_study <- study
      no_arm_study$population <- no_arm_population
      no_arm_study$arm_summary <- no_arm_summary
      no_arm_error <- expect_error_matching(
        fit_nsaid_outcome_models(no_arm_study),
        pattern = "event",
        message = "Pre-fit validation must reject an arm with no events.",
        mentions = "event"
      )
      assert_true(
        grepl(
          "comparator|non[_-]?selective|arm[[:space:]]*2|cohort[_-]?definition[[:space:]]*2",
          no_arm_error,
          ignore.case = TRUE
        ),
        "No-event pre-fit error must identify the affected comparator arm."
      )

      ulcer_positive_ids <- covariates$rowId[
        covariates$covariateId == ulcer_id &
          covariates$covariateValue == 1
      ]
      absent_study <- fixture_payload_subset(
        study = study,
        keep = !(study$population$rowId %in% ulcer_positive_ids)
      )
      constant_study <- fixture_payload_subset(
        study = study,
        keep = study$population$rowId %in% ulcer_positive_ids
      )
      for (case in list(
        list(label = "absent", payload = absent_study),
        list(label = "constant", payload = constant_study)
      )) {
        retained_covariates <- covariates[
          covariates$rowId %in% case$payload$population$rowId, ,
          drop = FALSE
        ]
        retained_ages <- retained_covariates$covariateValue[
          retained_covariates$covariateId == age_id
        ]
        assert_true(
          all(case$payload$arm_summary$n_at_risk > 0L) &&
            all(case$payload$arm_summary$n_events > 0L) &&
            length(unique(retained_ages)) > 1L &&
            all(is.finite(retained_ages)),
          sprintf(
            "The %s-ulcer pre-fit payload must keep arms, events and age variation intact.",
            case$label
          )
        )
        ulcer_error <- expect_error_matching(
          fit_nsaid_outcome_models(case$payload),
          pattern = "ulcer",
          message = sprintf(
            "Pre-fit validation must reject a %s-ulcer covariate.",
            case$label
          ),
          mentions = "ulcer"
        )
        assert_true(
          grepl(
            "var|constant|degenerate|level|event|both|same",
            ulcer_error,
            ignore.case = TRUE
          ),
          sprintf(
            "The %s-ulcer error must explain the missing adjustment variation.",
            case$label
          )
        )
      }

      known_args <- CohortMethod::createFitOutcomeModelArgs(
        modelType = "cox",
        stratified = FALSE,
        inversePtWeighting = FALSE,
        bootstrapCi = FALSE,
        profileBounds = NULL,
        prior = Cyclops::createPrior(
          priorType = "none",
          useCrossValidation = FALSE
        ),
        control = Cyclops::createControl(
          threads = 1L,
          tolerance = 2e-07,
          noiseLevel = "quiet"
        )
      )
      known_args$useCovariates <- TRUE
      known_args$includeCovariateIds <- unname(planned)
      known_fit <- CohortMethod::fitOutcomeModel(
        population = study$population,
        cohortMethodData = study$cohort_method_data,
        fitOutcomeModelArgs = known_args
      )
      assert_true(
        identical(known_fit$outcomeModelStatus, "OK"),
        "Known direct CohortMethod fit must succeed for validator checks."
      )
      good_row <- summarize_nsaid_cox_fit(
        model = known_fit,
        label = "Adjusted",
        expected_covariate_ids = unname(planned),
        arm_summary = study$arm_summary
      )
      assert_true(
        is.data.frame(good_row) && nrow(good_row) == 1L &&
          identical(names(good_row), expected_columns) &&
          identical(good_row$model, "Adjusted") &&
          all(is.finite(as.matrix(good_row[c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper"
          )]))) &&
          good_row$ci_95_lower < good_row$hazard_ratio &&
          good_row$hazard_ratio < good_row$ci_95_upper,
        "summarize_nsaid_cox_fit() must summarize a known valid fit."
      )

      bad_status <- known_fit
      bad_status$outcomeModelStatus <- "FAILED"
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_status,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "FAILED",
        message = "summarize_nsaid_cox_fit() must reject a non-OK model status.",
        mentions = c("FAILED", "64", "30", "20")
      )

      bad_terms <- known_fit
      term_names <- names(bad_terms$outcomeModelCoefficients)
      keep_terms <- term_names != as.character(ulcer_id)
      assert_true(
        any(keep_terms) && !all(keep_terms),
        "Known valid fit must include the planned ulcer coefficient term."
      )
      bad_terms$outcomeModelCoefficients <-
        bad_terms$outcomeModelCoefficients[keep_terms]
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_terms,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "missing|unexpected|term|coefficient|covariate|expected",
        message = "summarize_nsaid_cox_fit() must reject a model missing a planned term.",
        mentions = character(0)
      )

      bad_treatment_id <- known_fit
      old_treatment_id <- as.character(
        bad_treatment_id$outcomeModelTreatmentVarId
      )
      bad_treatment_id$outcomeModelTreatmentVarId <- as.numeric(age_id)
      bad_treatment_id$outcomeModelCoefficients <-
        bad_treatment_id$outcomeModelCoefficients[
          names(bad_treatment_id$outcomeModelCoefficients) != old_treatment_id
        ]
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_treatment_id,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "treatment|term|coefficient|covariate|duplicate|distinct|name|estimate|match",
        message = "summarize_nsaid_cox_fit() must reject a treatment ID colliding with an adjustment term.",
        mentions = character(0)
      )

      bad_interval <- known_fit
      treatment_estimate <- known_fit$outcomeModelTreatmentEstimate
      treatment_estimate$logLb95 <- treatment_estimate$logRr + 0.5
      treatment_estimate$logUb95 <- treatment_estimate$logRr - 0.5
      bad_interval$outcomeModelTreatmentEstimate <- treatment_estimate
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_interval,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "confid|interval|bound|order|finite|inside|estimate",
        message = "summarize_nsaid_cox_fit() must reject an invalid confidence interval.",
        mentions = character(0)
      )

      main_effects <- known_fit$outcomeModelmainEffectEstimates
      assert_true(
        is.data.frame(main_effects) && nrow(main_effects) >= 1L,
        "Known direct CohortMethod fit must include nuisance main-effect estimates."
      )
      first_main_covariate_id <- as.character(main_effects$covariateId[[1L]])
      bad_nuisance_interval <- known_fit
      bad_nuisance_interval$outcomeModelmainEffectEstimates$logUb95[[1L]] <- Inf
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_nuisance_interval,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "non-finite|missing|bound|interval|finite",
        message = "summarize_nsaid_cox_fit() must reject a non-finite nuisance main-effect interval bound.",
        mentions = c(first_main_covariate_id, "logUb95", "bound")
      )

      design <- .extract_nsaid_cox_design(study)
      adjusted_production_reference <- .fit_breslow_cox_reference(
        X = design$X_std,
        time = design$time,
        status = design$status,
        label = "Adjusted"
      )
      adjusted_production_reference$planned_ids <- design$planned_ids
      adjusted_production_reference$age_sd <- design$age_sd
      adjusted_production_reference$age_max <- design$age_max
      corrupted_treatment_ci <- known_fit
      corrupted_log_rr <-
        corrupted_treatment_ci$outcomeModelTreatmentEstimate$logRr
      corrupted_treatment_ci$outcomeModelTreatmentEstimate$logUb95 <-
        corrupted_log_rr + 10
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = corrupted_treatment_ci,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary,
          reference = adjusted_production_reference
        ),
        pattern = "profile-likelihood|cutoff",
        message = "summarize_nsaid_cox_fit() must reject an ordered but corrupted treatment CI citing the profile-likelihood cutoff.",
        mentions = c("upper", "profile")
      )

      result
    }
  )

  script_path <- file.path(
    getwd(), "scripts", "fit-nsaid-outcome-models.R"
  )
  stdout_file <- file.path(scratch_root, "cli-stdout.txt")
  stderr_file <- file.path(scratch_root, "cli-stderr.txt")
  cli_status <- system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = c(shQuote(script_path), shQuote(db_path)),
    stdout = stdout_file,
    stderr = stderr_file
  )
  cli_stdout <- paste(readLines(stdout_file, warn = FALSE), collapse = "\n")
  cli_stderr <- paste(readLines(stderr_file, warn = FALSE), collapse = "\n")
  assert_true(
    isTRUE(cli_status == 0L),
    sprintf(
      "CLI failed on the fixture (status %s): %s %s",
      cli_status, cli_stdout, cli_stderr
    )
  )
  assert_true(
    grepl("Adjusted", cli_stdout, fixed = TRUE) &&
      grepl("Crude", cli_stdout, fixed = TRUE) &&
      grepl("\\b64\\b", cli_stdout, perl = TRUE) &&
      grepl("\\b30\\b", cli_stdout, perl = TRUE) &&
      grepl("\\b20\\b", cli_stdout, perl = TRUE) &&
      grepl("95\\s*%", cli_stdout, perl = TRUE),
    "CLI stdout must print both model labels, arm counts/events and a 95% interval."
  )
  cli_numbers <- as.numeric(
    regmatches(
      cli_stdout,
      gregexpr("-?[0-9]+(?:\\.[0-9]+)?", cli_stdout, perl = TRUE)
    )[[1L]]
  )
  expected_printed <- as.numeric(as.matrix(
    main_result$estimates[c(
      "hazard_ratio", "ci_95_lower", "ci_95_upper"
    )]
  ))
  assert_true(
    length(cli_numbers) > 0L &&
      all(vapply(
        expected_printed,
        function(value) any(abs(cli_numbers - value) <= 0.01),
        logical(1)
      )),
    "CLI stdout must include both hazard ratios and their 95% interval bounds."
  )

  assert_true(
    identical(source_md5(db_path), source_hash_before) &&
      identical(read_source_snapshot(db_path), source_snapshot_before) &&
      !file.exists(paste0(db_path, ".wal")),
    "Fixture database bytes, tables and no-WAL state must remain unchanged."
  )
  assert_true(
    !("dag_study_cdm" %in% source_snapshot_before$schemas) &&
      !any(grepl(
        "^dag_study_cdm\\.|^results\\.dag_gi_bleed_outcome$",
        source_snapshot_before$tables
      )),
    "Fixture source must not contain staged schema or endpoint table."
  )

  collinear_subjects <- risk_set_collinearity_fixture_subjects()
  assert_true(
    nrow(collinear_subjects) == 32L &&
      sum(!is.na(collinear_subjects$bleed_offset)) == 8L,
    "Risk-set collinearity fixture must contain 32 subjects and 8 events."
  )
  collinear_db_path <- file.path(scratch_root, "risk-set-collinear.duckdb")
  create_fixture_db(db_path = collinear_db_path, subjects = collinear_subjects)
  Sys.chmod(collinear_db_path, mode = "0444")
  collinear_hash_before <- source_md5(collinear_db_path)
  with_nsaid_study_population(
    graph = graph,
    db_path = collinear_db_path,
    run = function(study) {
      population <- as.data.frame(study$population)
      covariates <- as.data.frame(
        dplyr::collect(study$cohort_method_data$covariates)
      )
      age_id <- as.integer(study$covariate_map$covariate_id[
        study$covariate_map$node == "Age at initiation"
      ])
      ulcer_id <- as.integer(study$covariate_map$covariate_id[
        study$covariate_map$node == "Recorded prior peptic ulcer disease"
      ])
      age_rows <- covariates[
        covariates$covariateId == age_id, , drop = FALSE
      ]
      ulcer_rows <- covariates[
        covariates$covariateId == ulcer_id, , drop = FALSE
      ]
      ages <- age_rows$covariateValue[
        match(population$rowId, age_rows$rowId)
      ]
      ulcer <- as.integer(
        population$rowId %in%
          ulcer_rows$rowId[ulcer_rows$covariateValue == 1]
      )
      design <- cbind(
        intercept = 1,
        treatment = as.numeric(population$treatment),
        age = ages,
        prior_ulcer = ulcer
      )
      assert_true(
        nrow(population) == 32L &&
          sum(population$outcomeCount == 1L) == 8L &&
          all(study$arm_summary$n_events > 0L) &&
          any(population$outcomeCount == 1L & ulcer == 0L) &&
          any(population$outcomeCount == 1L & ulcer == 1L) &&
          length(unique(ages)) > 1L &&
          qr(design)$rank == ncol(design),
        "Risk-set collinearity fixture must pass overall rank, arm/event and covariate variation checks."
      )
      expect_error_matching(
        resolve_nsaid_cox_covariates(study),
        pattern = "risk-set|information",
        message = "resolve_nsaid_cox_covariates() must reject age that is constant within every event risk set.",
        mentions = c("age", "risk-set", "information")
      )
      expect_error_matching(
        fit_nsaid_outcome_models(study),
        pattern = "risk-set|information",
        message = "fit_nsaid_outcome_models() must reject age that is constant within every event risk set.",
        mentions = c("Adjusted", "age", "risk-set", "information")
      )
      invisible(NULL)
    }
  )
  assert_true(
    identical(source_md5(collinear_db_path), collinear_hash_before) &&
      !file.exists(paste0(collinear_db_path, ".wal")),
    "Risk-set collinearity fixture database bytes and no-WAL state must remain unchanged."
  )

  separation_subjects <- age_separation_fixture_subjects()
  assert_true(
    nrow(separation_subjects) == 64L &&
      sum(
        separation_subjects$arm == "celecoxib" &
          !is.na(separation_subjects$bleed_offset)
      ) == 14L &&
      sum(
        separation_subjects$arm == "non_selective_nsaid" &
          !is.na(separation_subjects$bleed_offset)
      ) == 10L,
    "Age-separation fixture must contain 64 subjects and 14/10 events."
  )
  separation_db_path <- file.path(scratch_root, "age-separation.duckdb")
  create_fixture_db(db_path = separation_db_path, subjects = separation_subjects)
  Sys.chmod(separation_db_path, mode = "0444")
  separation_hash_before <- source_md5(separation_db_path)
  separation_snapshot_before <- read_source_snapshot(separation_db_path)
  with_nsaid_study_population(
    graph = graph,
    db_path = separation_db_path,
    run = function(study) {
      population <- as.data.frame(study$population)
      covariates <- as.data.frame(
        dplyr::collect(study$cohort_method_data$covariates)
      )
      age_id <- as.integer(study$covariate_map$covariate_id[
        study$covariate_map$node == "Age at initiation"
      ])
      ulcer_id <- as.integer(study$covariate_map$covariate_id[
        study$covariate_map$node == "Recorded prior peptic ulcer disease"
      ])
      age_rows <- covariates[
        covariates$covariateId == age_id, , drop = FALSE
      ]
      ulcer_rows <- covariates[
        covariates$covariateId == ulcer_id, , drop = FALSE
      ]
      ages <- age_rows$covariateValue[
        match(population$rowId, age_rows$rowId)
      ]
      ulcer <- as.integer(
        population$rowId %in%
          ulcer_rows$rowId[ulcer_rows$covariateValue == 1]
      )
      design <- cbind(
        intercept = 1,
        treatment = as.numeric(population$treatment),
        age = ages,
        prior_ulcer = ulcer
      )
      assert_true(
        nrow(population) == 64L &&
          sum(population$treatment == 1L) == 32L &&
          sum(population$treatment == 0L) == 32L &&
          sum(
            population$treatment == 1L & population$outcomeCount == 1L
          ) == 14L &&
          sum(
            population$treatment == 0L & population$outcomeCount == 1L
          ) == 10L &&
          any(population$outcomeCount == 1L & ulcer == 0L) &&
          any(population$outcomeCount == 1L & ulcer == 1L) &&
          length(unique(ages)) == 2L &&
          length(unique(ulcer)) == 2L &&
          length(unique(population$treatment)) == 2L &&
          qr(design)$rank == 4L,
        "Age-separation fixture must satisfy all old pre-fit checks before finite-MLE validation."
      )
      expect_error_matching(
        fit_nsaid_outcome_models(study),
        pattern = "separat|monotone|infinite|identif",
        message = "fit_nsaid_outcome_models() must reject the review.md risk-set age-separation fixture with an actionable error.",
        mentions = c("Adjusted", "age")
      )
      invisible(NULL)
    }
  )
  assert_true(
    identical(source_md5(separation_db_path), separation_hash_before) &&
      identical(
        read_source_snapshot(separation_db_path),
        separation_snapshot_before
      ) &&
      !file.exists(paste0(separation_db_path, ".wal")),
    "Age-separation fixture database bytes, tables and no-WAL state must remain unchanged."
  )

  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_nsaid_outcome_model_checks()
  cat("NSAID outcome model checks passed.\n")
}
