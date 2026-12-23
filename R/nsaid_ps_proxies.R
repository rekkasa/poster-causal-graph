# Construct strictly pre-index OMOP proxy covariates, enforce forbidden-covariate
# guards, and fit the propensity-score models for the NSAID study population.
#
# Sourcing this file has no execution side effects.

.ps_abort <- function(format, ...) {
  stop(sprintf(format, ...), call. = FALSE)
}

.ps_core_format_value <- function(value) {
  if (length(value) == 0L) {
    return("NA")
  }
  if (length(value) > 1L) {
    rendered <- vapply(
      value,
      function(element) .ps_core_format_value(element),
      character(1)
    )
    return(paste(rendered, collapse = ", "))
  }
  if (is.numeric(value) && is.nan(value)) {
    return("NaN")
  }
  if (is.na(value)) {
    return("NA")
  }
  if (inherits(value, "Date")) {
    return(format(value, "%Y-%m-%d"))
  }
  if (is.numeric(value)) {
    return(format(value, trim = TRUE, scientific = FALSE))
  }
  as.character(value)
}

.ps_core_require_columns <- function(data, required, label) {
  if (!is.data.frame(data)) {
    .ps_abort("%s must be a data.frame.", label)
  }
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0L) {
    .ps_abort(
      "%s is missing required column(s): %s.",
      label,
      paste(missing_columns, collapse = ", ")
    )
  }
  invisible(TRUE)
}

.ps_core_coerce_dates <- function(values, label) {
  if (inherits(values, "Date")) {
    result <- as.Date(values)
  } else if (inherits(values, "POSIXt")) {
    result <- as.Date(values)
  } else if (is.character(values)) {
    result <- suppressWarnings(as.Date(values))
  } else {
    .ps_abort("%s must be a Date vector.", label)
  }
  if (length(result) != length(values) || anyNA(result)) {
    .ps_abort("%s must contain valid nonmissing dates.", label)
  }
  result
}

.ps_core_match_pattern <- function(values, pattern) {
  text <- as.character(values)
  matches <- rep(FALSE, length(text))
  present <- !is.na(text)
  if (any(present)) {
    matches[present] <- grepl(
      pattern,
      text[present],
      ignore.case = TRUE,
      perl = TRUE
    )
  }
  matches
}

.ps_core_bad_window <- function(covariate_names) {
  text <- as.character(covariate_names)
  window_pattern <- "through\\s+([+-]?[0-9]+)\\s+(days|concept_count)"
  for (index in seq_along(text)) {
    if (is.na(text[[index]]) || !nzchar(text[[index]])) {
      next
    }
    matches <- regmatches(
      text[[index]],
      gregexpr(
        window_pattern,
        text[[index]],
        ignore.case = TRUE,
        perl = TRUE
      )
    )[[1L]]
    if (length(matches) == 0L) {
      next
    }
    for (match_text in matches) {
      number_text <- sub(
        "^through\\s+([+-]?[0-9]+)\\s+(?:days|concept_count)$",
        "\\1",
        match_text,
        ignore.case = TRUE,
        perl = TRUE
      )
      value <- suppressWarnings(as.numeric(number_text))
      if (!is.na(value) && is.finite(value) && value > -1) {
        unit <- if (grepl("concept_count", match_text, ignore.case = TRUE)) {
          "concept_count"
        } else {
          "days"
        }
        return(list(
          index = index,
          value = .ps_core_format_value(value),
          unit = unit
        ))
      }
    }
  }
  NULL
}

.ps_core_normalize_raw_status <- function(status) {
  if (is.null(status) || length(status) == 0L) {
    return(NA_character_)
  }
  status_values <- tryCatch(
    as.character(status),
    error = function(error) character(0)
  )
  if (length(status_values) == 0L) {
    return(NA_character_)
  }
  non_missing <- status_values[!is.na(status_values)]
  if (length(non_missing) == 0L) {
    return(NA_character_)
  }
  if (length(status_values) == 1L) {
    return(unname(non_missing))
  }
  paste(non_missing, collapse = ", ")
}

.ps_core_balance_temp_table_names <- function() {
  c("tempCohorts", "tempCohortsAfterMatching", "w", "overallW", "sumWSqr")
}

.ps_core_balance_table_names <- function(cohort_method_data) {
  if (is.null(cohort_method_data)) {
    return(character(0))
  }
  tryCatch(
    as.character(DBI::dbListTables(cohort_method_data)),
    error = function(error) {
      .ps_abort(
        "Could not snapshot cohortMethodData table names before covariate balance: %s",
        conditionMessage(error)
      )
    }
  )
}

.ps_core_cleanup_balance_tables <- function(
    cohort_method_data, before_names, preserved_tables) {
  errors <- character(0)
  current_names <- tryCatch(
    as.character(DBI::dbListTables(cohort_method_data)),
    error = function(error) {
      errors <<- c(
        errors,
        sprintf(
          "could not list borrowed cohortMethodData tables during cleanup: %s",
          conditionMessage(error)
        )
      )
      NULL
    }
  )
  if (!is.null(current_names)) {
    reserved_names <- .ps_core_balance_temp_table_names()
    introduced_names <- setdiff(current_names, before_names)
    removable_names <- introduced_names[
      introduced_names %in% reserved_names |
        grepl("^dbplyr_tmp_", introduced_names)
    ]
    for (name in removable_names) {
      tryCatch(
        {
          cohort_method_data[[name]] <- NULL
        },
        error = function(error) {
          errors <<- c(
            errors,
            sprintf(
              "failed to remove temporary table '%s': %s",
              name, conditionMessage(error)
            )
          )
        }
      )
    }
  }
  for (name in names(preserved_tables)) {
    saved <- preserved_tables[[name]]
    current_names_now <- tryCatch(
      as.character(DBI::dbListTables(cohort_method_data)),
      error = function(error) NULL
    )
    if (!is.null(current_names_now) && name %in% current_names_now) {
      tryCatch(
        {
          cohort_method_data[[name]] <- NULL
        },
        error = function(error) NULL
      )
    }
    restore_error <- tryCatch(
      {
        cohort_method_data[[name]] <- saved
        NULL
      },
      error = function(error) error
    )
    if (!is.null(restore_error)) {
      errors <- c(
        errors,
        sprintf(
          "failed to restore preexisting table '%s': %s",
          name, conditionMessage(restore_error)
        )
      )
      next
    }
    restored <- tryCatch(
      as.data.frame(dplyr::collect(cohort_method_data[[name]])),
      error = function(error) {
        errors <<- c(
          errors,
          sprintf(
            "failed to verify restored table '%s': %s",
            name, conditionMessage(error)
          )
        )
        NULL
      }
    )
    if (!is.null(restored) && !identical(restored, saved)) {
      diff_text <- paste(
        all.equal(restored, saved, check.attributes = FALSE),
        collapse = "; "
      )
      errors <- c(
        errors,
        sprintf(
          "restored preexisting table '%s' does not match its snapshot: %s",
          name, diff_text
        )
      )
    }
  }
  if (length(errors) > 0L) {
    return(simpleError(
      message = paste(errors, collapse = "; "),
      call = NULL
    ))
  }
  NULL
}

.ps_core_balance_failure <- function(balance_error, cleanup_error) {
  if (!is.null(balance_error) && !is.null(cleanup_error)) {
    condition <- simpleError(
      message = sprintf(
        "Covariate balance failed (%s) and borrowed-table cleanup/restoration also failed (%s).",
        conditionMessage(balance_error),
        conditionMessage(cleanup_error)
      ),
      call = NULL
    )
    attr(condition, "balance_error") <- balance_error
    attr(condition, "cleanup_error") <- cleanup_error
    return(condition)
  }
  if (!is.null(balance_error)) {
    return(balance_error)
  }
  condition <- simpleError(
    message = sprintf(
      "Borrowed-table cleanup/restoration after covariate balance failed: %s",
      conditionMessage(cleanup_error)
    ),
    call = NULL
  )
  attr(condition, "cleanup_error") <- cleanup_error
  condition
}

.ps_core_run_covariate_balance <- function(cohort_method_data, population) {
  before_names <- .ps_core_balance_table_names(cohort_method_data)
  reserved_names <- .ps_core_balance_temp_table_names()
  preserved_names <- intersect(reserved_names, before_names)
  preserved_tables <- list()
  for (name in preserved_names) {
    preserved_tables[[name]] <- tryCatch(
      as.data.frame(dplyr::collect(cohort_method_data[[name]])),
      error = function(error) {
        .ps_abort(
          "Could not preserve preexisting borrowed cohortMethodData table '%s' before covariate balance: %s",
          name,
          conditionMessage(error)
        )
      }
    )
  }
  cleanup_state <- new.env(parent = emptyenv())
  cleanup_state$done <- FALSE
  cleanup_state$error <- NULL
  cleanup_state$surfaced <- FALSE
  cleanup <- function() {
    if (isTRUE(cleanup_state$done)) {
      return(cleanup_state$error)
    }
    cleanup_state$done <- TRUE
    cleanup_state$error <- tryCatch(
      .ps_core_cleanup_balance_tables(
        cohort_method_data = cohort_method_data,
        before_names = before_names,
        preserved_tables = preserved_tables
      ),
      error = function(error) {
        simpleError(
          message = sprintf(
            "unexpected cleanup helper failure: %s",
            conditionMessage(error)
          ),
          call = NULL
        )
      }
    )
    cleanup_state$error
  }
  on.exit(
    {
      cleanup_error <- cleanup()
      if (!is.null(cleanup_error) && !isTRUE(cleanup_state$surfaced)) {
        cleanup_state$surfaced <- TRUE
        stop(cleanup_error)
      }
    },
    add = TRUE
  )
  balance_error <- NULL
  balance <- tryCatch(
    as.data.frame(
      CohortMethod::computeCovariateBalance(
        population = population,
        cohortMethodData = cohort_method_data
      )
    ),
    error = function(error) {
      balance_error <<- error
      NULL
    }
  )
  cleanup_error <- cleanup()
  if (!is.null(balance_error) || !is.null(cleanup_error)) {
    cleanup_state$surfaced <- TRUE
    stop(.ps_core_balance_failure(balance_error, cleanup_error))
  }
  balance
}

.ps_study_nsaid_ingredient_ids <- function() {
  c(1118084L, 1124300L, 1115008L, 1177480L)
}

.ps_default_forbidden_concept_ids <- function() {
  c(
    1118084L, 1124300L, 1115008L, 1177480L,
    19029025L, 40162359L, 19019273L, 19019072L
  )
}

.ps_validate_follow_up_mode <- function(follow_up_mode) {
  allowed_modes <- c("on_treatment", "itt_365")
  if (!is.character(follow_up_mode) ||
      length(follow_up_mode) != 1L ||
      is.na(follow_up_mode) ||
      !(follow_up_mode %in% allowed_modes)) {
    observed <- if (is.character(follow_up_mode) &&
        length(follow_up_mode) == 1L) {
      if (is.na(follow_up_mode)) "NA" else sprintf("'%s'", follow_up_mode)
    } else {
      "<invalid>"
    }
    .ps_abort(
      "Invalid follow_up_mode %s: follow_up_mode must be exactly 'on_treatment' or 'itt_365' (no partial matching).",
      observed
    )
  }
  unname(follow_up_mode)
}

.ps_validate_risk_window_start <- function(risk_window_start) {
  if (is.null(risk_window_start) ||
      !is.numeric(risk_window_start) ||
      length(risk_window_start) != 1L ||
      is.na(risk_window_start) ||
      !is.finite(risk_window_start) ||
      risk_window_start != floor(risk_window_start) ||
      risk_window_start < 1 ||
      risk_window_start > .Machine$integer.max) {
    .ps_abort(
      "Invalid risk_window_start: risk_window_start must be a single finite positive whole number day offset (>= 1)."
    )
  }
  as.integer(unname(risk_window_start))
}

.ps_query_db_nsaid_descendants <- function(connection, cdm_schema) {
  if (length(cdm_schema) != 1L ||
      !is.character(cdm_schema) ||
      is.na(cdm_schema) ||
      !nzchar(cdm_schema)) {
    cdm_schema <- "dag_study_cdm"
  }
  if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", cdm_schema)) {
    .ps_abort(
      "study$cdm_schema must be a simple SQL identifier; observed '%s'.",
      .ps_core_format_value(cdm_schema)
    )
  }
  table_info <- tryCatch(
    DBI::dbGetQuery(
      connection,
      sprintf(
        paste(
          "SELECT COUNT(*) AS n",
          "FROM information_schema.tables",
          "WHERE lower(table_schema) = lower('%s')",
          "AND lower(table_name) = 'concept_ancestor'"
        ),
        cdm_schema
      )
    ),
    error = function(error) {
      .ps_abort(
        "Failed to check whether %s.concept_ancestor exists while resolving dynamic study NSAID descendants: %s",
        cdm_schema,
        conditionMessage(error)
      )
    }
  )
  if (!is.data.frame(table_info) ||
      nrow(table_info) != 1L ||
      ncol(table_info) < 1L) {
    .ps_abort(
      "Could not confirm whether %s.concept_ancestor exists: table metadata query returned an unexpected result.",
      cdm_schema
    )
  }
  table_count <- suppressWarnings(as.numeric(table_info[[1L]][[1L]]))
  if (length(table_count) != 1L ||
      is.na(table_count) ||
      !is.finite(table_count) ||
      table_count < 0 ||
      table_count != floor(table_count)) {
    .ps_abort(
      "Could not confirm whether %s.concept_ancestor exists: table metadata query returned an invalid count.",
      cdm_schema
    )
  }
  if (table_count == 0) {
    return(integer(0L))
  }
  ingredient_ids <- paste(
    as.integer(.ps_study_nsaid_ingredient_ids()),
    collapse = ", "
  )
  descendants_result <- tryCatch(
    DBI::dbGetQuery(
      connection,
      sprintf(
        "SELECT DISTINCT CAST(descendant_concept_id AS INTEGER) AS descendant_concept_id FROM %s.concept_ancestor WHERE ancestor_concept_id IN (%s)",
        cdm_schema,
        ingredient_ids
      )
    ),
    error = function(error) {
      .ps_abort(
        "Failed to query dynamic study NSAID descendants from %s.concept_ancestor: %s",
        cdm_schema,
        conditionMessage(error)
      )
    }
  )
  if (!is.data.frame(descendants_result) ||
      (nrow(descendants_result) > 0L && ncol(descendants_result) < 1L)) {
    .ps_abort(
      "Dynamic study NSAID descendant query returned an unexpected result from %s.concept_ancestor.",
      cdm_schema
    )
  }
  if (nrow(descendants_result) == 0L) {
    return(integer(0L))
  }
  descendants <- suppressWarnings(as.numeric(descendants_result[[1L]]))
  if (anyNA(descendants) ||
      any(!is.finite(descendants)) ||
      any(descendants <= 0) ||
      any(descendants != floor(descendants)) ||
      any(descendants > .Machine$integer.max)) {
    .ps_abort(
      "Dynamic study NSAID descendant query returned invalid concept IDs from %s.concept_ancestor.",
      cdm_schema
    )
  }
  sort(unique(as.integer(descendants)))
}

.ps_get_db_nsaid_safe_drugs_util_covariates <- function(
    connection,
    tempEmulationSchema = NULL,
    cdmDatabaseSchema,
    cohortTable = "#cohort_person",
    cohortIds = c(-1),
    cdmVersion = "5",
    rowIdField = "subject_id",
    covariateSettings,
    targetCovariateTable = NULL,
    targetCovariateContinuousTable = NULL,
    targetCovariateRefTable = NULL,
    targetAnalysisRefTable = NULL,
    targetTimeRefTable = NULL,
    aggregated = FALSE,
    minCharacterizationMean = 0,
    minCharacterizationCount = 0) {
  if (!inherits(covariateSettings, "covariateSettings")) {
    .ps_abort(
      "The NSAID-safe drugs/utilization covariate builder requires a covariateSettings object."
    )
  }
  descendants <- .ps_query_db_nsaid_descendants(
    connection = connection,
    cdm_schema = cdmDatabaseSchema
  )
  configured_excluded <- covariateSettings$excludedCovariateConceptIds
  configured_excluded <- if (is.null(configured_excluded)) {
    integer(0L)
  } else {
    suppressWarnings(as.integer(configured_excluded))
  }
  configured_excluded <- configured_excluded[!is.na(configured_excluded)]
  excluded_ids <- sort(unique(c(
    .ps_default_forbidden_concept_ids(),
    .ps_study_nsaid_ingredient_ids(),
    configured_excluded,
    descendants
  )))
  safe_settings <- covariateSettings
  safe_settings$excludedCovariateConceptIds <- excluded_ids
  safe_settings$addDescendantsToExclude <- FALSE
  attr(safe_settings, "builder") <- NULL
  attr(safe_settings, "fun") <- "getDbDefaultCovariateData"
  FeatureExtraction::getDbDefaultCovariateData(
    connection = connection,
    tempEmulationSchema = tempEmulationSchema,
    cdmDatabaseSchema = cdmDatabaseSchema,
    cohortTable = cohortTable,
    cohortIds = cohortIds,
    cdmVersion = cdmVersion,
    rowIdField = rowIdField,
    covariateSettings = safe_settings,
    targetCovariateTable = targetCovariateTable,
    targetCovariateContinuousTable = targetCovariateContinuousTable,
    targetCovariateRefTable = targetCovariateRefTable,
    targetAnalysisRefTable = targetAnalysisRefTable,
    targetTimeRefTable = targetTimeRefTable,
    aggregated = aggregated,
    minCharacterizationMean = minCharacterizationMean,
    minCharacterizationCount = minCharacterizationCount
  )
}

create_nsaid_proxy_covariate_settings <- function() {
  demographics <- FeatureExtraction::createCovariateSettings(
    useDemographicsGender = TRUE,
    useDemographicsAge = FALSE,
    useDemographicsAgeGroup = TRUE,
    useCareSiteId = FALSE,
    endDays = -1L
  )
  conditions <- FeatureExtraction::createCovariateSettings(
    useCareSiteId = FALSE,
    useConditionOccurrenceAnyTimePrior = TRUE,
    includedCovariateConceptIds = c(
      4027663L, 192671L, 320128L, 317576L, 313217L, 46271022L,
      443392L, 255573L, 316139L, 321052L, 201826L, 432867L, 443454L
    ),
    addDescendantsToInclude = FALSE,
    endDays = -1L
  )
  drugs_util <- FeatureExtraction::createCovariateSettings(
    useCareSiteId = FALSE,
    useDrugEraAnyTimePrior = TRUE,
    useDistinctConditionCountLongTerm = TRUE,
    useVisitCountLongTerm = TRUE,
    useVisitConceptCountLongTerm = TRUE,
    longTermStartDays = -365L,
    endDays = -1L,
    excludedCovariateConceptIds = .ps_study_nsaid_ingredient_ids(),
    addDescendantsToExclude = TRUE
  )
  # FeatureExtraction 3.15.0 builds its addDescendantsToExclude id set only
  # from concept_ancestor rows, dropping explicitly excluded ingredient IDs
  # when ancestor = descendant self-mappings are absent. Use a custom builder
  # to expand explicit ingredients with live database descendants and delegate
  # the unchanged default SQL analyses with addDescendantsToExclude disabled.
  attr(drugs_util, "fun") <-
    "attr(covariateSettings[[i]], 'builder')"
  attr(drugs_util, "builder") <- .ps_get_db_nsaid_safe_drugs_util_covariates
  obs_labs <- FeatureExtraction::createCovariateSettings(
    useCareSiteId = FALSE,
    useObservationValueAsConceptAnyTimePrior = TRUE,
    useMeasurementAnyTimePrior = TRUE,
    useMeasurementValueLongTerm = TRUE,
    longTermStartDays = -365L,
    endDays = -1L,
    includedCovariateConceptIds = c(
      43054909L, 3024561L, 3000963L, 1619025L, 3004249L, 3038553L
    ),
    addDescendantsToInclude = FALSE
  )
  list(
    demographics = demographics,
    conditions = conditions,
    drugs_util = drugs_util,
    obs_labs = obs_labs
  )
}

assert_no_instrument_or_exposure_covariates <- function(
    cohort_method_data, forbidden_concept_ids = NULL) {
  valid_handle <- inherits(cohort_method_data, "CohortMethodData")
  if (valid_handle) {
    valid_handle <- tryCatch(
      isTRUE(Andromeda::isValidAndromeda(cohort_method_data)),
      error = function(error) FALSE
    )
  }
  if (!valid_handle) {
    .ps_abort(
      "cohort_method_data must be a live CohortMethodData Andromeda handle for the forbidden-covariate audit."
    )
  }

  if (!is.null(forbidden_concept_ids)) {
    if (!is.numeric(forbidden_concept_ids)) {
      .ps_abort(
        "forbidden_concept_ids must be NULL or a numeric vector of finite positive whole concept IDs."
      )
    }
    if (length(forbidden_concept_ids) > 0L) {
      bad_value <- anyNA(forbidden_concept_ids) ||
        any(!is.finite(forbidden_concept_ids)) ||
        any(forbidden_concept_ids <= 0) ||
        any(forbidden_concept_ids != floor(forbidden_concept_ids))
      if (bad_value) {
        offending <- forbidden_concept_ids[
          is.na(forbidden_concept_ids) |
            !is.finite(forbidden_concept_ids) |
            forbidden_concept_ids <= 0 |
            forbidden_concept_ids != floor(forbidden_concept_ids)
        ][[1L]]
        .ps_abort(
          "Invalid forbidden_concept_ids value %s: forbidden_concept_ids must contain only finite positive whole numbers.",
          .ps_core_format_value(offending)
        )
      }
    }
  }

  covariate_ref_source <- cohort_method_data$covariateRef
  analysis_ref_source <- cohort_method_data$analysisRef
  if (is.null(covariate_ref_source) || is.null(analysis_ref_source)) {
    .ps_abort(
      "cohort_method_data must contain live covariateRef and analysisRef tables."
    )
  }
  covariate_ref <- tryCatch(
    as.data.frame(dplyr::collect(covariate_ref_source)),
    error = function(error) {
      .ps_abort(
        "Could not collect cohort_method_data$covariateRef: %s",
        conditionMessage(error)
      )
    }
  )
  analysis_ref <- tryCatch(
    as.data.frame(dplyr::collect(analysis_ref_source)),
    error = function(error) {
      .ps_abort(
        "Could not collect cohort_method_data$analysisRef: %s",
        conditionMessage(error)
      )
    }
  )
  .ps_core_require_columns(
    covariate_ref,
    c("covariateId", "covariateName", "analysisId", "conceptId"),
    "cohort_method_data$covariateRef"
  )
  .ps_core_require_columns(
    analysis_ref,
    c("analysisId", "analysisName", "domainId", "endDay"),
    "cohort_method_data$analysisRef"
  )

  extra_forbidden <- if (is.null(forbidden_concept_ids)) {
    numeric(0)
  } else {
    as.numeric(forbidden_concept_ids)
  }
  banned_concepts <- unique(c(
    as.numeric(.ps_default_forbidden_concept_ids()),
    extra_forbidden
  ))

  covariate_id <- covariate_ref$covariateId
  covariate_name <- covariate_ref$covariateName
  covariate_analysis_id <- covariate_ref$analysisId
  covariate_concept_id <- covariate_ref$conceptId
  analysis_id <- analysis_ref$analysisId
  analysis_name <- analysis_ref$analysisName
  domain_id <- analysis_ref$domainId
  end_day <- analysis_ref$endDay

  care_site_pattern <- "care[[:space:]_-]*site|provider"
  nsaid_name_pattern <- "\\b(celecoxib|diclofenac|naproxen|ibuprofen)\\b"
  post_name_pattern <- paste(
    "post[[:space:]_-]*observation",
    "time[[:space:]_-]*in[[:space:]_-]*cohort",
    "overlapping",
    sep = "|"
  )
  post_analysis_ids <- c(9L, 10L, 205L, 213L, 405L, 413L)

  # Care-site / provider instrument guard (Z-bias guard).
  analysis_instrument_id <- !is.na(analysis_id) & analysis_id == 12
  analysis_instrument_domain <- .ps_core_match_pattern(
    domain_id, care_site_pattern
  )
  analysis_instrument_name <- .ps_core_match_pattern(
    analysis_name, care_site_pattern
  )
  bad_analysis_instrument <- which(
    analysis_instrument_id |
      analysis_instrument_domain |
      analysis_instrument_name
  )
  if (length(bad_analysis_instrument) > 0L) {
    index <- bad_analysis_instrument[[1L]]
    reason <- if (analysis_instrument_id[[index]]) {
      "analysisId 12 is the care-site ID instrument analysis"
    } else if (analysis_instrument_domain[[index]]) {
      "domainId matches care site/provider"
    } else {
      "analysisName matches care site/provider"
    }
    .ps_abort(
      "Forbidden care-site/provider instrument analysis detected in cohort_method_data$analysisRef: analysisId %s, analysisName '%s', domainId '%s' (%s). Care-site/provider covariates are instruments (analysisId 12) and are forbidden in the propensity-score model.",
      .ps_core_format_value(analysis_id[[index]]),
      .ps_core_format_value(analysis_name[[index]]),
      .ps_core_format_value(domain_id[[index]]),
      reason
    )
  }
  covariate_instrument_id <- !is.na(covariate_analysis_id) &
    covariate_analysis_id == 12
  covariate_instrument_name <- .ps_core_match_pattern(
    covariate_name, care_site_pattern
  )
  bad_covariate_instrument <- which(
    covariate_instrument_id | covariate_instrument_name
  )
  if (length(bad_covariate_instrument) > 0L) {
    index <- bad_covariate_instrument[[1L]]
    reason <- if (covariate_instrument_id[[index]]) {
      "analysisId 12 is the care-site ID instrument analysis"
    } else {
      "covariateName matches care site/provider"
    }
    .ps_abort(
      "Forbidden care-site/provider instrument covariate detected in cohort_method_data$covariateRef: covariateId %s, analysisId %s, conceptId %s, covariateName '%s' (%s). Care-site/provider covariates are instruments (analysisId 12) and are forbidden in the propensity-score model.",
      .ps_core_format_value(covariate_id[[index]]),
      .ps_core_format_value(covariate_analysis_id[[index]]),
      .ps_core_format_value(covariate_concept_id[[index]]),
      .ps_core_format_value(covariate_name[[index]]),
      reason
    )
  }

  # Study NSAID ingredient / descendant exposure guard.
  concept_matches <- !is.na(covariate_concept_id) &
    covariate_concept_id %in% banned_concepts
  name_matches <- .ps_core_match_pattern(covariate_name, nsaid_name_pattern)
  bad_exposure <- which(concept_matches | name_matches)
  if (length(bad_exposure) > 0L) {
    index <- bad_exposure[[1L]]
    reason <- if (concept_matches[[index]]) {
      sprintf(
        "conceptId %s is a study NSAID ingredient or descendant",
        .ps_core_format_value(covariate_concept_id[[index]])
      )
    } else {
      "covariateName names a study NSAID ingredient"
    }
    .ps_abort(
      "Forbidden study NSAID exposure covariate detected in cohort_method_data$covariateRef: covariateId %s, analysisId %s, conceptId %s, covariateName '%s' (%s). Study NSAIDs (celecoxib, diclofenac, naproxen, ibuprofen) and their descendants are forbidden.",
      .ps_core_format_value(covariate_id[[index]]),
      .ps_core_format_value(covariate_analysis_id[[index]]),
      .ps_core_format_value(covariate_concept_id[[index]]),
      .ps_core_format_value(covariate_name[[index]]),
      reason
    )
  }

  # Index-day / post-index leakage guard.
  analysis_post_id <- !is.na(analysis_id) &
    analysis_id %in% post_analysis_ids
  analysis_post_name <- .ps_core_match_pattern(
    analysis_name, post_name_pattern
  )
  bad_analysis_post <- which(analysis_post_id | analysis_post_name)
  if (length(bad_analysis_post) > 0L) {
    index <- bad_analysis_post[[1L]]
    reason <- if (analysis_post_id[[index]]) {
      sprintf(
        "analysisId %s is an index-day/post-index/overlapping analysis",
        .ps_core_format_value(analysis_id[[index]])
      )
    } else {
      "analysisName matches post-observation/time-in-cohort/overlapping"
    }
    .ps_abort(
      "Forbidden post-index/index-day covariate analysis detected in cohort_method_data$analysisRef: analysisId %s, analysisName '%s', domainId '%s' (%s). Covariates must be strictly pre-index with endDay <= -1.",
      .ps_core_format_value(analysis_id[[index]]),
      .ps_core_format_value(analysis_name[[index]]),
      .ps_core_format_value(domain_id[[index]]),
      reason
    )
  }
  bad_end_day <- if (is.numeric(end_day)) {
    which(
      is.nan(end_day) |
        (!is.na(end_day) & (!is.finite(end_day) | end_day > -1))
    )
  } else {
    which(!is.na(end_day))
  }
  if (length(bad_end_day) > 0L) {
    index <- bad_end_day[[1L]]
    .ps_abort(
      "Forbidden post-index/index-day covariate analysis detected in cohort_method_data$analysisRef: analysisId %s, analysisName '%s', domainId '%s', endDay %s (through %s days). Covariate windows must end at day -1 or earlier.",
      .ps_core_format_value(analysis_id[[index]]),
      .ps_core_format_value(analysis_name[[index]]),
      .ps_core_format_value(domain_id[[index]]),
      .ps_core_format_value(end_day[[index]]),
      .ps_core_format_value(end_day[[index]])
    )
  }

  covariate_post_id <- !is.na(covariate_analysis_id) &
    covariate_analysis_id %in% post_analysis_ids
  covariate_post_name <- .ps_core_match_pattern(
    covariate_name, post_name_pattern
  )
  bad_covariate_post <- which(covariate_post_id | covariate_post_name)
  if (length(bad_covariate_post) > 0L) {
    index <- bad_covariate_post[[1L]]
    reason <- if (covariate_post_id[[index]]) {
      sprintf(
        "analysisId %s is an index-day/post-index/overlapping analysis",
        .ps_core_format_value(covariate_analysis_id[[index]])
      )
    } else {
      "covariateName matches post-observation/time-in-cohort/overlapping"
    }
    .ps_abort(
      "Forbidden post-index/index-day covariate detected in cohort_method_data$covariateRef: covariateId %s, analysisId %s, conceptId %s, covariateName '%s' (%s). Covariates must be strictly pre-index.",
      .ps_core_format_value(covariate_id[[index]]),
      .ps_core_format_value(covariate_analysis_id[[index]]),
      .ps_core_format_value(covariate_concept_id[[index]]),
      .ps_core_format_value(covariate_name[[index]]),
      reason
    )
  }
  bad_window <- .ps_core_bad_window(covariate_name)
  if (!is.null(bad_window)) {
    index <- bad_window$index
    .ps_abort(
      "Forbidden post-index/index-day covariate detected in cohort_method_data$covariateRef: covariateId %s, analysisId %s, conceptId %s, covariateName '%s' specifies window through %s %s (end > -1). Covariate windows must end at day -1 or earlier.",
      .ps_core_format_value(covariate_id[[index]]),
      .ps_core_format_value(covariate_analysis_id[[index]]),
      .ps_core_format_value(covariate_concept_id[[index]]),
      .ps_core_format_value(covariate_name[[index]]),
      bad_window$value,
      bad_window$unit
    )
  }

  invisible(TRUE)
}

.ps_validate_study_inputs <- function(study) {
  if (!is.list(study)) {
    .ps_abort("study must be a list returned by with_nsaid_study_population().")
  }
  required_study_fields <- c(
    "cohort_method_data", "population", "arm_summary", "canonical",
    "follow_up_mode", "risk_window_start"
  )
  missing_study_fields <- setdiff(required_study_fields, names(study))
  if (length(missing_study_fields) > 0L) {
    .ps_abort(
      "study is missing required field(s): %s.",
      paste(missing_study_fields, collapse = ", ")
    )
  }

  cohort_method_data <- study[["cohort_method_data"]]
  valid_handle <- inherits(cohort_method_data, "CohortMethodData")
  if (valid_handle) {
    valid_handle <- tryCatch(
      isTRUE(Andromeda::isValidAndromeda(cohort_method_data)),
      error = function(error) FALSE
    )
  }
  if (!valid_handle) {
    .ps_abort(
      "cohort_method_data must be a live CohortMethodData Andromeda handle while the study callback runs."
    )
  }

  follow_up_mode <- .ps_validate_follow_up_mode(study[["follow_up_mode"]])
  risk_window_start <- .ps_validate_risk_window_start(
    study[["risk_window_start"]]
  )

  population <- study[["population"]]
  if (!is.data.frame(population)) {
    .ps_abort("population must be a data.frame with CohortMethod metadata.")
  }
  if (!is.list(attr(population, "metaData"))) {
    .ps_abort(
      "population must retain its CohortMethod metadata (attr(population, 'metaData'))."
    )
  }
  if (nrow(population) == 0L) {
    .ps_abort("population must contain at least one at-risk subject.")
  }
  .ps_core_require_columns(
    population,
    c(
      "rowId", "treatment", "outcomeCount", "survivalTime",
      "cohortStartDate", "timeAtRisk", "personSeqId"
    ),
    "population"
  )
  row_ids <- population$rowId
  if (!is.numeric(row_ids) ||
      anyNA(row_ids) ||
      any(!is.finite(row_ids)) ||
      any(row_ids != floor(row_ids))) {
    .ps_abort("population rowId must contain nonmissing finite whole numbers.")
  }
  if (anyDuplicated(row_ids) > 0L) {
    duplicate_index <- anyDuplicated(row_ids)
    .ps_abort(
      "population rowId contains duplicate value %s.",
      .ps_core_format_value(row_ids[[duplicate_index]])
    )
  }
  treatment_values <- population$treatment
  if (!is.numeric(treatment_values) ||
      anyNA(treatment_values) ||
      !all(treatment_values %in% c(0, 1))) {
    .ps_abort(
      "population treatment must contain only 1 (celecoxib) and 0 (pooled comparator)."
    )
  }
  outcome_count <- population$outcomeCount
  if (!is.numeric(outcome_count) ||
      anyNA(outcome_count) ||
      !all(outcome_count %in% c(0, 1))) {
    .ps_abort("population outcomeCount must be binary (0 or 1).")
  }
  survival_time <- population$survivalTime
  if (!is.numeric(survival_time) ||
      anyNA(survival_time) ||
      any(!is.finite(survival_time)) ||
      any(survival_time <= 0)) {
    .ps_abort(
      "population survivalTime must be finite and positive for every at-risk subject."
    )
  }
  time_at_risk <- population$timeAtRisk
  if (!is.numeric(time_at_risk) ||
      length(time_at_risk) != nrow(population) ||
      anyNA(time_at_risk) ||
      any(!is.finite(time_at_risk)) ||
      any(time_at_risk < 0)) {
    .ps_abort(
      "population timeAtRisk must contain finite nonnegative numeric values for every at-risk subject."
    )
  }
  person_seq_id <- population$personSeqId
  if (!is.numeric(person_seq_id) ||
      length(person_seq_id) != nrow(population) ||
      anyNA(person_seq_id) ||
      any(!is.finite(person_seq_id)) ||
      any(person_seq_id <= 0) ||
      any(person_seq_id != floor(person_seq_id)) ||
      any(person_seq_id > .Machine$integer.max)) {
    .ps_abort(
      "population personSeqId must contain positive finite whole numbers within integer range for every at-risk subject."
    )
  }
  if (anyDuplicated(person_seq_id) > 0L) {
    duplicate_index <- anyDuplicated(person_seq_id)
    .ps_abort(
      "population personSeqId contains duplicate value %s; personSeqId must be unique per subject.",
      .ps_core_format_value(person_seq_id[[duplicate_index]])
    )
  }
  population_cohort_start <- .ps_core_coerce_dates(
    population$cohortStartDate, "population cohortStartDate"
  )

  arm_summary <- study[["arm_summary"]]
  if (!is.data.frame(arm_summary)) {
    .ps_abort("arm_summary must be a data.frame with one row per arm.")
  }
  .ps_core_require_columns(
    arm_summary,
    c("cohort_definition_id", "arm", "n_at_risk", "n_events"),
    "arm_summary"
  )
  if (nrow(arm_summary) != 2L ||
      anyNA(arm_summary$cohort_definition_id) ||
      anyDuplicated(arm_summary$cohort_definition_id) > 0L ||
      !setequal(arm_summary$cohort_definition_id, c(1, 2))) {
    .ps_abort(
      "arm_summary must contain exactly one row for each arm cohort_definition_id 1 and 2."
    )
  }
  arms <- arm_summary[
    match(c(1L, 2L), arm_summary$cohort_definition_id),
    ,
    drop = FALSE
  ]
  rownames(arms) <- NULL
  for (count_column in c("n_at_risk", "n_events")) {
    count_values <- arms[[count_column]]
    if (!is.numeric(count_values) ||
        anyNA(count_values) ||
        any(!is.finite(count_values)) ||
        any(count_values < 0) ||
        any(count_values != floor(count_values))) {
      .ps_abort(
        "arm_summary %s must contain nonnegative finite whole numbers for both arms.",
        count_column
      )
    }
  }

  canonical <- study[["canonical"]]
  if (!is.data.frame(canonical)) {
    .ps_abort("canonical must be a data.frame snapshot of study subjects.")
  }
  .ps_core_require_columns(
    canonical,
    c("person_id", "cohort_definition_id", "index_date"),
    "canonical"
  )
  canonical_ids <- canonical$person_id
  if (!is.character(canonical_ids) ||
      anyNA(canonical_ids) ||
      any(!nzchar(canonical_ids))) {
    .ps_abort(
      "canonical person_id must contain nonmissing nonempty character keys."
    )
  }
  if (anyDuplicated(canonical_ids) > 0L) {
    duplicate_index <- anyDuplicated(canonical_ids)
    .ps_abort(
      "canonical person_id contains duplicate key %s.",
      canonical_ids[[duplicate_index]]
    )
  }
  canonical_arms <- canonical$cohort_definition_id
  if (!is.numeric(canonical_arms) ||
      anyNA(canonical_arms) ||
      !all(canonical_arms %in% c(1, 2))) {
    .ps_abort(
      "canonical cohort_definition_id must contain only 1 and 2."
    )
  }
  canonical_index_dates <- .ps_core_coerce_dates(
    canonical$index_date, "canonical index_date"
  )

  cohorts <- tryCatch(
    as.data.frame(dplyr::collect(cohort_method_data$cohorts)),
    error = function(error) {
      .ps_abort(
        "Could not collect cohort_method_data$cohorts: %s",
        conditionMessage(error)
      )
    }
  )
  .ps_core_require_columns(
    cohorts,
    c("rowId", "personId", "treatment", "cohortStartDate"),
    "cohort_method_data$cohorts"
  )
  cohort_row_ids <- cohorts$rowId
  if (!is.numeric(cohort_row_ids) ||
      anyNA(cohort_row_ids) ||
      any(!is.finite(cohort_row_ids)) ||
      any(cohort_row_ids != floor(cohort_row_ids))) {
    .ps_abort(
      "cohort_method_data$cohorts rowId must contain nonmissing finite whole numbers."
    )
  }
  if (anyDuplicated(cohort_row_ids) > 0L) {
    duplicate_index <- anyDuplicated(cohort_row_ids)
    .ps_abort(
      "cohort_method_data$cohorts rowId contains duplicate value %s.",
      .ps_core_format_value(cohort_row_ids[[duplicate_index]])
    )
  }
  cohort_person_ids <- cohorts$personId
  if (!is.character(cohort_person_ids) ||
      anyNA(cohort_person_ids) ||
      any(!nzchar(cohort_person_ids))) {
    .ps_abort(
      "cohort_method_data$cohorts personId must contain nonmissing nonempty character keys."
    )
  }
  if (anyDuplicated(cohort_person_ids) > 0L) {
    duplicate_index <- anyDuplicated(cohort_person_ids)
    .ps_abort(
      "cohort_method_data$cohorts personId contains duplicate key %s.",
      cohort_person_ids[[duplicate_index]]
    )
  }
  cohort_treatment <- cohorts$treatment
  if (!is.numeric(cohort_treatment) ||
      anyNA(cohort_treatment) ||
      !all(cohort_treatment %in% c(0, 1))) {
    .ps_abort(
      "cohort_method_data$cohorts treatment must contain only 0 and 1."
    )
  }
  cohort_dates <- .ps_core_coerce_dates(
    cohorts$cohortStartDate,
    "cohort_method_data$cohorts cohortStartDate"
  )

  missing_from_cohorts <- setdiff(canonical_ids, cohort_person_ids)
  if (length(missing_from_cohorts) > 0L) {
    .ps_abort(
      "Cohort ingestion parity failed: cohort_method_data$cohorts is missing canonical subject %s.",
      missing_from_cohorts[[1L]]
    )
  }
  extra_in_cohorts <- which(!(cohort_person_ids %in% canonical_ids))
  if (length(extra_in_cohorts) > 0L) {
    index <- extra_in_cohorts[[1L]]
    .ps_abort(
      "Cohort ingestion parity failed: cohort_method_data$cohorts contains subject %s (rowId %s) absent from study$canonical.",
      cohort_person_ids[[index]],
      .ps_core_format_value(cohort_row_ids[[index]])
    )
  }
  aligned_cohort <- match(canonical_ids, cohort_person_ids)
  expected_cohort_treatment <- ifelse(canonical_arms == 1, 1, 0)
  observed_cohort_treatment <- cohort_treatment[aligned_cohort]
  bad_cohort_treatment <- which(
    as.numeric(observed_cohort_treatment) !=
      as.numeric(expected_cohort_treatment)
  )
  if (length(bad_cohort_treatment) > 0L) {
    index <- bad_cohort_treatment[[1L]]
    .ps_abort(
      "Cohort ingestion parity failed for treatment: subject %s (rowId %s) canonical cohort_definition_id %s expects treatment %s, observed %s in cohort_method_data$cohorts.",
      canonical_ids[[index]],
      .ps_core_format_value(cohort_row_ids[[aligned_cohort[[index]]]]),
      .ps_core_format_value(canonical_arms[[index]]),
      .ps_core_format_value(expected_cohort_treatment[[index]]),
      .ps_core_format_value(observed_cohort_treatment[[index]])
    )
  }
  observed_cohort_dates <- cohort_dates[aligned_cohort]
  bad_cohort_dates <- which(observed_cohort_dates != canonical_index_dates)
  if (length(bad_cohort_dates) > 0L) {
    index <- bad_cohort_dates[[1L]]
    .ps_abort(
      "Cohort ingestion parity failed for index_date/cohortStartDate: subject %s (rowId %s) canonical index_date %s, observed %s in cohort_method_data$cohorts.",
      canonical_ids[[index]],
      .ps_core_format_value(cohort_row_ids[[aligned_cohort[[index]]]]),
      .ps_core_format_value(canonical_index_dates[[index]]),
      .ps_core_format_value(observed_cohort_dates[[index]])
    )
  }

  population_cohort_match <- match(row_ids, cohort_row_ids)
  unknown_population <- which(is.na(population_cohort_match))
  if (length(unknown_population) > 0L) {
    index <- unknown_population[[1L]]
    .ps_abort(
      "Population parity failed: unknown study rowId %s not found in cohort_method_data$cohorts.",
      .ps_core_format_value(row_ids[[index]])
    )
  }
  population_person_ids <- cohort_person_ids[population_cohort_match]
  if (anyDuplicated(population_person_ids) > 0L) {
    duplicate_index <- anyDuplicated(population_person_ids)
    .ps_abort(
      "Population parity failed: duplicate person_id %s.",
      population_person_ids[[duplicate_index]]
    )
  }
  population_canonical_match <- match(population_person_ids, canonical_ids)
  if (anyNA(population_canonical_match)) {
    index <- which(is.na(population_canonical_match))[[1L]]
    .ps_abort(
      "Population parity failed: subject %s (rowId %s) is absent from study$canonical.",
      population_person_ids[[index]],
      .ps_core_format_value(row_ids[[index]])
    )
  }
  expected_population_treatment <- ifelse(
    canonical_arms[population_canonical_match] == 1, 1, 0
  )
  bad_population_treatment <- which(
    as.numeric(treatment_values) != as.numeric(expected_population_treatment)
  )
  if (length(bad_population_treatment) > 0L) {
    index <- bad_population_treatment[[1L]]
    .ps_abort(
      "Population parity failed for treatment: subject %s (rowId %s) canonical cohort_definition_id %s expects treatment %s, observed %s in population.",
      population_person_ids[[index]],
      .ps_core_format_value(row_ids[[index]]),
      .ps_core_format_value(canonical_arms[[population_canonical_match[[index]]]]),
      .ps_core_format_value(expected_population_treatment[[index]]),
      .ps_core_format_value(treatment_values[[index]])
    )
  }
  bad_population_dates <- which(
    population_cohort_start !=
      canonical_index_dates[population_canonical_match]
  )
  if (length(bad_population_dates) > 0L) {
    index <- bad_population_dates[[1L]]
    .ps_abort(
      "Population parity failed for cohortStartDate/index_date: subject %s (rowId %s) canonical index_date %s, observed %s in population.",
      population_person_ids[[index]],
      .ps_core_format_value(row_ids[[index]]),
      .ps_core_format_value(
        canonical_index_dates[[population_canonical_match[[index]]]]
      ),
      .ps_core_format_value(population_cohort_start[[index]])
    )
  }

  arm_index <- ifelse(as.numeric(treatment_values) == 1, 1L, 2L)
  risk_counts <- c(
    sum(arm_index == 1L),
    sum(arm_index == 2L)
  )
  event_counts <- c(
    sum(outcome_count[arm_index == 1L]),
    sum(outcome_count[arm_index == 2L])
  )
  arm_labels <- vapply(
    seq_len(2L),
    function(index) {
      arm_name <- if (is.character(arms$arm) || is.factor(arms$arm)) {
        as.character(arms$arm[[index]])
      } else {
        as.character(arms$cohort_definition_id[[index]])
      }
      if (is.na(arm_name) || !nzchar(arm_name)) {
        arm_name <- sprintf(
          "cohort_definition_id %s",
          .ps_core_format_value(arms$cohort_definition_id[[index]])
        )
      }
      sprintf(
        "Arm '%s' (cohort_definition_id %s)",
        arm_name,
        .ps_core_format_value(arms$cohort_definition_id[[index]])
      )
    },
    character(1)
  )
  for (index in seq_len(2L)) {
    arm_label <- arm_labels[[index]]
    if (risk_counts[[index]] == 0L) {
      .ps_abort(
        "%s has no subjects at risk; the propensity-score and Cox models are unestimable.",
        arm_label
      )
    }
    if (event_counts[[index]] == 0) {
      .ps_abort(
        "%s has no recorded GI bleeding events; the propensity-score and Cox models are unestimable.",
        arm_label
      )
    }
    if (!isTRUE(
      as.numeric(risk_counts[[index]]) == as.numeric(arms$n_at_risk[[index]])
    )) {
      .ps_abort(
        "%s has %s population rows at risk but arm_summary n_at_risk is %s.",
        arm_label,
        .ps_core_format_value(risk_counts[[index]]),
        .ps_core_format_value(arms$n_at_risk[[index]])
      )
    }
    if (!isTRUE(
      as.numeric(event_counts[[index]]) == as.numeric(arms$n_events[[index]])
    )) {
      .ps_abort(
        "%s has %s population events but arm_summary n_events is %s.",
        arm_label,
        .ps_core_format_value(event_counts[[index]]),
        .ps_core_format_value(arms$n_events[[index]])
      )
    }
  }

  subject_lookup <- data.frame(
    row_id = row_ids,
    person_id = as.character(population_person_ids),
    treatment = as.integer(treatment_values),
    cohort_start_date = as.Date(population_cohort_start),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(subject_lookup) <- NULL
  list(
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    subject_lookup = subject_lookup,
    arms = arms
  )
}

.ps_resolve_db_nsaid_descendants <- function(study) {
  if (!is.list(study) || is.null(study[["connection_details"]])) {
    return(integer(0L))
  }
  connection_details <- study[["connection_details"]]
  cdm_schema <- study[["cdm_schema"]]
  if (length(cdm_schema) != 1L ||
      !is.character(cdm_schema) ||
      is.na(cdm_schema) ||
      !nzchar(cdm_schema)) {
    cdm_schema <- "dag_study_cdm"
  }
  if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", cdm_schema)) {
    .ps_abort(
      "study$cdm_schema must be a simple SQL identifier; observed '%s'.",
      .ps_core_format_value(cdm_schema)
    )
  }
  connection <- tryCatch(
    DatabaseConnector::connect(connectionDetails = connection_details),
    error = function(error) {
      .ps_abort(
        "Could not connect to resolve dynamic study NSAID descendants: %s",
        conditionMessage(error)
      )
    }
  )
  on.exit(
    DatabaseConnector::disconnect(connection = connection),
    add = TRUE
  )
  .ps_query_db_nsaid_descendants(
    connection = connection,
    cdm_schema = cdm_schema
  )
}

.ps_build_stratum_assignments <- function(stratified_population, subject_lookup) {
  if (!is.data.frame(stratified_population)) {
    .ps_abort(
      "stratified_population must be a data.frame from CohortMethod::stratifyByPs()."
    )
  }
  .ps_core_require_columns(
    stratified_population,
    c(
      "rowId", "treatment", "propensityScore", "preferenceScore",
      "stratumId"
    ),
    "stratified_population"
  )
  if (!is.data.frame(subject_lookup)) {
    .ps_abort(
      "subject_lookup must be a data.frame with row_id, person_id, treatment, and cohort_start_date."
    )
  }
  .ps_core_require_columns(
    subject_lookup,
    c("row_id", "person_id", "treatment", "cohort_start_date"),
    "subject_lookup"
  )

  population_row_ids <- stratified_population$rowId
  if (length(population_row_ids) == 0L ||
      !is.numeric(population_row_ids) ||
      anyNA(population_row_ids) ||
      any(!is.finite(population_row_ids)) ||
      any(population_row_ids != floor(population_row_ids))) {
    .ps_abort(
      "stratified_population rowId must contain nonmissing finite whole numbers."
    )
  }
  if (anyDuplicated(population_row_ids) > 0L) {
    duplicate_index <- anyDuplicated(population_row_ids)
    .ps_abort(
      "stratified_population rowId contains duplicate value %s.",
      .ps_core_format_value(population_row_ids[[duplicate_index]])
    )
  }
  lookup_row_ids <- subject_lookup$row_id
  if (length(lookup_row_ids) == 0L ||
      !is.numeric(lookup_row_ids) ||
      anyNA(lookup_row_ids) ||
      any(!is.finite(lookup_row_ids)) ||
      any(lookup_row_ids != floor(lookup_row_ids))) {
    .ps_abort(
      "subject_lookup row_id must contain nonmissing finite whole numbers."
    )
  }
  if (anyDuplicated(lookup_row_ids) > 0L) {
    duplicate_index <- anyDuplicated(lookup_row_ids)
    .ps_abort(
      "subject_lookup row_id contains duplicate value %s.",
      .ps_core_format_value(lookup_row_ids[[duplicate_index]])
    )
  }
  if (nrow(stratified_population) != nrow(subject_lookup) ||
      !setequal(population_row_ids, lookup_row_ids)) {
    missing_ids <- setdiff(
      as.character(population_row_ids), as.character(lookup_row_ids)
    )
    unexpected_ids <- setdiff(
      as.character(lookup_row_ids), as.character(population_row_ids)
    )
    .ps_abort(
      "Stratum assignment parity failed: stratified_population has %d row(s), subject_lookup has %d row(s); missing row_id(s) [%s], unexpected row_id(s) [%s].",
      as.integer(nrow(stratified_population)),
      as.integer(nrow(subject_lookup)),
      paste(missing_ids, collapse = ", "),
      paste(unexpected_ids, collapse = ", ")
    )
  }

  person_ids <- subject_lookup$person_id
  if (!is.character(person_ids) ||
      anyNA(person_ids) ||
      any(!nzchar(person_ids))) {
    .ps_abort(
      "subject_lookup person_id must contain nonmissing nonempty character keys."
    )
  }
  if (anyDuplicated(person_ids) > 0L) {
    duplicate_index <- anyDuplicated(person_ids)
    .ps_abort(
      "subject_lookup person_id contains duplicate key %s.",
      person_ids[[duplicate_index]]
    )
  }
  lookup_treatment <- subject_lookup$treatment
  if (!is.numeric(lookup_treatment) ||
      anyNA(lookup_treatment) ||
      !all(lookup_treatment %in% c(0, 1))) {
    .ps_abort("subject_lookup treatment must contain only 0 and 1.")
  }
  population_treatment <- stratified_population$treatment
  if (!is.numeric(population_treatment) ||
      anyNA(population_treatment) ||
      !all(population_treatment %in% c(0, 1))) {
    .ps_abort("stratified_population treatment must contain only 0 and 1.")
  }
  propensity_score <- stratified_population$propensityScore
  if (!is.numeric(propensity_score) ||
      anyNA(propensity_score) ||
      any(!is.finite(propensity_score)) ||
      any(propensity_score < 0 | propensity_score > 1)) {
    .ps_abort(
      "stratified_population propensityScore must contain finite values in [0, 1]."
    )
  }
  preference_score <- stratified_population$preferenceScore
  if (!is.numeric(preference_score) ||
      anyNA(preference_score) ||
      any(!is.finite(preference_score)) ||
      any(preference_score < 0 | preference_score > 1)) {
    .ps_abort(
      "stratified_population preferenceScore must contain finite values in [0, 1]."
    )
  }
  stratum_id <- stratified_population$stratumId
  if (!is.numeric(stratum_id) ||
      anyNA(stratum_id) ||
      any(!is.finite(stratum_id)) ||
      any(stratum_id != floor(stratum_id)) ||
      any(stratum_id < 1) ||
      any(stratum_id > .Machine$integer.max)) {
    .ps_abort(
      "stratified_population stratumId must contain finite positive whole stratum IDs within integer range."
    )
  }
  lookup_dates <- .ps_core_coerce_dates(
    subject_lookup$cohort_start_date,
    "subject_lookup cohort_start_date"
  )
  lookup_match <- match(population_row_ids, lookup_row_ids)
  aligned_row_id <- lookup_row_ids[lookup_match]
  aligned_person_id <- person_ids[lookup_match]
  aligned_treatment <- lookup_treatment[lookup_match]
  aligned_dates <- lookup_dates[lookup_match]
  treatment_mismatch <- which(
    as.numeric(population_treatment) != as.numeric(aligned_treatment)
  )
  if (length(treatment_mismatch) > 0L) {
    index <- treatment_mismatch[[1L]]
    .ps_abort(
      "Stratum assignment parity failed for treatment: row_id %s (person_id %s) has stratified_population treatment %s but subject_lookup treatment %s.",
      .ps_core_format_value(population_row_ids[[index]]),
      aligned_person_id[[index]],
      .ps_core_format_value(population_treatment[[index]]),
      .ps_core_format_value(aligned_treatment[[index]])
    )
  }

  assignments <- data.frame(
    person_id = as.character(aligned_person_id),
    row_id = aligned_row_id,
    treatment = as.integer(aligned_treatment),
    cohort_start_date = as.Date(aligned_dates),
    propensity_score = as.double(propensity_score),
    preference_score = as.double(preference_score),
    stratum_id = as.integer(stratum_id),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  assignments <- assignments[
    order(assignments$person_id, method = "radix"),
    ,
    drop = FALSE
  ]
  rownames(assignments) <- NULL
  assignments
}

.ps_stratified_cox_args <- function() {
  CohortMethod::createFitOutcomeModelArgs(
    modelType = "cox",
    stratified = TRUE,
    useCovariates = FALSE,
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
}

.ps_summarize_balance <- function(balance, label) {
  if (!is.character(label) || length(label) != 1L || is.na(label) ||
      !nzchar(trimws(label))) {
    .ps_abort("Balance summary label must be one nonmissing nonblank character string.")
  }
  label <- unname(label)
  if (!is.data.frame(balance) || nrow(balance) == 0L) {
    .ps_abort(
      "%s balance must be a nonempty data.frame from CohortMethod::computeCovariateBalance().",
      label
    )
  }
  required_columns <- c("beforeMatchingStdDiff", "afterMatchingStdDiff")
  missing_columns <- setdiff(required_columns, names(balance))
  if (length(missing_columns) > 0L) {
    .ps_abort(
      "%s balance is missing required column(s): %s.",
      label,
      paste(missing_columns, collapse = ", ")
    )
  }
  before <- balance[["beforeMatchingStdDiff"]]
  after <- balance[["afterMatchingStdDiff"]]
  if (!is.numeric(before) || !is.numeric(after)) {
    .ps_abort(
      "%s balance beforeMatchingStdDiff and afterMatchingStdDiff must be numeric.",
      label
    )
  }
  if (any(is.infinite(before)) || any(is.infinite(after))) {
    .ps_abort(
      "%s balance contains infinite (Inf/-Inf) standardized mean difference values.",
      label
    )
  }
  finite_before <- is.finite(before)
  finite_after <- is.finite(after)
  n_finite_before <- as.integer(sum(finite_before))
  n_finite_after <- as.integer(sum(finite_after))
  if (n_finite_before == 0L) {
    .ps_abort(
      "%s balance has zero finite beforeMatchingStdDiff values.",
      label
    )
  }
  if (n_finite_after == 0L) {
    .ps_abort(
      "%s balance has zero finite afterMatchingStdDiff values.",
      label
    )
  }
  list(
    max_abs_smd_before = as.double(max(abs(before[finite_before]))),
    max_abs_smd_after = as.double(max(abs(after[finite_after]))),
    n_covariates = as.integer(nrow(balance)),
    n_finite_before = n_finite_before,
    n_finite_after = n_finite_after
  )
}

.ps_eval_stratified_breslow_cox <- function(
    beta,
    treatment,
    time,
    status,
    stratum_id) {
  if (!is.numeric(beta) || length(beta) != 1L || is.na(beta) ||
      !is.finite(beta)) {
    .ps_abort(
      "Stratified Breslow Cox evaluation requires one finite numeric beta."
    )
  }
  if (!is.numeric(treatment) || length(treatment) < 1L ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .ps_abort(
      "Stratified Breslow Cox evaluation requires a nonempty finite binary 0/1 numeric treatment vector."
    )
  }
  n <- length(treatment)
  if (!is.numeric(time) || length(time) != n || anyNA(time) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .ps_abort(
      "Stratified Breslow Cox evaluation requires finite positive numeric time values matching treatment length %d.",
      n
    )
  }
  if (!is.numeric(status) || length(status) != n || anyNA(status) ||
      any(!is.finite(status)) || !all(status %in% c(0, 1))) {
    .ps_abort(
      "Stratified Breslow Cox evaluation requires finite binary 0/1 status values matching treatment length %d.",
      n
    )
  }
  if (!is.numeric(stratum_id) || length(stratum_id) != n ||
      anyNA(stratum_id) || any(!is.finite(stratum_id))) {
    .ps_abort(
      "Stratified Breslow Cox evaluation requires finite non-missing numeric stratum_id values matching treatment length %d.",
      n
    )
  }
  beta_value <- as.double(unname(beta))
  treatment_values <- as.numeric(treatment)
  time_values <- as.numeric(time)
  status_values <- as.integer(status)
  stratum_values <- as.numeric(stratum_id)
  loglik <- 0
  score <- 0
  info <- 0
  for (stratum_value in unique(stratum_values)) {
    rows <- which(stratum_values == stratum_value)
    rows <- rows[order(time_values[rows], decreasing = TRUE)]
    time_s <- time_values[rows]
    status_s <- status_values[rows]
    treatment_s <- treatment_values[rows]
    eta <- beta_value * treatment_s
    eta_max <- max(eta)
    weights <- exp(eta - eta_max)
    runs <- rle(time_s)
    ends <- cumsum(runs$lengths)
    starts <- c(1L, utils::head(ends, -1L) + 1L)
    s0 <- 0
    s1 <- 0
    for (g in seq_along(starts)) {
      indices <- starts[[g]]:ends[[g]]
      weights_g <- weights[indices]
      treatment_g <- treatment_s[indices]
      events_g <- status_s[indices] == 1L
      event_count <- sum(events_g)
      s0 <- s0 + sum(weights_g)
      s1 <- s1 + sum(weights_g * treatment_g)
      if (event_count > 0) {
        loglik <- loglik +
          sum(eta[indices][events_g]) -
          event_count * (log(s0) + eta_max)
        mean_treatment <- s1 / s0
        score <- score +
          sum(treatment_g[events_g]) -
          event_count * mean_treatment
        info <- info +
          event_count * (s1 / s0 - mean_treatment^2)
      }
    }
  }
  list(
    loglik = as.double(unname(loglik)),
    score = as.double(unname(score)),
    info = as.double(unname(info))
  )
}

.ps_fit_stratified_breslow_reference <- function(population, label) {
  if (!is.character(label) || length(label) != 1L || is.na(label) ||
      !nzchar(trimws(label))) {
    .ps_abort(
      "Stratified Breslow reference label must be one nonmissing nonblank character string."
    )
  }
  label <- unname(label)
  if (!is.data.frame(population) || nrow(population) == 0L) {
    .ps_abort(
      "%s stratified Cox reference requires a nonempty population data.frame.",
      label
    )
  }
  required_columns <- c("treatment", "outcomeCount", "survivalTime", "stratumId")
  missing_columns <- setdiff(required_columns, names(population))
  if (length(missing_columns) > 0L) {
    .ps_abort(
      "%s stratified Cox reference population is missing required column(s): %s.",
      label,
      paste(missing_columns, collapse = ", ")
    )
  }
  n <- nrow(population)
  treatment <- population$treatment
  status <- population$outcomeCount
  time <- population$survivalTime
  stratum_id <- population$stratumId
  if (!is.numeric(treatment) || length(treatment) != n ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .ps_abort(
      "%s stratified Cox reference treatment must contain finite binary 0/1 numeric values.",
      label
    )
  }
  if (!is.numeric(status) || length(status) != n || anyNA(status) ||
      any(!is.finite(status)) || !all(status %in% c(0, 1))) {
    .ps_abort(
      "%s stratified Cox reference outcomeCount must contain finite binary 0/1 numeric values.",
      label
    )
  }
  if (!is.numeric(time) || length(time) != n || anyNA(time) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .ps_abort(
      "%s stratified Cox reference survivalTime must contain finite positive numeric values.",
      label
    )
  }
  if (!is.numeric(stratum_id) || length(stratum_id) != n ||
      anyNA(stratum_id) || any(!is.finite(stratum_id)) ||
      any(stratum_id != floor(stratum_id)) ||
      any(stratum_id > .Machine$integer.max) ||
      any(stratum_id < -.Machine$integer.max)) {
    .ps_abort(
      "%s stratified Cox reference stratumId must contain finite non-missing whole-number identifiers within integer range.",
      label
    )
  }
  treatment_values <- as.numeric(treatment)
  status_values <- as.integer(status)
  time_values <- as.numeric(time)
  stratum_values <- as.integer(stratum_id)
  unique_strata <- unique(stratum_values)
  informative <- vapply(
    unique_strata,
    function(stratum_value) {
      rows <- stratum_values == stratum_value
      any(treatment_values[rows] == 1) &&
        any(treatment_values[rows] == 0) &&
        any(status_values[rows] == 1L)
    },
    logical(1)
  )
  n_informative_strata <- as.integer(sum(informative))
  if (n_informative_strata < 1L) {
    .ps_abort(
      "%s stratified Cox reference has no informative stratum containing both treatment arms and at least one event; the model is unestimable.",
      label
    )
  }
  df <- data.frame(
    survivalTime = time_values,
    outcomeCount = status_values,
    treatment = treatment_values,
    stratumId = stratum_values,
    stringsAsFactors = FALSE
  )
  captured_warnings <- character(0)
  captured_error <- NULL
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        survival::Surv(survivalTime, outcomeCount) ~
          treatment + survival::strata(stratumId),
        data = df,
        ties = "breslow",
        control = survival::coxph.control(
          eps = 1e-09,
          toler.chol = .Machine$double.eps^0.75,
          iter.max = 50L
        )
      ),
      warning = function(w) {
        captured_warnings <<- c(
          captured_warnings,
          conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      captured_error <<- conditionMessage(e)
      NULL
    }
  )
  if (is.null(fit) || length(captured_warnings) > 0L) {
    details <- c(
      if (!is.null(captured_error)) captured_error else character(0),
      captured_warnings
    )
    detail_text <- if (length(details) > 0L) {
      paste(details, collapse = "; ")
    } else {
      "no detail"
    }
    .ps_abort(
      "%s stratified Cox reference survival::coxph() failed or emitted warning(s) (separation / monotone likelihood / non-convergence / singular information); captured: %s.",
      label,
      detail_text
    )
  }
  coefficients <- tryCatch(
    stats::coef(fit),
    error = function(e) NULL
  )
  coefficient_names <- names(coefficients)
  if (!is.numeric(coefficients) || length(coefficients) != 1L ||
      is.null(coefficient_names) || length(coefficient_names) != 1L ||
      is.na(coefficient_names[[1L]]) ||
      !identical(coefficient_names[[1L]], "treatment") ||
      is.na(coefficients[[1L]]) || !is.finite(coefficients[[1L]])) {
    .ps_abort(
      "%s stratified Cox reference survival::coxph() did not produce one finite numeric treatment coefficient named 'treatment'.",
      label
    )
  }
  fit_loglik <- fit$loglik
  if (!is.numeric(fit_loglik) || length(fit_loglik) < 1L ||
      anyNA(fit_loglik) || any(!is.finite(fit_loglik))) {
    .ps_abort(
      "%s stratified Cox reference survival::coxph() produced a non-finite log-likelihood.",
      label
    )
  }
  beta_value <- as.double(unname(coefficients[[1L]]))
  evaluated <- .ps_eval_stratified_breslow_cox(
    beta = beta_value,
    treatment = treatment_values,
    time = time_values,
    status = status_values,
    stratum_id = stratum_values
  )
  if (!is.finite(evaluated$loglik) || !is.finite(evaluated$score) ||
      !is.finite(evaluated$info)) {
    .ps_abort(
      "%s stratified Cox reference independent Breslow evaluation produced non-finite log-likelihood, score, or observed Fisher information.",
      label
    )
  }
  n_events <- as.integer(sum(status_values))
  stationarity_tolerance <- 1e-4 * max(1, n_events)
  if (abs(evaluated$score) > stationarity_tolerance) {
    .ps_abort(
      "%s stratified Cox reference failed independent Breslow stationarity check: |score| %.6g exceeds tolerance %.6g at treatment coefficient %.6g.",
      label,
      abs(evaluated$score),
      stationarity_tolerance,
      beta_value
    )
  }
  if (evaluated$info <= 1e-6) {
    .ps_abort(
      "%s stratified Cox reference observed Fisher information %.6g must be finite and strictly greater than 1e-6 (separation / singular information).",
      label,
      evaluated$info
    )
  }
  list(
    beta = beta_value,
    loglik = as.double(evaluated$loglik),
    score = as.double(evaluated$score),
    info = as.double(evaluated$info),
    treatment = treatment_values,
    time = time_values,
    status = status_values,
    stratum_id = stratum_values,
    n_events = n_events,
    n_informative_strata = n_informative_strata
  )
}

.ps_verify_and_summarize_stratified_cox <- function(
    model,
    population,
    label,
    follow_up_mode,
    risk_window_start,
    balance_summary,
    equipoise_fraction) {
  if (!is.character(label) || length(label) != 1L || is.na(label) ||
      !nzchar(trimws(label))) {
    .ps_abort(
      "Stratified Cox verification label must be one nonmissing nonblank character string."
    )
  }
  label <- unname(label)
  if (!is.character(follow_up_mode) || length(follow_up_mode) != 1L ||
      is.na(follow_up_mode) ||
      !(follow_up_mode %in% c("on_treatment", "itt_365"))) {
    .ps_abort(
      "%s follow_up_mode must be exactly 'on_treatment' or 'itt_365' (no partial matching).",
      label
    )
  }
  follow_up_mode <- unname(follow_up_mode)
  if (is.null(risk_window_start) || !is.numeric(risk_window_start) ||
      length(risk_window_start) != 1L || is.na(risk_window_start) ||
      !is.finite(risk_window_start) ||
      risk_window_start != floor(risk_window_start) ||
      risk_window_start < 1 ||
      risk_window_start > .Machine$integer.max) {
    .ps_abort(
      "%s risk_window_start must be a single finite positive whole-number day offset (>= 1).",
      label
    )
  }
  risk_window_start <- as.integer(unname(risk_window_start))
  if (!is.list(balance_summary) ||
      !all(c("max_abs_smd_before", "max_abs_smd_after") %in%
        names(balance_summary))) {
    .ps_abort(
      "%s balance_summary must be a list containing max_abs_smd_before and max_abs_smd_after.",
      label
    )
  }
  smd_before <- balance_summary[["max_abs_smd_before"]]
  smd_after <- balance_summary[["max_abs_smd_after"]]
  if (!is.numeric(smd_before) || length(smd_before) != 1L ||
      is.na(smd_before) || !is.finite(smd_before) ||
      smd_before < 0 ||
      !is.numeric(smd_after) || length(smd_after) != 1L ||
      is.na(smd_after) || !is.finite(smd_after) ||
      smd_after < 0) {
    .ps_abort(
      "%s balance_summary max_abs_smd_before and max_abs_smd_after must be finite nonnegative numeric scalars.",
      label
    )
  }
  smd_before <- as.double(smd_before)
  smd_after <- as.double(smd_after)
  if (!is.numeric(equipoise_fraction) ||
      length(equipoise_fraction) != 1L ||
      is.na(equipoise_fraction) ||
      !is.finite(equipoise_fraction) ||
      equipoise_fraction < 0 || equipoise_fraction > 1) {
    .ps_abort(
      "%s equipoise_fraction must be one finite numeric value in [0, 1].",
      label
    )
  }
  equipoise_fraction <- as.double(unname(equipoise_fraction))
  if (!inherits(model, "OutcomeModel") || !is.list(model)) {
    .ps_abort(
      "%s must be a CohortMethod OutcomeModel object.",
      label
    )
  }
  status <- model$outcomeModelStatus
  if (!is.character(status) || length(status) != 1L || is.na(status) ||
      !identical(status, "OK")) {
    status_text <- if (length(status) == 0L) {
      "<missing>"
    } else {
      paste(as.character(status), collapse = ", ")
    }
    .ps_abort(
      "%s Cox model did not return status 'OK'; status was '%s'.",
      label,
      status_text
    )
  }
  if (!identical(model$outcomeModelStratified, TRUE)) {
    .ps_abort(
      "%s Cox model must have outcomeModelStratified identical to TRUE.",
      label
    )
  }
  if (!identical(model$outcomeModelUseCovariates, FALSE)) {
    .ps_abort(
      "%s Cox model must have outcomeModelUseCovariates identical to FALSE.",
      label
    )
  }
  if (!is.null(model$outcomeModelType) &&
      !(is.character(model$outcomeModelType) &&
        length(model$outcomeModelType) == 1L &&
        identical(model$outcomeModelType, "cox"))) {
    .ps_abort(
      "%s Cox model outcomeModelType must be 'cox'.",
      label
    )
  }
  if (!is.data.frame(population) || nrow(population) == 0L) {
    .ps_abort(
      "%s population must be a nonempty data.frame from CohortMethod stratification or matching.",
      label
    )
  }
  required_population_columns <- c(
    "treatment", "outcomeCount", "survivalTime", "stratumId"
  )
  missing_population_columns <- setdiff(
    required_population_columns,
    names(population)
  )
  if (length(missing_population_columns) > 0L) {
    .ps_abort(
      "%s population is missing required column(s): %s.",
      label,
      paste(missing_population_columns, collapse = ", ")
    )
  }
  n <- nrow(population)
  treatment <- population$treatment
  outcome <- population$outcomeCount
  time <- population$survivalTime
  stratum_id <- population$stratumId
  if (!is.numeric(treatment) || length(treatment) != n ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .ps_abort(
      "%s population treatment must contain finite binary 0/1 numeric values.",
      label
    )
  }
  if (!is.numeric(outcome) || length(outcome) != n || anyNA(outcome) ||
      any(!is.finite(outcome)) || !all(outcome %in% c(0, 1))) {
    .ps_abort(
      "%s population outcomeCount must contain finite binary 0/1 numeric values.",
      label
    )
  }
  if (!is.numeric(time) || length(time) != n || anyNA(time) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .ps_abort(
      "%s population survivalTime must contain finite positive numeric values.",
      label
    )
  }
  if (!is.numeric(stratum_id) || length(stratum_id) != n ||
      anyNA(stratum_id) || any(!is.finite(stratum_id)) ||
      any(stratum_id != floor(stratum_id)) ||
      any(stratum_id > .Machine$integer.max) ||
      any(stratum_id < -.Machine$integer.max)) {
    .ps_abort(
      "%s population stratumId must contain finite non-missing whole-number identifiers within integer range.",
      label
    )
  }
  treatment <- as.numeric(treatment)
  outcome <- as.integer(outcome)
  person_key <- if ("personSeqId" %in% names(population)) {
    population$personSeqId
  } else if ("rowId" %in% names(population)) {
    population$rowId
  } else {
    seq_len(n)
  }
  expected_population_counts <- c(
    targetPersons = length(unique(person_key[treatment == 1])),
    comparatorPersons = length(unique(person_key[treatment == 0])),
    targetExposures = sum(treatment == 1),
    comparatorExposures = sum(treatment == 0)
  )
  event_indicator <- as.integer(outcome != 0L)
  expected_outcome_counts <- c(
    targetPersons = length(unique(
      person_key[treatment == 1 & event_indicator == 1L]
    )),
    comparatorPersons = length(unique(
      person_key[treatment == 0 & event_indicator == 1L]
    )),
    targetExposures = sum(
      treatment == 1 & event_indicator == 1L
    ),
    comparatorExposures = sum(
      treatment == 0 & event_indicator == 1L
    ),
    targetOutcomes = sum(event_indicator[treatment == 1]),
    comparatorOutcomes = sum(event_indicator[treatment == 0])
  )
  validate_count_table <- function(table, table_name, expected) {
    required_fields <- names(expected)
    if (!is.data.frame(table) || nrow(table) != 1L ||
        !all(required_fields %in% names(table))) {
      .ps_abort(
        "%s Cox model %s must be a one-row data.frame containing fields %s.",
        label,
        table_name,
        paste(required_fields, collapse = ", ")
      )
    }
    for (field in required_fields) {
      column <- table[[field]]
      observed <- if (is.numeric(column) && length(column) == 1L &&
          !is.na(column[[1L]]) && is.finite(column[[1L]])) {
        as.numeric(column[[1L]])
      } else {
        NA_real_
      }
      expected_value <- as.numeric(expected[[field]])
      if (is.na(observed) || observed != expected_value) {
        observed_text <- if (length(column) == 1L) {
          format(column[[1L]], trim = TRUE)
        } else {
          "<invalid>"
        }
        .ps_abort(
          "%s Cox model %s$%s is %s, expected %s matching population.",
          label,
          table_name,
          field,
          observed_text,
          format(expected_value, trim = TRUE)
        )
      }
    }
    invisible(TRUE)
  }
  validate_count_table(
    table = model$populationCounts,
    table_name = "populationCounts",
    expected = expected_population_counts
  )
  validate_count_table(
    table = model$outcomeCounts,
    table_name = "outcomeCounts",
    expected = expected_outcome_counts
  )
  celecoxib_n <- as.integer(sum(treatment == 1))
  celecoxib_events <- as.integer(sum(event_indicator[treatment == 1]))
  comparator_n <- as.integer(sum(treatment == 0))
  comparator_events <- as.integer(sum(event_indicator[treatment == 0]))
  treatment_id <- model$outcomeModelTreatmentVarId
  if (!is.numeric(treatment_id) || length(treatment_id) != 1L ||
      is.na(treatment_id) || !is.finite(treatment_id) ||
      treatment_id != floor(treatment_id) || treatment_id <= 0) {
    .ps_abort(
      "%s Cox model outcomeModelTreatmentVarId must be one finite positive whole-number covariate ID.",
      label
    )
  }
  treatment_key <- format(
    treatment_id,
    trim = TRUE,
    scientific = FALSE
  )
  coefficients <- model$outcomeModelCoefficients
  coefficient_names <- names(coefficients)
  if (!is.numeric(coefficients) || length(coefficients) != 1L ||
      is.null(coefficient_names) || length(coefficient_names) != 1L ||
      is.na(coefficient_names[[1L]]) ||
      !identical(coefficient_names[[1L]], treatment_key) ||
      is.na(coefficients[[1L]]) || !is.finite(coefficients[[1L]])) {
    .ps_abort(
      "%s Cox model must contain exactly one finite treatment coefficient matching outcomeModelTreatmentVarId '%s'.",
      label,
      treatment_key
    )
  }
  treatment_coefficient <- as.double(unname(coefficients[[1L]]))
  treatment_estimate <- model$outcomeModelTreatmentEstimate
  required_estimate_fields <- c("logRr", "logLb95", "logUb95", "seLogRr")
  if (!is.data.frame(treatment_estimate) ||
      nrow(treatment_estimate) != 1L ||
      !all(required_estimate_fields %in% names(treatment_estimate))) {
    .ps_abort(
      "%s Cox model outcomeModelTreatmentEstimate must be a one-row data.frame containing fields %s.",
      label,
      paste(required_estimate_fields, collapse = ", ")
    )
  }
  extract_treatment_value <- function(field) {
    column <- treatment_estimate[[field]]
    if (!is.numeric(column) || length(column) != 1L ||
        is.na(column[[1L]]) || !is.finite(column[[1L]])) {
      observed <- if (length(column) == 1L) {
        format(column[[1L]], trim = TRUE)
      } else {
        "<missing>"
      }
      .ps_abort(
        "%s Cox model outcomeModelTreatmentEstimate$%s must be one finite numeric value; observed %s.",
        label,
        field,
        observed
      )
    }
    as.double(unname(column[[1L]]))
  }
  log_hr <- extract_treatment_value("logRr")
  log_lb <- extract_treatment_value("logLb95")
  log_ub <- extract_treatment_value("logUb95")
  se_log_hr <- extract_treatment_value("seLogRr")
  coefficient_tolerance <- 1e-8 * max(1, abs(treatment_coefficient))
  if (abs(log_hr - treatment_coefficient) > coefficient_tolerance) {
    .ps_abort(
      "%s Cox model treatment log HR %.6g does not agree with named treatment coefficient %.6g for covariate ID '%s'.",
      label,
      log_hr,
      treatment_coefficient,
      treatment_key
    )
  }
  if (!(log_lb < log_ub)) {
    .ps_abort(
      "%s Cox model log-scale 95%% profile-likelihood CI bounds must be ordered: [%s, %s].",
      label,
      format(log_lb, trim = TRUE),
      format(log_ub, trim = TRUE)
    )
  }
  if (log_hr < log_lb || log_hr > log_ub) {
    .ps_abort(
      "%s Cox model log-scale 95%% profile-likelihood CI [%s, %s] must contain the treatment log HR %s.",
      label,
      format(log_lb, trim = TRUE),
      format(log_ub, trim = TRUE),
      format(log_hr, trim = TRUE)
    )
  }
  hazard_ratio <- exp(log_hr)
  ci_lower <- exp(log_lb)
  ci_upper <- exp(log_ub)
  hr_values <- c(hazard_ratio, ci_lower, ci_upper)
  if (any(!is.finite(hr_values)) || any(hr_values <= 0) ||
      !(ci_lower < ci_upper) ||
      hazard_ratio < ci_lower || hazard_ratio > ci_upper) {
    .ps_abort(
      "%s Cox model hazard ratio and 95%% profile-likelihood CI must be finite, strictly positive, and ordered (HR %.6g, 95%% CI [%.6g, %.6g]).",
      label,
      hazard_ratio,
      ci_lower,
      ci_upper
    )
  }
  if (se_log_hr <= 0) {
    .ps_abort(
      "%s Cox model outcomeModelTreatmentEstimate$seLogRr must be finite and positive; observed %.6g.",
      label,
      se_log_hr
    )
  }
  expected_se <- (log_ub - log_lb) / (2 * stats::qnorm(0.975))
  se_tolerance <- 1e-6 * max(1, expected_se)
  if (abs(se_log_hr - expected_se) > se_tolerance) {
    .ps_abort(
      "%s Cox model outcomeModelTreatmentEstimate$seLogRr %.8g is inconsistent with the expected width derived from the lower and upper 95%% profile-likelihood CI bounds (expected %.8g, difference %.8g, tolerance %.8g).",
      label,
      se_log_hr,
      expected_se,
      abs(se_log_hr - expected_se),
      se_tolerance
    )
  }
  model_loglik <- model$outcomeModelLogLikelihood
  if (!is.numeric(model_loglik) || length(model_loglik) != 1L ||
      is.na(model_loglik) || !is.finite(model_loglik)) {
    .ps_abort(
      "%s Cox model outcomeModelLogLikelihood must be one finite numeric value.",
      label
    )
  }
  model_loglik <- as.double(unname(model_loglik))
  reference <- .ps_fit_stratified_breslow_reference(
    population = population,
    label = label
  )
  treatment_tolerance <- 1e-4 * max(1, abs(reference$beta))
  if (abs(log_hr - reference$beta) > treatment_tolerance) {
    .ps_abort(
      "%s Cox model treatment log HR %.6g disagrees with the independent stratified Breslow reference %.6g (difference %.6g, tolerance %.6g).",
      label,
      log_hr,
      reference$beta,
      abs(log_hr - reference$beta),
      treatment_tolerance
    )
  }
  loglik_tolerance <- 1e-4 * max(1, abs(reference$loglik))
  if (abs(model_loglik - reference$loglik) > loglik_tolerance) {
    .ps_abort(
      "%s Cox model outcomeModelLogLikelihood %.6g disagrees with the independent stratified Breslow reference log-likelihood %.6g (difference %.6g, tolerance %.6g).",
      label,
      model_loglik,
      reference$loglik,
      abs(model_loglik - reference$loglik),
      loglik_tolerance
    )
  }
  target_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  cutoff_tolerance <- 5e-3
  profile_bounds <- list(lower = log_lb, upper = log_ub)
  for (bound_name in names(profile_bounds)) {
    bound_value <- profile_bounds[[bound_name]]
    profile_loglik <- .ps_eval_stratified_breslow_cox(
      beta = bound_value,
      treatment = reference$treatment,
      time = reference$time,
      status = reference$status,
      stratum_id = reference$stratum_id
    )$loglik
    drop <- reference$loglik - profile_loglik
    if (!is.finite(profile_loglik) || !is.finite(drop) ||
        abs(drop - target_drop) > cutoff_tolerance) {
      .ps_abort(
        "%s Cox model %s 95%% profile-likelihood CI bound %.6g failed the independent stratified Breslow cutoff check: observed log-likelihood drop %.6g, expected %.4f (tolerance %.3g).",
        label,
        bound_name,
        bound_value,
        drop,
        target_drop,
        cutoff_tolerance
      )
    }
  }
  data.frame(
    model = label,
    status = "OK",
    status_reason = NA_character_,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    hazard_ratio = as.double(hazard_ratio),
    ci_95_lower = as.double(ci_lower),
    ci_95_upper = as.double(ci_upper),
    log_hr = as.double(log_hr),
    se_log_hr = as.double(se_log_hr),
    celecoxib_n = as.integer(celecoxib_n),
    celecoxib_events = as.integer(celecoxib_events),
    comparator_n = as.integer(comparator_n),
    comparator_events = as.integer(comparator_events),
    max_abs_smd_before = as.double(smd_before),
    max_abs_smd_after = as.double(smd_after),
    equipoise_fraction = as.double(equipoise_fraction),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.ps_build_unestimable_matched_result <- function(
    follow_up_mode,
    risk_window_start,
    equipoise_fraction,
    reason,
    matched_population = NULL,
    balance_matched = NULL,
    balance_summary = NULL,
    raw_outcome_model_status = NA_character_) {
  if (!is.character(follow_up_mode) || length(follow_up_mode) != 1L ||
      is.na(follow_up_mode) ||
      !(follow_up_mode %in% c("on_treatment", "itt_365"))) {
    .ps_abort(
      "PS-matched follow_up_mode must be exactly 'on_treatment' or 'itt_365' (no partial matching)."
    )
  }
  follow_up_mode <- unname(follow_up_mode)
  if (is.null(risk_window_start) || !is.numeric(risk_window_start) ||
      length(risk_window_start) != 1L || is.na(risk_window_start) ||
      !is.finite(risk_window_start) ||
      risk_window_start != floor(risk_window_start) ||
      risk_window_start < 1 ||
      risk_window_start > .Machine$integer.max) {
    .ps_abort(
      "PS-matched risk_window_start must be a single finite positive whole-number day offset (>= 1)."
    )
  }
  risk_window_start <- as.integer(unname(risk_window_start))
  if (!is.numeric(equipoise_fraction) ||
      length(equipoise_fraction) != 1L ||
      is.na(equipoise_fraction) ||
      !is.finite(equipoise_fraction) ||
      equipoise_fraction < 0 || equipoise_fraction > 1) {
    .ps_abort(
      "PS-matched equipoise_fraction must be one finite numeric value in [0, 1]."
    )
  }
  equipoise_fraction <- as.double(unname(equipoise_fraction))
  if (!is.character(reason) || length(reason) != 1L || is.na(reason) ||
      !nzchar(trimws(reason))) {
    .ps_abort(
      "PS-matched UNESTIMABLE reason must be one nonmissing nonblank character string."
    )
  }
  reason <- unname(reason)
  n_matched_celecoxib <- 0L
  n_matched_comparator <- 0L
  n_events_celecoxib <- 0L
  n_events_comparator <- 0L
  n_matched_strata <- 0L
  if (!is.null(matched_population) && !is.data.frame(matched_population)) {
    n_matched_celecoxib <- NA_integer_
    n_matched_comparator <- NA_integer_
    n_events_celecoxib <- NA_integer_
    n_events_comparator <- NA_integer_
    n_matched_strata <- NA_integer_
  } else if (!is.null(matched_population) && nrow(matched_population) > 0L) {
    n_matched_celecoxib <- NA_integer_
    n_matched_comparator <- NA_integer_
    n_events_celecoxib <- NA_integer_
    n_events_comparator <- NA_integer_
    n_matched_strata <- NA_integer_
    n_matched <- nrow(matched_population)
    treatment_valid <- "treatment" %in% names(matched_population)
    if (treatment_valid) {
      matched_treatment <- matched_population$treatment
      treatment_valid <- is.numeric(matched_treatment) &&
        length(matched_treatment) == n_matched &&
        !anyNA(matched_treatment) &&
        all(is.finite(matched_treatment)) &&
        all(matched_treatment %in% c(0, 1))
    }
    outcome_valid <- "outcomeCount" %in% names(matched_population)
    if (outcome_valid) {
      matched_outcome <- matched_population$outcomeCount
      outcome_valid <- is.numeric(matched_outcome) &&
        length(matched_outcome) == n_matched &&
        !anyNA(matched_outcome) &&
        all(is.finite(matched_outcome)) &&
        all(matched_outcome %in% c(0, 1))
    }
    if (treatment_valid) {
      n_matched_celecoxib <- as.integer(sum(matched_treatment == 1))
      n_matched_comparator <- as.integer(sum(matched_treatment == 0))
      if (outcome_valid) {
        n_events_celecoxib <- as.integer(sum(
          matched_outcome[matched_treatment == 1] == 1
        ))
        n_events_comparator <- as.integer(sum(
          matched_outcome[matched_treatment == 0] == 1
        ))
      }
    }
    if ("stratumId" %in% names(matched_population)) {
      matched_strata <- matched_population$stratumId
      if (is.numeric(matched_strata) &&
          length(matched_strata) == n_matched &&
          !anyNA(matched_strata) &&
          all(is.finite(matched_strata)) &&
          all(matched_strata == floor(matched_strata))) {
        n_matched_strata <- as.integer(length(unique(matched_strata)))
      }
    }
  }
  valid_smd_scalar <- function(value) {
    is.numeric(value) &&
      length(value) == 1L &&
      !is.na(value) &&
      is.finite(value) &&
      value >= 0
  }
  smd_before <- NA_real_
  smd_after <- NA_real_
  if (is.list(balance_summary) &&
      all(c("max_abs_smd_before", "max_abs_smd_after") %in%
        names(balance_summary))) {
    summary_before <- balance_summary[["max_abs_smd_before"]]
    summary_after <- balance_summary[["max_abs_smd_after"]]
    if (valid_smd_scalar(summary_before)) {
      smd_before <- as.double(summary_before)
    }
    if (valid_smd_scalar(summary_after)) {
      smd_after <- as.double(summary_after)
    }
  }
  if ((is.na(smd_before) || is.na(smd_after)) &&
      is.data.frame(balance_matched) &&
      nrow(balance_matched) > 0L) {
    derived_summary <- tryCatch(
      .ps_summarize_balance(balance_matched, label = "PS-matched"),
      error = function(e) NULL
    )
    if (is.list(derived_summary)) {
      if (is.na(smd_before) &&
          valid_smd_scalar(derived_summary[["max_abs_smd_before"]])) {
        smd_before <- as.double(
          derived_summary[["max_abs_smd_before"]]
        )
      }
      if (is.na(smd_after) &&
          valid_smd_scalar(derived_summary[["max_abs_smd_after"]])) {
        smd_after <- as.double(
          derived_summary[["max_abs_smd_after"]]
        )
      }
    }
  }
  raw_status <- .ps_core_normalize_raw_status(raw_outcome_model_status)
  estimate_row <- data.frame(
    model = "PS-matched",
    status = "UNESTIMABLE",
    status_reason = reason,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    hazard_ratio = NA_real_,
    ci_95_lower = NA_real_,
    ci_95_upper = NA_real_,
    log_hr = NA_real_,
    se_log_hr = NA_real_,
    celecoxib_n = as.integer(n_matched_celecoxib),
    celecoxib_events = as.integer(n_events_celecoxib),
    comparator_n = as.integer(n_matched_comparator),
    comparator_events = as.integer(n_events_comparator),
    max_abs_smd_before = as.double(smd_before),
    max_abs_smd_after = as.double(smd_after),
    equipoise_fraction = as.double(equipoise_fraction),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  diagnostics <- list(
    status = "UNESTIMABLE",
    reason = reason,
    n_matched_celecoxib = as.integer(n_matched_celecoxib),
    n_matched_comparator = as.integer(n_matched_comparator),
    n_events_celecoxib = as.integer(n_events_celecoxib),
    n_events_comparator = as.integer(n_events_comparator),
    n_matched_strata = as.integer(n_matched_strata),
    max_abs_smd_before = as.double(smd_before),
    max_abs_smd_after = as.double(smd_after),
    matched_population = matched_population,
    balance_matched = balance_matched,
    raw_outcome_model_status = raw_status
  )
  list(
    estimate_row = estimate_row,
    matched_model = NULL,
    diagnostics = diagnostics
  )
}

.ps_run_optional_matching <- function(
    ps,
    cohort_method_data,
    follow_up_mode,
    risk_window_start,
    equipoise_fraction) {
  format_optional_reason <- function(prefix, condition) {
    message_text <- conditionMessage(condition)
    if (!is.character(message_text) || length(message_text) != 1L ||
        is.na(message_text) || !nzchar(trimws(message_text))) {
      message_text <- "unknown error"
    }
    paste0(prefix, message_text)
  }
  make_unestimable <- function(
      reason,
      matched_population = NULL,
      balance_matched = NULL,
      balance_summary = NULL,
      raw_outcome_model_status = NA_character_) {
    .ps_build_unestimable_matched_result(
      follow_up_mode = follow_up_mode,
      risk_window_start = risk_window_start,
      equipoise_fraction = equipoise_fraction,
      reason = reason,
      matched_population = matched_population,
      balance_matched = balance_matched,
      balance_summary = balance_summary,
      raw_outcome_model_status = raw_outcome_model_status
    )
  }
  match_error <- NULL
  matched_population <- tryCatch(
    CohortMethod::matchOnPs(
      population = ps,
      matchOnPsArgs = CohortMethod::createMatchOnPsArgs(
        caliper = 0.2,
        caliperScale = "standardized logit",
        maxRatio = 4L,
        allowReverseMatch = FALSE
      )
    ),
    error = function(e) {
      match_error <<- e
      NULL
    }
  )
  if (!is.null(match_error)) {
    return(make_unestimable(
      reason = format_optional_reason("matchOnPs_failed: ", match_error)
    ))
  }
  if (!is.data.frame(matched_population)) {
    if (is.null(matched_population)) {
      return(make_unestimable(reason = "no_matched_subjects"))
    }
    return(make_unestimable(
      reason = "matched_population_invalid: matchOnPs did not return a data.frame",
      matched_population = matched_population
    ))
  }
  if (nrow(matched_population) == 0L) {
    return(make_unestimable(
      reason = "no_matched_subjects",
      matched_population = matched_population
    ))
  }
  if (!all(c("treatment", "outcomeCount") %in%
      names(matched_population))) {
    return(make_unestimable(
      reason = "matched_population_invalid: treatment/outcomeCount columns are missing",
      matched_population = matched_population
    ))
  }
  matched_treatment <- matched_population$treatment
  matched_outcome <- matched_population$outcomeCount
  if (!is.numeric(matched_treatment) ||
      anyNA(matched_treatment) ||
      any(!is.finite(matched_treatment)) ||
      !all(matched_treatment %in% c(0, 1)) ||
      !is.numeric(matched_outcome) ||
      length(matched_outcome) != nrow(matched_population) ||
      anyNA(matched_outcome) ||
      any(!is.finite(matched_outcome)) ||
      !all(matched_outcome %in% c(0, 1))) {
    return(make_unestimable(
      reason = "matched_population_invalid: treatment/outcomeCount must be finite binary 0/1",
      matched_population = matched_population
    ))
  }
  n_cel <- as.integer(sum(matched_treatment == 1))
  n_comp <- as.integer(sum(matched_treatment == 0))
  ev_cel <- as.integer(sum(
    matched_outcome[matched_treatment == 1] == 1
  ))
  ev_comp <- as.integer(sum(
    matched_outcome[matched_treatment == 0] == 1
  ))
  n_strata <- if ("stratumId" %in% names(matched_population)) {
    matched_strata <- matched_population$stratumId
    if (is.numeric(matched_strata) && !anyNA(matched_strata) &&
        all(is.finite(matched_strata))) {
      as.integer(length(unique(matched_strata)))
    } else {
      0L
    }
  } else {
    0L
  }
  if (n_cel == 0L || n_comp == 0L) {
    return(make_unestimable(
      reason = "single_arm_after_matching",
      matched_population = matched_population
    ))
  }
  balance_error <- NULL
  balance_matched <- tryCatch(
    .ps_core_run_covariate_balance(
      cohort_method_data = cohort_method_data,
      population = matched_population
    ),
    error = function(e) {
      balance_error <<- e
      NULL
    }
  )
  balance_summary <- if (!is.null(balance_matched)) {
    tryCatch(
      .ps_summarize_balance(balance_matched, label = "PS-matched"),
      error = function(e) {
        balance_error <<- e
        NULL
      }
    )
  } else {
    NULL
  }
  if (ev_cel == 0L || ev_comp == 0L) {
    return(make_unestimable(
      reason = "zero_events_in_matched_arm",
      matched_population = matched_population,
      balance_matched = balance_matched,
      balance_summary = balance_summary
    ))
  }
  informative_stratum <- FALSE
  if ("stratumId" %in% names(matched_population)) {
    matched_strata <- matched_population$stratumId
    if (is.numeric(matched_strata) && !anyNA(matched_strata) &&
        all(is.finite(matched_strata))) {
      for (stratum_value in unique(matched_strata)) {
        rows <- matched_strata == stratum_value
        if (any(matched_treatment[rows] == 1) &&
            any(matched_treatment[rows] == 0) &&
            any(matched_outcome[rows] == 1)) {
          informative_stratum <- TRUE
          break
        }
      }
    }
  }
  if (!informative_stratum) {
    return(make_unestimable(
      reason = "no_informative_matched_strata",
      matched_population = matched_population,
      balance_matched = balance_matched,
      balance_summary = balance_summary
    ))
  }
  if (!is.null(balance_error)) {
    return(make_unestimable(
      reason = format_optional_reason(
        "matched_balance_failed: ",
        balance_error
      ),
      matched_population = matched_population,
      balance_matched = balance_matched,
      balance_summary = balance_summary
    ))
  }
  fit_error <- NULL
  matched_model <- tryCatch(
    CohortMethod::fitOutcomeModel(
      population = matched_population,
      fitOutcomeModelArgs = .ps_stratified_cox_args()
    ),
    error = function(e) {
      fit_error <<- e
      NULL
    }
  )
  if (!is.null(fit_error)) {
    return(make_unestimable(
      reason = format_optional_reason(
        "matched_outcome_model_failed: ",
        fit_error
      ),
      matched_population = matched_population,
      balance_matched = balance_matched,
      balance_summary = balance_summary
    ))
  }
  raw_status <- .ps_core_normalize_raw_status(
    matched_model$outcomeModelStatus
  )
  verified_row <- tryCatch(
    .ps_verify_and_summarize_stratified_cox(
      model = matched_model,
      population = matched_population,
      label = "PS-matched",
      follow_up_mode = follow_up_mode,
      risk_window_start = risk_window_start,
      balance_summary = balance_summary,
      equipoise_fraction = equipoise_fraction
    ),
    error = function(e) e
  )
  if (inherits(verified_row, "error")) {
    return(make_unestimable(
      reason = format_optional_reason(
        "matched_verification_failed: ",
        verified_row
      ),
      matched_population = matched_population,
      balance_matched = balance_matched,
      balance_summary = balance_summary,
      raw_outcome_model_status = raw_status
    ))
  }
  diagnostics <- list(
    status = "OK",
    reason = NA_character_,
    n_matched_celecoxib = as.integer(n_cel),
    n_matched_comparator = as.integer(n_comp),
    n_events_celecoxib = as.integer(ev_cel),
    n_events_comparator = as.integer(ev_comp),
    n_matched_strata = as.integer(n_strata),
    max_abs_smd_before = as.double(balance_summary$max_abs_smd_before),
    max_abs_smd_after = as.double(balance_summary$max_abs_smd_after),
    matched_population = matched_population,
    balance_matched = balance_matched,
    raw_outcome_model_status = raw_status
  )
  list(
    estimate_row = verified_row,
    matched_model = matched_model,
    diagnostics = diagnostics
  )
}

fit_nsaid_ps_proxy_models <- function(
    study, number_of_strata = 5L, include_matched = TRUE, seed = 42L,
    record_coefficients = NULL) {
  if (!is.null(record_coefficients) && !is.function(record_coefficients)) {
    .ps_abort("record_coefficients must be NULL or a function.")
  }
  if (!is.numeric(number_of_strata) ||
      length(number_of_strata) != 1L ||
      is.na(number_of_strata) ||
      !is.finite(number_of_strata) ||
      number_of_strata != floor(number_of_strata) ||
      number_of_strata < 2 ||
      number_of_strata > .Machine$integer.max) {
    .ps_abort(
      "Invalid number_of_strata: number_of_strata must be a single finite whole number >= 2 within integer range."
    )
  }
  number_of_strata <- as.integer(unname(number_of_strata))
  if (!is.logical(include_matched) ||
      length(include_matched) != 1L ||
      is.na(include_matched)) {
    .ps_abort(
      "Invalid include_matched: include_matched must be a single nonmissing logical value."
    )
  }
  include_matched <- unname(include_matched)
  if (!is.numeric(seed) ||
      length(seed) != 1L ||
      is.na(seed) ||
      !is.finite(seed) ||
      seed != floor(seed) ||
      seed < -.Machine$integer.max ||
      seed > .Machine$integer.max) {
    .ps_abort(
      "Invalid seed: seed must be a single finite whole number within integer range."
    )
  }
  seed <- as.integer(unname(seed))

  validated_study <- .ps_validate_study_inputs(study)
  follow_up_mode <- validated_study$follow_up_mode
  risk_window_start <- validated_study$risk_window_start

  dynamic_descendants <- .ps_resolve_db_nsaid_descendants(study)
  assert_no_instrument_or_exposure_covariates(
    cohort_method_data = study[["cohort_method_data"]],
    forbidden_concept_ids = dynamic_descendants
  )

  population <- study[["population"]]
  population_row_ids <- population$rowId
  extracted_covariates <- tryCatch(
    study[["cohort_method_data"]]$covariates |>
      dplyr::filter(.data$rowId %in% local(population_row_ids)) |>
      dplyr::select("rowId", "covariateId") |>
      dplyr::collect() |>
      as.data.frame(),
    error = function(error) {
      .ps_abort(
        "Could not collect study population covariates from cohort_method_data$covariates: %s",
        conditionMessage(error)
      )
    }
  )
  if (nrow(extracted_covariates) == 0L) {
    .ps_abort(
      "Empty covariate matrix for study$population: cohort_method_data$covariates has no rows for population rowId values."
    )
  }
  n_covariates_extracted <- as.integer(length(unique(
    extracted_covariates$covariateId[!is.na(extracted_covariates$covariateId)]
  )))
  if (n_covariates_extracted < 1L) {
    .ps_abort(
      "Empty covariate matrix for study$population: no nonmissing covariateId values were extracted for population rowId values."
    )
  }

  create_ps_args <- CohortMethod::createCreatePsArgs(
    maxCohortSizeForFitting = 250000L,
    errorOnHighCorrelation = TRUE,
    stopOnError = TRUE,
    prior = Cyclops::createPrior(
      priorType = "laplace",
      exclude = c(0),
      useCrossValidation = TRUE
    ),
    control = Cyclops::createControl(
      noiseLevel = "silent",
      cvType = "auto",
      seed = seed,
      resetCoefficients = TRUE,
      tolerance = 2e-07,
      cvRepetitions = 10L,
      startingVariance = 0.01,
      threads = 1L
    )
  )
  ps <- tryCatch(
    CohortMethod::createPs(
      cohortMethodData = study[["cohort_method_data"]],
      population = population,
      createPsArgs = create_ps_args
    ),
    error = function(error) {
      .ps_abort(
        "Propensity-score fitting (CohortMethod::createPs) failed: %s",
        conditionMessage(error)
      )
    }
  )
  if (!is.data.frame(ps) ||
      nrow(ps) != nrow(population) ||
      !all(c("rowId", "treatment", "propensityScore") %in% names(ps)) ||
      !setequal(ps$rowId, population_row_ids)) {
    .ps_abort(
      "Propensity-score output parity failed: createPs must return one row per study population rowId."
    )
  }
  if (!("preferenceScore" %in% names(ps))) {
    .ps_abort(
      "Propensity-score output is missing preferenceScore from computePreferenceScore()."
    )
  }
  ps_metadata <- attr(ps, "metaData")
  if (!is.list(ps_metadata)) {
    .ps_abort(
      "Propensity-score output must retain attr(ps, 'metaData')."
    )
  }
  ps_error <- ps_metadata$psError
  if (!identical(ps_error, "OK")) {
    observed_error <- if (length(ps_error) == 0L) {
      "<missing>"
    } else {
      .ps_core_format_value(ps_error)
    }
    .ps_abort(
      "Propensity-score fit did not succeed: attr(ps, 'metaData')$psError is '%s', expected 'OK'.",
      observed_error
    )
  }
  propensity_score <- ps$propensityScore
  if (!is.numeric(propensity_score) ||
      length(propensity_score) != nrow(ps) ||
      anyNA(propensity_score) ||
      any(!is.finite(propensity_score)) ||
      any(propensity_score < 0 | propensity_score > 1)) {
    .ps_abort(
      "Propensity scores must be finite numeric values in [0, 1] for every study subject."
    )
  }
  preference_score <- ps$preferenceScore
  if (!is.numeric(preference_score) ||
      length(preference_score) != nrow(ps) ||
      anyNA(preference_score) ||
      any(!is.finite(preference_score)) ||
      any(preference_score < 0 | preference_score > 1)) {
    .ps_abort(
      "Preference scores must be finite numeric values in [0, 1] for every study subject."
    )
  }
  ps_auc <- tryCatch(
    as.double(CohortMethod::computePsAuc(
      data = ps,
      maxRows = as.integer(nrow(ps))
    )),
    error = function(error) {
      .ps_abort(
        "Could not compute propensity-score AUC: %s",
        conditionMessage(error)
      )
    }
  )
  if (!is.numeric(ps_auc) ||
      length(ps_auc) != 1L ||
      is.na(ps_auc) ||
      !is.finite(ps_auc) ||
      ps_auc < 0 ||
      ps_auc > 1) {
    .ps_abort(
      "Propensity-score AUC must be a finite value in [0, 1]; observed %s.",
      .ps_core_format_value(ps_auc)
    )
  }
  equipoise_fraction <- tryCatch(
    as.double(CohortMethod::computeEquipoise(
      ps,
      equipoiseBounds = c(0.3, 0.7)
    )),
    error = function(error) {
      .ps_abort(
        "Could not compute equipoise fraction: %s",
        conditionMessage(error)
      )
    }
  )
  if (!is.numeric(equipoise_fraction) ||
      length(equipoise_fraction) != 1L ||
      is.na(equipoise_fraction) ||
      !is.finite(equipoise_fraction) ||
      equipoise_fraction < 0 ||
      equipoise_fraction > 1) {
    .ps_abort(
      "Equipoise fraction must be a finite value in [0, 1]; observed %s.",
      .ps_core_format_value(equipoise_fraction)
    )
  }
  ps_model_coef <- ps_metadata$psModelCoef
  if (!is.numeric(ps_model_coef) ||
      length(ps_model_coef) < 1L ||
      anyNA(ps_model_coef) ||
      any(!is.finite(ps_model_coef))) {
    .ps_abort(
      "Propensity-score metadata psModelCoef must contain a finite numeric coefficient vector including the intercept."
    )
  }
  if (!is.null(record_coefficients)) {
    record_coefficients(
      model = "propensity_score",
      outcome = "",
      coefficients = ps_model_coef
    )
  }
  n_nonzero_ps_coefficients <- as.integer(sum(ps_model_coef[-1L] != 0))
  ps_prior_variance <- ps_metadata$psModelPriorVariance
  if (!is.numeric(ps_prior_variance) ||
      length(ps_prior_variance) != 1L ||
      is.na(ps_prior_variance) ||
      !is.finite(ps_prior_variance)) {
    .ps_abort(
      "Propensity-score metadata psModelPriorVariance must be one finite numeric value."
    )
  }
  ps_prior_variance <- as.double(ps_prior_variance)

  stratify_args <- CohortMethod::createStratifyByPsArgs(
    numberOfStrata = number_of_strata,
    baseSelection = "all"
  )
  stratified_population <- tryCatch(
    CohortMethod::stratifyByPs(
      population = ps,
      stratifyByPsArgs = stratify_args
    ),
    error = function(error) {
      .ps_abort(
        "Propensity-score stratification (CohortMethod::stratifyByPs) failed: %s",
        conditionMessage(error)
      )
    }
  )
  if (!is.data.frame(stratified_population) ||
      nrow(stratified_population) != nrow(population) ||
      !setequal(stratified_population$rowId, population_row_ids) ||
      !("stratumId" %in% names(stratified_population))) {
    .ps_abort(
      "Propensity-score stratification parity failed: stratifyByPs must retain one row per study population rowId with stratumId."
    )
  }
  strata_ids <- stratified_population$stratumId
  if (!is.numeric(strata_ids) ||
      anyNA(strata_ids) ||
      any(!is.finite(strata_ids)) ||
      any(strata_ids != floor(strata_ids))) {
    .ps_abort(
      "Propensity-score stratification returned missing or non-integer stratumId values."
    )
  }
  n_strata_created <- as.integer(length(unique(strata_ids)))
  if (n_strata_created < 2L) {
    .ps_abort(
      "Propensity-score stratification collapsed to %d stratum; at least 2 strata are required for the primary PS-stratified analysis.",
      n_strata_created
    )
  }

  stratum_assignments <- .ps_build_stratum_assignments(
    stratified_population = stratified_population,
    subject_lookup = validated_study$subject_lookup
  )

  balance_stratified <- tryCatch(
    .ps_core_run_covariate_balance(
      cohort_method_data = study[["cohort_method_data"]],
      population = stratified_population
    ),
    error = function(error) {
      .ps_abort(
        "PS-stratified covariate balance computation failed: %s",
        conditionMessage(error)
      )
    }
  )
  balance_strat_summary <- .ps_summarize_balance(
    balance_stratified,
    label = "PS-stratified"
  )

  stratified_model <- tryCatch(
    CohortMethod::fitOutcomeModel(
      population = stratified_population,
      fitOutcomeModelArgs = .ps_stratified_cox_args()
    ),
    error = function(error) {
      .ps_abort(
        "PS-stratified Cox outcome model fitting failed: %s",
        conditionMessage(error)
      )
    }
  )
  stratified_estimate <- .ps_verify_and_summarize_stratified_cox(
    model = stratified_model,
    population = stratified_population,
    label = "PS-stratified",
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    balance_summary = balance_strat_summary,
    equipoise_fraction = equipoise_fraction
  )
  if (!is.null(record_coefficients)) {
    record_coefficients(
      model = "ps_stratified_cox",
      outcome = "gi_bleeding",
      coefficients = stratified_model$outcomeModelCoefficients,
      treatment_key = format(
        stratified_model$outcomeModelTreatmentVarId,
        trim = TRUE, scientific = FALSE
      )
    )
  }

  if (!isTRUE(include_matched)) {
    estimates <- stratified_estimate
    rownames(estimates) <- NULL
    matched_model <- NULL
    matched_diagnostics <- list(
      status = "NOT_REQUESTED",
      reason = "include_matched = FALSE",
      n_matched_celecoxib = NA_integer_,
      n_matched_comparator = NA_integer_,
      n_events_celecoxib = NA_integer_,
      n_events_comparator = NA_integer_,
      n_matched_strata = NA_integer_,
      max_abs_smd_before = NA_real_,
      max_abs_smd_after = NA_real_,
      matched_population = NULL,
      balance_matched = NULL,
      raw_outcome_model_status = NA_character_
    )
  } else {
    matched_result <- .ps_run_optional_matching(
      ps = ps,
      cohort_method_data = study[["cohort_method_data"]],
      follow_up_mode = follow_up_mode,
      risk_window_start = risk_window_start,
      equipoise_fraction = equipoise_fraction
    )
    estimates <- rbind(stratified_estimate, matched_result$estimate_row)
    rownames(estimates) <- NULL
    matched_model <- matched_result$matched_model
    matched_diagnostics <- matched_result$diagnostics
  }
  if (!is.null(record_coefficients) && !is.null(matched_model)) {
    record_coefficients(
      model = "ps_matched_cox",
      outcome = "gi_bleeding",
      coefficients = matched_model$outcomeModelCoefficients,
      treatment_key = format(
        matched_model$outcomeModelTreatmentVarId,
        trim = TRUE, scientific = FALSE
      )
    )
  }

  ps_diagnostics <- list(
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    seed = seed,
    ps_auc = ps_auc,
    equipoise_fraction = equipoise_fraction,
    number_of_strata_requested = number_of_strata,
    number_of_strata_created = n_strata_created,
    n_covariates_extracted = n_covariates_extracted,
    n_nonzero_ps_coefficients = n_nonzero_ps_coefficients,
    ps_prior_variance = ps_prior_variance,
    max_abs_smd_before = as.double(
      balance_strat_summary$max_abs_smd_before
    ),
    max_abs_smd_after = as.double(
      balance_strat_summary$max_abs_smd_after
    )
  )

  list(
    estimates = estimates,
    ps = ps,
    stratified_population = stratified_population,
    stratum_assignments = stratum_assignments,
    balance_stratified = balance_stratified,
    stratified_model = stratified_model,
    matched_model = matched_model,
    matched_diagnostics = matched_diagnostics,
    ps_diagnostics = ps_diagnostics
  )
}
