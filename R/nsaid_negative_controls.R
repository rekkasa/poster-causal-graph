# Negative-control outcome calibration for the NSAID GI-bleed study.
#
# Sourcing this file has no execution side effects.

.nco_abort <- function(format, ...) {
  stop(sprintf(format, ...), call. = FALSE)
}

.nco_format_value <- function(value) {
  if (length(value) == 0L) {
    return("NA")
  }
  if (length(value) > 1L) {
    rendered <- vapply(
      value,
      function(element) .nco_format_value(element),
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

.nco_preview_values <- function(values, max_items = 5L) {
  count <- length(values)
  if (count == 0L) {
    return("<none>")
  }
  shown <- utils::head(values, max_items)
  rendered <- paste(
    vapply(shown, .nco_format_value, character(1)),
    collapse = ", "
  )
  if (count > max_items) {
    rendered <- sprintf("%s, ... (%d total)", rendered, count)
  }
  rendered
}

.nco_require_columns <- function(data, required, label) {
  if (!is.data.frame(data)) {
    .nco_abort("%s must be a data.frame.", label)
  }
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0L) {
    .nco_abort(
      "%s is missing required column(s): %s.",
      label,
      paste(missing_columns, collapse = ", ")
    )
  }
  invisible(TRUE)
}

.nco_validate_sql_identifier <- function(name, label) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
      !grepl("^[A-Za-z_][A-Za-z0-9_]*$", name)) {
    .nco_abort(
      "Invalid %s %s: %s must be a simple SQL identifier matching ^[A-Za-z_][A-Za-z0-9_]*$.",
      label, .nco_format_value(name), label
    )
  }
  unname(name)
}

.nco_validate_whole_number <- function(
    value, label, min_value = NULL, max_value = .Machine$integer.max) {
  valid <- is.numeric(value) &&
    length(value) == 1L &&
    !is.na(value) &&
    is.finite(value) &&
    value == floor(value) &&
    value <= max_value &&
    (is.null(min_value) || value >= min_value)
  if (!valid) {
    bound_text <- if (is.null(min_value)) {
      sprintf("within integer range <= %s", .nco_format_value(max_value))
    } else {
      sprintf(">= %s and within integer range", .nco_format_value(min_value))
    }
    .nco_abort(
      "Invalid %s %s: %s must be a single finite whole number %s.",
      label, .nco_format_value(value), label, bound_text
    )
  }
  as.integer(unname(value))
}

.nco_coerce_dates <- function(values, label, allow_na = FALSE) {
  if (inherits(values, "Date")) {
    result <- as.Date(values)
  } else if (inherits(values, "POSIXt")) {
    result <- as.Date(values)
  } else if (is.character(values) || is.factor(values)) {
    result <- suppressWarnings(as.Date(as.character(values)))
  } else {
    .nco_abort("%s must contain Date values.", label)
  }
  if (length(result) != length(values)) {
    .nco_abort("%s must preserve the input date length.", label)
  }
  invalid_nonmissing <- is.na(result) & !is.na(values)
  if (any(invalid_nonmissing)) {
    .nco_abort(
      "%s contains invalid date value(s): %s.",
      label,
      .nco_preview_values(as.character(values[invalid_nonmissing]))
    )
  }
  if (!isTRUE(allow_na) && anyNA(result)) {
    .nco_abort("%s must contain nonmissing dates.", label)
  }
  result
}

.nco_validate_method <- function(method) {
  allowed <- c("ps_stratified", "dag_adjusted")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !(method %in% allowed)) {
    observed <- if (is.character(method) && length(method) == 1L) {
      if (is.na(method)) "NA" else sprintf("'%s'", method)
    } else {
      "<invalid>"
    }
    .nco_abort(
      "Invalid method %s: method must be exactly 'ps_stratified' or 'dag_adjusted' (no partial matching).",
      observed
    )
  }
  unname(method)
}

.nco_validate_follow_up_mode <- function(follow_up_mode) {
  allowed <- c("on_treatment", "itt_365")
  if (!is.character(follow_up_mode) || length(follow_up_mode) != 1L ||
      is.na(follow_up_mode) || !(follow_up_mode %in% allowed)) {
    observed <- if (is.character(follow_up_mode) &&
        length(follow_up_mode) == 1L) {
      if (is.na(follow_up_mode)) "NA" else sprintf("'%s'", follow_up_mode)
    } else {
      "<invalid>"
    }
    .nco_abort(
      "Invalid follow_up_mode %s: follow_up_mode must be exactly 'on_treatment' or 'itt_365' (no partial matching).",
      observed
    )
  }
  unname(follow_up_mode)
}

.nco_validate_risk_window_start <- function(risk_window_start) {
  if (is.null(risk_window_start) ||
      !is.numeric(risk_window_start) ||
      length(risk_window_start) != 1L ||
      is.na(risk_window_start) ||
      !is.finite(risk_window_start) ||
      risk_window_start != floor(risk_window_start) ||
      risk_window_start < 1 ||
      risk_window_start > .Machine$integer.max) {
    .nco_abort(
      "Invalid risk_window_start: risk_window_start must be a single finite positive whole number day offset (>= 1)."
    )
  }
  as.integer(unname(risk_window_start))
}

.nco_validate_concepts <- function(nco_concepts, allow_empty = FALSE) {
  if (!is.logical(allow_empty) || length(allow_empty) != 1L ||
      is.na(allow_empty)) {
    .nco_abort(
      "allow_empty must be a single nonmissing logical value."
    )
  }
  .nco_require_columns(
    nco_concepts,
    c("outcome_id", "concept_id", "concept_name"),
    "nco_concepts"
  )
  n_rows <- nrow(nco_concepts)
  if (!isTRUE(allow_empty) && n_rows < 1L) {
    .nco_abort(
      "nco_concepts must contain at least one negative-control concept row."
    )
  }

  outcome_id <- nco_concepts$outcome_id
  if (!is.numeric(outcome_id) || length(outcome_id) != n_rows ||
      anyNA(outcome_id) || any(!is.finite(outcome_id)) ||
      any(outcome_id <= 0) ||
      any(outcome_id != floor(outcome_id)) ||
      any(outcome_id > .Machine$integer.max)) {
    .nco_abort(
      "nco_concepts outcome_id values must be finite positive whole numbers within integer range."
    )
  }
  outcome_id_int <- as.integer(outcome_id)
  reserved <- outcome_id_int[outcome_id_int %in% c(1L, 2L, 3L)]
  if (length(reserved) > 0L) {
    .nco_abort(
      "nco_concepts outcome_id values must not collide with exposure IDs 1, 2 or primary outcome ID 3; observed %s.",
      .nco_preview_values(reserved)
    )
  }
  duplicate_outcome <- unique(outcome_id_int[duplicated(outcome_id_int)])
  if (length(duplicate_outcome) > 0L) {
    .nco_abort(
      "nco_concepts outcome_id values must be distinct; duplicate outcome_id value(s): %s.",
      .nco_preview_values(duplicate_outcome)
    )
  }

  concept_id <- nco_concepts$concept_id
  if (!is.numeric(concept_id) || length(concept_id) != n_rows ||
      anyNA(concept_id) || any(!is.finite(concept_id)) ||
      any(concept_id <= 0) ||
      any(concept_id != floor(concept_id)) ||
      any(concept_id > .Machine$integer.max)) {
    .nco_abort(
      "nco_concepts concept_id values must be finite positive whole numbers within integer range."
    )
  }
  concept_id_int <- as.integer(concept_id)
  duplicate_concept <- unique(concept_id_int[duplicated(concept_id_int)])
  if (length(duplicate_concept) > 0L) {
    .nco_abort(
      "nco_concepts concept_id values must be distinct; duplicate concept_id value(s): %s.",
      .nco_preview_values(duplicate_concept)
    )
  }

  concept_name <- nco_concepts$concept_name
  if (!is.character(concept_name) || length(concept_name) != n_rows ||
      anyNA(concept_name) ||
      any(!nzchar(trimws(concept_name)))) {
    .nco_abort(
      "nco_concepts concept_name must contain nonmissing nonblank character values."
    )
  }

  result <- data.frame(
    outcome_id = outcome_id_int,
    concept_id = concept_id_int,
    concept_name = as.character(concept_name),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

.nco_normalize_canonical <- function(canonical) {
  if (!is.data.frame(canonical)) {
    .nco_abort("canonical must be a data.frame snapshot of study subjects.")
  }
  required <- c(
    "person_id", "cohort_definition_id", "index_date", "spell_start_date",
    "observation_end_date", "available_follow_up_end_date",
    "recorded_gi_bleed_date"
  )
  .nco_require_columns(canonical, required, "canonical")
  if (nrow(canonical) < 1L) {
    .nco_abort("canonical must contain at least one prepared study subject.")
  }
  person_id <- canonical$person_id
  if (!is.character(person_id) || anyNA(person_id) ||
      any(!nzchar(person_id))) {
    .nco_abort(
      "canonical person_id must contain nonmissing nonempty character keys."
    )
  }
  duplicate_person <- unique(person_id[duplicated(person_id)])
  if (length(duplicate_person) > 0L) {
    .nco_abort(
      "canonical person_id contains duplicate key(s): %s.",
      .nco_preview_values(duplicate_person)
    )
  }
  cohort_definition_id <- canonical$cohort_definition_id
  if (!is.numeric(cohort_definition_id) ||
      length(cohort_definition_id) != nrow(canonical) ||
      anyNA(cohort_definition_id) ||
      any(!is.finite(cohort_definition_id)) ||
      any(cohort_definition_id != floor(cohort_definition_id)) ||
      !all(cohort_definition_id %in% c(1, 2))) {
    .nco_abort(
      "canonical cohort_definition_id must contain only whole-number arm IDs 1 and 2."
    )
  }
  result <- canonical
  result$person_id <- as.character(person_id)
  result$cohort_definition_id <- as.integer(cohort_definition_id)
  result$index_date <- .nco_coerce_dates(
    canonical$index_date,
    "canonical index_date"
  )
  result$spell_start_date <- .nco_coerce_dates(
    canonical$spell_start_date,
    "canonical spell_start_date"
  )
  result$observation_end_date <- .nco_coerce_dates(
    canonical$observation_end_date,
    "canonical observation_end_date"
  )
  result$available_follow_up_end_date <- .nco_coerce_dates(
    canonical$available_follow_up_end_date,
    "canonical available_follow_up_end_date"
  )
  result$recorded_gi_bleed_date <- .nco_coerce_dates(
    canonical$recorded_gi_bleed_date,
    "canonical recorded_gi_bleed_date",
    allow_na = TRUE
  )
  if (any(result$spell_start_date > result$index_date) ||
      any(result$index_date > result$observation_end_date) ||
      any(result$index_date > result$available_follow_up_end_date)) {
    .nco_abort(
      "canonical contains inconsistent index, observation, or follow-up dates."
    )
  }
  result
}

.nco_resolve_dag_covariate_map <- function(covariate_map) {
  if (!is.data.frame(covariate_map)) {
    .nco_abort(
      "covariate_map must be a data.frame with node, binding_type, and covariate_id columns."
    )
  }
  missing_columns <- setdiff(
    c("node", "binding_type", "covariate_id"), names(covariate_map)
  )
  if (length(missing_columns) > 0L) {
    .nco_abort(
      "covariate_map is missing required column(s): %s.",
      paste(missing_columns, collapse = ", ")
    )
  }
  if (nrow(covariate_map) < 1L) {
    .nco_abort("covariate_map must contain at least one baseline covariate row.")
  }
  node_values <- covariate_map$node
  if (!is.character(node_values) || anyNA(node_values) ||
      any(!nzchar(trimws(node_values)))) {
    .nco_abort(
      "covariate_map node must contain nonmissing nonblank character values."
    )
  }
  binding_type <- covariate_map$binding_type
  if (!is.character(binding_type) || anyNA(binding_type)) {
    .nco_abort(
      "covariate_map binding_type must contain nonmissing character values."
    )
  }
  allowed_types <- c("demographics", "capr")
  unsupported <- which(!(binding_type %in% allowed_types))
  if (length(unsupported) > 0L) {
    index <- unsupported[[1L]]
    .nco_abort(
      "covariate_map binding_type for node '%s' is unsupported: '%s'; expected 'demographics' or 'capr'.",
      node_values[[index]], binding_type[[index]]
    )
  }
  demographics_rows <- which(binding_type == "demographics")
  capr_rows <- which(binding_type == "capr")
  if (length(demographics_rows) != 1L || length(capr_rows) < 1L ||
      length(demographics_rows) + length(capr_rows) != nrow(covariate_map)) {
    .nco_abort(
      "covariate_map must contain exactly one demographics row and at least one Capr row; found %d demographics and %d Capr row(s).",
      as.integer(length(demographics_rows)),
      as.integer(length(capr_rows))
    )
  }
  ordered_indices <- c(demographics_rows, capr_rows)

  if ("value_type" %in% names(covariate_map)) {
    value_type <- covariate_map$value_type
    if (!(is.character(value_type) || is.factor(value_type)) ||
        anyNA(value_type)) {
      .nco_abort(
        "covariate_map value_type must contain nonmissing character values."
      )
    }
    value_type_labels <- as.character(value_type)
    demographics_value_type <- value_type_labels[[demographics_rows[[1L]]]]
    if (!identical(demographics_value_type, "continuous")) {
      .nco_abort(
        "covariate_map demographics node '%s' must have value_type 'continuous'; found '%s'.",
        node_values[[demographics_rows[[1L]]]],
        demographics_value_type
      )
    }
    capr_value_types <- value_type_labels[capr_rows]
    if (!all(capr_value_types == "binary")) {
      bad <- capr_rows[capr_value_types != "binary"]
      index <- bad[[1L]]
      .nco_abort(
        "covariate_map Capr node '%s' must have value_type 'binary'; found '%s'.",
        node_values[[index]], value_type_labels[[index]]
      )
    }
  }

  map_ids <- covariate_map$covariate_id
  if (!is.numeric(map_ids) || anyNA(map_ids) ||
      any(!is.finite(map_ids)) || any(map_ids <= 0) ||
      any(map_ids != floor(map_ids)) ||
      any(map_ids > .Machine$integer.max)) {
    .nco_abort(
      "covariate_map covariate_id values must be finite positive whole numbers within integer range."
    )
  }
  duplicate_id <- unique(map_ids[duplicated(map_ids)])
  if (length(duplicate_id) > 0L) {
    .nco_abort(
      "covariate_map covariate_id values must be distinct; duplicate covariate_id value(s): %s.",
      .nco_preview_values(duplicate_id)
    )
  }

  term_name <- function(node, binding) {
    if (identical(binding, "demographics")) {
      return("age")
    }
    canonical_names <- c(
      "Recorded prior peptic ulcer disease" = "prior_ulcer",
      "Recorded prior hypertension" = "prior_hypertension",
      "Recorded prior CAD" = "prior_cad",
      "Recorded prior GI bleeding" = "prior_gi_bleed"
    )
    if (node %in% names(canonical_names)) {
      return(unname(canonical_names[[node]]))
    }
    sanitized <- sub("^recorded[[:space:]]+", "", node, ignore.case = TRUE)
    sanitized <- tolower(sanitized)
    sanitized <- gsub("[^a-z0-9]+", "_", sanitized)
    sanitized <- gsub("^_+|_+$", "", sanitized)
    if (!nzchar(sanitized) || sanitized %in% c("treatment", "age")) {
      .nco_abort(
        "Capr covariate_map node '%s' cannot be mapped to a valid Cox term name (sanitized '%s'); term names must be nonempty and must not be 'treatment' or 'age'.",
        node, sanitized
      )
    }
    sanitized
  }

  terms <- character(length(ordered_indices))
  for (k in seq_along(ordered_indices)) {
    index <- ordered_indices[[k]]
    terms[[k]] <- term_name(node_values[[index]], binding_type[[index]])
  }
  duplicate_term <- unique(terms[duplicated(terms)])
  if (length(duplicate_term) > 0L) {
    .nco_abort(
      "covariate_map produces duplicate Cox term name(s): %s.",
      .nco_preview_values(duplicate_term)
    )
  }

  ids <- as.integer(map_ids[ordered_indices])
  names(ids) <- terms
  planned_nodes <- node_values[ordered_indices]
  names(planned_nodes) <- terms
  list(
    planned_ids = ids,
    planned_nodes = planned_nodes,
    binary_names = terms[-1L],
    age_id = ids[["age"]]
  )
}

.nco_validate_study <- function(study, method) {
  if (!is.list(study)) {
    .nco_abort(
      "study must be a list returned by with_nsaid_study_population()."
    )
  }
  required_study_fields <- c(
    "connection_details", "cohort_method_data", "population",
    "covariate_map", "dag_covariate_settings", "canonical",
    "follow_up_mode", "risk_window_start", "cohort_table",
    "cdm_schema", "results_schema", "target_id", "comparator_id"
  )
  missing_fields <- setdiff(required_study_fields, names(study))
  if (length(missing_fields) > 0L) {
    .nco_abort(
      "study is missing required field(s): %s.",
      paste(missing_fields, collapse = ", ")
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
    .nco_abort(
      "cohort_method_data must be a live CohortMethodData Andromeda handle while the study callback runs (closed or invalid handle)."
    )
  }

  follow_up_mode <- .nco_validate_follow_up_mode(study[["follow_up_mode"]])
  risk_window_start <- .nco_validate_risk_window_start(
    study[["risk_window_start"]]
  )
  cohort_table <- study[["cohort_table"]]
  if (!is.character(cohort_table) || length(cohort_table) != 1L ||
      is.na(cohort_table) ||
      !(cohort_table %in% c("cohort", "cohort_on_treatment"))) {
    .nco_abort(
      "Invalid study$cohort_table %s: cohort_table must be exactly 'cohort' or 'cohort_on_treatment'.",
      .nco_format_value(cohort_table)
    )
  }
  expected_cohort_table <- if (identical(follow_up_mode, "on_treatment")) {
    "cohort_on_treatment"
  } else {
    "cohort"
  }
  if (!identical(unname(cohort_table), expected_cohort_table)) {
    .nco_abort(
      "study$cohort_table '%s' is inconsistent with study$follow_up_mode '%s' (expected '%s').",
      cohort_table, follow_up_mode, expected_cohort_table
    )
  }
  cdm_schema <- .nco_validate_sql_identifier(
    study[["cdm_schema"]], "study$cdm_schema"
  )
  results_schema <- .nco_validate_sql_identifier(
    study[["results_schema"]], "study$results_schema"
  )
  target_id <- .nco_validate_whole_number(
    study[["target_id"]], "study$target_id", min_value = 1L
  )
  comparator_id <- .nco_validate_whole_number(
    study[["comparator_id"]], "study$comparator_id", min_value = 1L
  )
  if (!identical(target_id, 1L)) {
    .nco_abort(
      "study$target_id must be 1L for the NSAID target cohort; observed %s.",
      .nco_format_value(target_id)
    )
  }
  if (!identical(comparator_id, 2L)) {
    .nco_abort(
      "study$comparator_id must be 2L for the pooled comparator cohort; observed %s.",
      .nco_format_value(comparator_id)
    )
  }

  connection_details <- study[["connection_details"]]
  server_path <- tryCatch(
    if (is.function(connection_details$server)) {
      connection_details$server()
    } else {
      connection_details$server
    },
    error = function(error) error
  )
  if (inherits(server_path, "error") || !is.character(server_path) ||
      length(server_path) != 1L || is.na(server_path) ||
      !nzchar(trimws(server_path))) {
    detail <- if (inherits(server_path, "error")) {
      conditionMessage(server_path)
    } else {
      .nco_format_value(server_path)
    }
    .nco_abort(
      "study$connection_details must provide a nonempty server path via connection_details$server(); observed %s.",
      detail
    )
  }

  canonical <- .nco_normalize_canonical(study[["canonical"]])

  population <- study[["population"]]
  if (!is.data.frame(population) || nrow(population) < 1L) {
    .nco_abort(
      "study$population must be a nonempty data.frame from createStudyPopulation()."
    )
  }
  .nco_require_columns(
    population, c("rowId", "treatment", "cohortStartDate"), "study$population"
  )
  population_row_id <- population$rowId
  if (!is.numeric(population_row_id) ||
      anyNA(population_row_id) ||
      any(!is.finite(population_row_id)) ||
      any(population_row_id != floor(population_row_id))) {
    .nco_abort(
      "study$population rowId must contain nonmissing finite whole numbers."
    )
  }
  duplicate_population_row <- unique(
    population_row_id[duplicated(population_row_id)]
  )
  if (length(duplicate_population_row) > 0L) {
    .nco_abort(
      "study$population rowId contains duplicate value(s): %s.",
      .nco_preview_values(duplicate_population_row)
    )
  }
  population_treatment <- population$treatment
  if (!is.numeric(population_treatment) ||
      anyNA(population_treatment) ||
      !all(population_treatment %in% c(0, 1))) {
    .nco_abort(
      "study$population treatment must contain only 0 (comparator) and 1 (celecoxib)."
    )
  }
  .nco_coerce_dates(
    population$cohortStartDate, "study$population cohortStartDate"
  )

  .nco_resolve_dag_covariate_map(study[["covariate_map"]])
  if (identical(method, "dag_adjusted")) {
    settings <- study[["dag_covariate_settings"]]
    if (!is.list(settings) || length(settings) < 1L) {
      .nco_abort(
        "study$dag_covariate_settings must be a nonempty list of DAG covariate settings for method 'dag_adjusted'."
      )
    }
    for (index in seq_along(settings)) {
      setting <- settings[[index]]
      if (!is.list(setting) && !inherits(setting, "covariateSettings")) {
        .nco_abort(
          "study$dag_covariate_settings element %d must be a covariateSettings list for method 'dag_adjusted'.",
          as.integer(index)
        )
      }
    }
  }

  list(
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    canonical = canonical,
    server_path = unname(server_path),
    cdm_schema = cdm_schema,
    results_schema = results_schema,
    cohort_table = unname(cohort_table),
    target_id = target_id,
    comparator_id = comparator_id
  )
}

.nco_validate_primary_estimate <- function(primary_estimate, study) {
  if (!is.data.frame(primary_estimate) || nrow(primary_estimate) != 1L) {
    .nco_abort(
      "primary_estimate must be a single-row data.frame from fit_nsaid_outcome_models() or fit_nsaid_ps_proxy_models()."
    )
  }
  required <- c(
    "log_hr", "se_log_hr", "hazard_ratio", "ci_95_lower", "ci_95_upper"
  )
  missing_columns <- setdiff(required, names(primary_estimate))
  if (length(missing_columns) > 0L) {
    .nco_abort(
      "primary_estimate is missing required column(s): %s.",
      paste(missing_columns, collapse = ", ")
    )
  }
  extract_scalar <- function(column_name) {
    column <- primary_estimate[[column_name]]
    value <- column[[1L]]
    if (!is.numeric(column) || length(column) != 1L ||
        is.na(value) || !is.finite(value)) {
      .nco_abort(
        "primary_estimate %s must be one finite numeric value; observed %s.",
        column_name, .nco_format_value(value)
      )
    }
    as.double(unname(value))
  }
  log_hr <- extract_scalar("log_hr")
  se_log_hr <- extract_scalar("se_log_hr")
  hazard_ratio <- extract_scalar("hazard_ratio")
  ci_lower <- extract_scalar("ci_95_lower")
  ci_upper <- extract_scalar("ci_95_upper")
  if (se_log_hr <= 0) {
    .nco_abort(
      "primary_estimate se_log_hr must be finite and strictly positive; observed %s.",
      .nco_format_value(se_log_hr)
    )
  }
  if (hazard_ratio <= 0 || ci_lower <= 0 || ci_upper <= 0) {
    .nco_abort(
      "primary_estimate hazard_ratio, ci_95_lower and ci_95_upper must be strictly positive."
    )
  }
  if (!(ci_lower < hazard_ratio && hazard_ratio < ci_upper)) {
    .nco_abort(
      "primary_estimate hazard_ratio %.6g and 95%% CI [%.6g, %.6g] must be finite, positive, and ordered (ci_95_lower < hazard_ratio < ci_95_upper).",
      hazard_ratio, ci_lower, ci_upper
    )
  }
  expected_hr <- exp(log_hr)
  tolerance <- 1e-6 * max(1, hazard_ratio)
  if (!is.finite(expected_hr) ||
      abs(expected_hr - hazard_ratio) > tolerance) {
    .nco_abort(
      "primary_estimate hazard_ratio %.8g is inconsistent with exp(log_hr) %.8g (difference %.8g, tolerance %.8g).",
      hazard_ratio, expected_hr, abs(expected_hr - hazard_ratio), tolerance
    )
  }

  if ("status" %in% names(primary_estimate)) {
    status_value <- primary_estimate[["status"]][[1L]]
    status_text <- if (length(primary_estimate[["status"]]) == 1L &&
        !is.na(status_value)) {
      as.character(status_value)
    } else {
      "NA"
    }
    if (length(primary_estimate[["status"]]) != 1L ||
        is.na(status_value) || !identical(status_text, "OK")) {
      .nco_abort(
        "primary_estimate status must be 'OK' for calibration; observed '%s'.",
        status_text
      )
    }
  }
  if ("follow_up_mode" %in% names(primary_estimate)) {
    observed_mode <- primary_estimate[["follow_up_mode"]][[1L]]
    observed_mode_text <- if (length(primary_estimate[["follow_up_mode"]]) ==
        1L && !is.na(observed_mode)) {
      as.character(observed_mode)
    } else {
      "NA"
    }
    if (length(primary_estimate[["follow_up_mode"]]) != 1L ||
        is.na(observed_mode) ||
        !identical(observed_mode_text, study[["follow_up_mode"]])) {
      .nco_abort(
        "primary_estimate follow_up_mode '%s' does not match study$follow_up_mode '%s'.",
        observed_mode_text, study[["follow_up_mode"]]
      )
    }
  }
  if ("risk_window_start" %in% names(primary_estimate)) {
    observed_risk <- primary_estimate[["risk_window_start"]][[1L]]
    observed_risk_text <- .nco_format_value(observed_risk)
    valid_observed <- is.numeric(primary_estimate[["risk_window_start"]]) &&
      length(primary_estimate[["risk_window_start"]]) == 1L &&
      !is.na(observed_risk) &&
      is.finite(observed_risk) &&
      observed_risk == floor(observed_risk)
    if (!valid_observed ||
        as.numeric(observed_risk) !=
          as.numeric(study[["risk_window_start"]])) {
      .nco_abort(
        "primary_estimate risk_window_start %s does not match study$risk_window_start %s.",
        observed_risk_text, .nco_format_value(study[["risk_window_start"]])
      )
    }
  }

  list(
    log_hr = log_hr,
    se_log_hr = se_log_hr,
    hazard_ratio = hazard_ratio,
    ci_95_lower = ci_lower,
    ci_95_upper = ci_upper
  )
}

.nco_collect_cohorts <- function(cohort_method_data, label) {
  cohorts <- tryCatch(
    as.data.frame(dplyr::collect(cohort_method_data$cohorts)),
    error = function(error) {
      .nco_abort(
        "Could not collect %s$cohorts: %s",
        label, conditionMessage(error)
      )
    }
  )
  required <- c(
    "rowId", "personId", "treatment", "cohortStartDate",
    "daysFromObsStart", "daysToObsEnd", "daysToCohortEnd"
  )
  .nco_require_columns(cohorts, required, sprintf("%s$cohorts", label))
  row_ids <- cohorts$rowId
  if (!is.numeric(row_ids) || anyNA(row_ids) ||
      any(!is.finite(row_ids)) || any(row_ids != floor(row_ids))) {
    .nco_abort(
      "Cohort extraction %s rowId must contain nonmissing finite whole numbers.",
      label
    )
  }
  duplicate_row <- unique(row_ids[duplicated(row_ids)])
  if (length(duplicate_row) > 0L) {
    .nco_abort(
      "Cohort extraction %s rowId contains duplicate value(s): %s.",
      label, .nco_preview_values(duplicate_row)
    )
  }
  person_ids <- cohorts$personId
  if (!is.character(person_ids) || anyNA(person_ids) ||
      any(!nzchar(person_ids))) {
    .nco_abort(
      "Cohort extraction %s personId must contain nonmissing nonempty character keys.",
      label
    )
  }
  duplicate_person <- unique(person_ids[duplicated(person_ids)])
  if (length(duplicate_person) > 0L) {
    .nco_abort(
      "Cohort extraction %s personId contains duplicate key(s): %s.",
      label, .nco_preview_values(duplicate_person)
    )
  }
  treatment <- cohorts$treatment
  if (!is.numeric(treatment) || anyNA(treatment) ||
      !all(treatment %in% c(0, 1))) {
    .nco_abort(
      "Cohort extraction %s treatment must contain only 0 and 1.",
      label
    )
  }
  cohorts$cohortStartDate <- .nco_coerce_dates(
    cohorts$cohortStartDate,
    sprintf("Cohort extraction %s cohortStartDate", label)
  )
  for (column_name in c(
      "daysFromObsStart", "daysToObsEnd", "daysToCohortEnd")) {
    values <- cohorts[[column_name]]
    if (!is.numeric(values) || length(values) != nrow(cohorts) ||
        anyNA(values) || any(!is.finite(values))) {
      .nco_abort(
        "Cohort extraction %s %s must contain finite nonmissing numeric values.",
        label, column_name
      )
    }
  }
  cohorts
}

.nco_verify_extraction_cohorts <- function(nco_cohorts, canonical) {
  required <- c(
    "rowId", "personId", "treatment", "cohortStartDate",
    "daysFromObsStart", "daysToObsEnd", "daysToCohortEnd"
  )
  .nco_require_columns(nco_cohorts, required, "nco_cohorts")
  canonical_normalized <- .nco_normalize_canonical(canonical)
  canonical_ids <- canonical_normalized$person_id
  nco_person_ids <- nco_cohorts$personId
  if (!is.character(nco_person_ids) || anyNA(nco_person_ids)) {
    .nco_abort(
      "NCO cohort extraction personId must contain nonmissing character keys."
    )
  }
  missing_in_extraction <- setdiff(canonical_ids, nco_person_ids)
  if (length(missing_in_extraction) > 0L) {
    .nco_abort(
      "Cohort extraction parity failed: NCO extraction is missing canonical subject(s): %s.",
      .nco_preview_values(missing_in_extraction)
    )
  }
  extra_in_extraction <- setdiff(nco_person_ids, canonical_ids)
  if (length(extra_in_extraction) > 0L) {
    extra_row_id <- nco_cohorts$rowId[
      match(extra_in_extraction[[1L]], nco_cohorts$personId)
    ]
    .nco_abort(
      "Cohort extraction parity failed: NCO extraction contains subject(s) %s absent from study$canonical (first rowId %s).",
      .nco_preview_values(extra_in_extraction),
      .nco_format_value(extra_row_id)
    )
  }
  aligned_index <- match(canonical_ids, nco_person_ids)
  if (anyNA(aligned_index)) {
    .nco_abort(
      "Cohort extraction parity failed: could not align NCO extraction to canonical subjects."
    )
  }
  aligned_row_ids <- nco_cohorts$rowId[aligned_index]
  observed_treatment <- nco_cohorts$treatment[aligned_index]
  expected_treatment <- ifelse(
    canonical_normalized$cohort_definition_id == 1L, 1, 0
  )
  bad_treatment <- which(
    as.numeric(observed_treatment) != as.numeric(expected_treatment)
  )
  if (length(bad_treatment) > 0L) {
    index <- bad_treatment[[1L]]
    .nco_abort(
      "Cohort extraction parity failed for treatment: subject %s (rowId %s) canonical cohort_definition_id %s expects treatment %s, observed %s.",
      canonical_ids[[index]],
      .nco_format_value(aligned_row_ids[[index]]),
      .nco_format_value(
        canonical_normalized$cohort_definition_id[[index]]
      ),
      .nco_format_value(expected_treatment[[index]]),
      .nco_format_value(observed_treatment[[index]])
    )
  }
  observed_dates <- .nco_coerce_dates(
    nco_cohorts$cohortStartDate[aligned_index],
    "NCO extraction cohortStartDate"
  )
  bad_dates <- which(observed_dates != canonical_normalized$index_date)
  if (length(bad_dates) > 0L) {
    index <- bad_dates[[1L]]
    .nco_abort(
      "Cohort extraction parity failed for cohortStartDate: subject %s (rowId %s) canonical index_date %s, observed %s.",
      canonical_ids[[index]],
      .nco_format_value(aligned_row_ids[[index]]),
      .nco_format_value(canonical_normalized$index_date[[index]]),
      .nco_format_value(observed_dates[[index]])
    )
  }
  expected_days <- list(
    daysFromObsStart = as.integer(
      canonical_normalized$index_date -
        canonical_normalized$spell_start_date
    ),
    daysToObsEnd = as.integer(
      canonical_normalized$observation_end_date -
        canonical_normalized$index_date
    ),
    daysToCohortEnd = as.integer(
      canonical_normalized$available_follow_up_end_date -
        canonical_normalized$index_date
    )
  )
  for (field in names(expected_days)) {
    expected_values <- expected_days[[field]]
    observed_values <- nco_cohorts[[field]][aligned_index]
    bad <- which(
      is.na(observed_values) |
        !is.finite(observed_values) |
        as.numeric(observed_values) != as.numeric(expected_values)
    )
    if (length(bad) > 0L) {
      index <- bad[[1L]]
      .nco_abort(
        "Cohort extraction parity failed for %s: subject %s (rowId %s) expected %s, observed %s.",
        field, canonical_ids[[index]],
        .nco_format_value(aligned_row_ids[[index]]),
        .nco_format_value(expected_values[[index]]),
        .nco_format_value(observed_values[[index]])
      )
    }
  }
  invisible(TRUE)
}

.nco_primary_population_person_ids <- function(
    study, primary_cohorts, canonical) {
  population <- study$population
  .nco_require_columns(
    population, c("rowId", "treatment", "cohortStartDate"), "study$population"
  )
  row_ids <- population$rowId
  if (!is.numeric(row_ids) || anyNA(row_ids) ||
      any(!is.finite(row_ids)) || any(row_ids != floor(row_ids))) {
    .nco_abort(
      "Primary study population parity failed: population rowId must contain nonmissing finite whole numbers."
    )
  }
  duplicate_row <- unique(row_ids[duplicated(row_ids)])
  if (length(duplicate_row) > 0L) {
    .nco_abort(
      "Primary study population parity failed: duplicate population rowId value(s): %s.",
      .nco_preview_values(duplicate_row)
    )
  }
  population_treatment <- population$treatment
  if (!is.numeric(population_treatment) || anyNA(population_treatment) ||
      !all(population_treatment %in% c(0, 1))) {
    .nco_abort(
      "Primary study population parity failed: treatment must contain only 0 and 1."
    )
  }
  cohort_match <- match(row_ids, primary_cohorts$rowId)
  missing_row <- which(is.na(cohort_match))
  if (length(missing_row) > 0L) {
    .nco_abort(
      "Primary study population parity failed: population rowId %s is not present in study$cohort_method_data$cohorts.",
      .nco_format_value(row_ids[[missing_row[[1L]]]])
    )
  }
  person_ids <- primary_cohorts$personId[cohort_match]
  if (anyNA(person_ids) || any(!nzchar(person_ids))) {
    .nco_abort(
      "Primary study population parity failed: could not resolve nonempty person_id keys."
    )
  }
  duplicate_person <- unique(person_ids[duplicated(person_ids)])
  if (length(duplicate_person) > 0L) {
    .nco_abort(
      "Primary study population parity failed: duplicate person_id key(s): %s.",
      .nco_preview_values(duplicate_person)
    )
  }
  canonical_match <- match(person_ids, canonical$person_id)
  missing_canonical <- which(is.na(canonical_match))
  if (length(missing_canonical) > 0L) {
    .nco_abort(
      "Primary study population parity failed: subject %s is absent from study$canonical.",
      person_ids[[missing_canonical[[1L]]]]
    )
  }
  expected_treatment <- ifelse(
    canonical$cohort_definition_id[canonical_match] == 1L, 1, 0
  )
  bad_treatment <- which(
    as.numeric(population$treatment) != as.numeric(expected_treatment)
  )
  if (length(bad_treatment) > 0L) {
    index <- bad_treatment[[1L]]
    .nco_abort(
      "Primary study population parity failed for treatment: subject %s canonical expects %s, observed %s.",
      person_ids[[index]],
      .nco_format_value(expected_treatment[[index]]),
      .nco_format_value(population$treatment[[index]])
    )
  }
  population_dates <- .nco_coerce_dates(
    population$cohortStartDate, "study$population cohortStartDate"
  )
  bad_dates <- which(
    population_dates != canonical$index_date[canonical_match]
  )
  if (length(bad_dates) > 0L) {
    index <- bad_dates[[1L]]
    .nco_abort(
      "Primary study population parity failed for cohortStartDate: subject %s canonical index_date %s, observed %s.",
      person_ids[[index]],
      .nco_format_value(canonical$index_date[[canonical_match[[index]]]]),
      .nco_format_value(population_dates[[index]])
    )
  }
  data.frame(
    row_id = row_ids,
    person_id = as.character(person_ids),
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) |>
    (\(frame) {
      rownames(frame) <- NULL
      frame
    })()
}

.nco_resolve_stratum_lookup <- function(
    study, stratum_assignments, stratified_population) {
  if (is.null(stratum_assignments) && is.null(stratified_population)) {
    .nco_abort(
      "method 'ps_stratified' requires verified stratum_assignments or a legacy stratified_population data.frame."
    )
  }
  if (!is.null(stratum_assignments) && !is.data.frame(stratum_assignments)) {
    .nco_abort(
      "stratum_assignments must be a data.frame or NULL; observed %s.",
      class(stratum_assignments)[[1L]]
    )
  }
  if (!is.null(stratified_population) &&
      !is.data.frame(stratified_population)) {
    .nco_abort(
      "stratified_population must be a data.frame or NULL; observed %s.",
      class(stratified_population)[[1L]]
    )
  }

  canonical <- .nco_normalize_canonical(study$canonical)
  primary_cohorts <- .nco_collect_cohorts(
    study$cohort_method_data, "study$cohort_method_data"
  )
  .nco_verify_extraction_cohorts(primary_cohorts, canonical)
  primary_population <- .nco_primary_population_person_ids(
    study = study,
    primary_cohorts = primary_cohorts,
    canonical = canonical
  )
  retained_ids <- primary_population$person_id

  check_lookup_context <- function(lookup, label) {
    missing_from_lookup <- setdiff(retained_ids, lookup$person_id)
    unexpected_in_lookup <- setdiff(lookup$person_id, retained_ids)
    if (length(missing_from_lookup) > 0L ||
        length(unexpected_in_lookup) > 0L ||
        nrow(lookup) != length(retained_ids)) {
      .nco_abort(
        "%s parity failed against the retained primary study population: assignments contain %d subject(s), retained population has %d subject(s); missing subject(s): [%s]; unexpected subject(s): [%s].",
        label,
        as.integer(nrow(lookup)),
        as.integer(length(retained_ids)),
        .nco_preview_values(missing_from_lookup),
        .nco_preview_values(unexpected_in_lookup)
      )
    }
    cohort_match <- match(lookup$person_id, primary_cohorts$personId)
    missing_cohort <- which(is.na(cohort_match))
    if (length(missing_cohort) > 0L) {
      .nco_abort(
        "%s parity failed: subject %s is absent from study$cohort_method_data$cohorts.",
        label, lookup$person_id[[missing_cohort[[1L]]]]
      )
    }
    canonical_match <- match(lookup$person_id, canonical$person_id)
    missing_canonical <- which(is.na(canonical_match))
    if (length(missing_canonical) > 0L) {
      .nco_abort(
        "%s parity failed: subject %s is absent from study$canonical.",
        label, lookup$person_id[[missing_canonical[[1L]]]]
      )
    }
    expected_treatment <- ifelse(
      canonical$cohort_definition_id[canonical_match] == 1L, 1, 0
    )
    bad_treatment <- which(
      as.numeric(lookup$treatment) != as.numeric(expected_treatment) |
        as.numeric(lookup$treatment) !=
          as.numeric(primary_cohorts$treatment[cohort_match])
    )
    if (length(bad_treatment) > 0L) {
      index <- bad_treatment[[1L]]
      .nco_abort(
        "%s parity failed for treatment: subject %s observed %s, expected %s from canonical/cohorts.",
        label, lookup$person_id[[index]],
        .nco_format_value(lookup$treatment[[index]]),
        .nco_format_value(expected_treatment[[index]])
      )
    }
    bad_date <- which(
      lookup$cohort_start_date != canonical$index_date[canonical_match] |
        lookup$cohort_start_date !=
          primary_cohorts$cohortStartDate[cohort_match]
    )
    if (length(bad_date) > 0L) {
      index <- bad_date[[1L]]
      .nco_abort(
        "%s parity failed for cohort_start_date: subject %s observed %s, expected %s from canonical/cohorts.",
        label, lookup$person_id[[index]],
        .nco_format_value(lookup$cohort_start_date[[index]]),
        .nco_format_value(canonical$index_date[[canonical_match[[index]]]])
      )
    }
    invisible(TRUE)
  }

  validate_stratum_vector <- function(stratum_id, label) {
    if (!is.numeric(stratum_id) || anyNA(stratum_id) ||
        any(!is.finite(stratum_id)) ||
        any(stratum_id != floor(stratum_id)) ||
        any(stratum_id < 1) ||
        any(stratum_id > .Machine$integer.max)) {
      .nco_abort(
        "%s stratum_id must contain finite positive whole stratum IDs within integer range.",
        label
      )
    }
    as.integer(stratum_id)
  }

  assignment_lookup <- NULL
  if (!is.null(stratum_assignments)) {
    required_assignment <- c(
      "person_id", "row_id", "treatment", "cohort_start_date",
      "propensity_score", "preference_score", "stratum_id"
    )
    .nco_require_columns(
      stratum_assignments, required_assignment, "stratum_assignments"
    )
    if (nrow(stratum_assignments) < 1L) {
      .nco_abort("stratum_assignments must contain at least one subject row.")
    }
    person_id <- stratum_assignments$person_id
    if (!is.character(person_id) || anyNA(person_id) ||
        any(!nzchar(person_id))) {
      .nco_abort(
        "stratum_assignments person_id must contain nonmissing nonempty character keys."
      )
    }
    duplicate_person <- unique(person_id[duplicated(person_id)])
    if (length(duplicate_person) > 0L) {
      .nco_abort(
        "Stratum assignment parity failed: duplicate stratum_assignments person_id key(s): %s.",
        .nco_preview_values(duplicate_person)
      )
    }
    row_id <- stratum_assignments$row_id
    if (!is.numeric(row_id) || anyNA(row_id) ||
        any(!is.finite(row_id)) || any(row_id != floor(row_id))) {
      .nco_abort(
        "stratum_assignments row_id must contain nonmissing finite whole numbers."
      )
    }
    duplicate_row <- unique(row_id[duplicated(row_id)])
    if (length(duplicate_row) > 0L) {
      .nco_abort(
        "stratum_assignments row_id contains duplicate value(s): %s.",
        .nco_preview_values(duplicate_row)
      )
    }
    treatment <- stratum_assignments$treatment
    if (!is.numeric(treatment) || anyNA(treatment) ||
        !all(treatment %in% c(0, 1))) {
      .nco_abort(
        "stratum_assignments treatment must contain only 0 and 1."
      )
    }
    cohort_start_date <- .nco_coerce_dates(
      stratum_assignments$cohort_start_date,
      "stratum_assignments cohort_start_date"
    )
    for (score_column in c("propensity_score", "preference_score")) {
      score_values <- stratum_assignments[[score_column]]
      if (!is.numeric(score_values) || anyNA(score_values) ||
          any(!is.finite(score_values)) ||
          any(score_values < 0 | score_values > 1)) {
        .nco_abort(
          "stratum_assignments %s must contain finite numeric values in [0, 1].",
          score_column
        )
      }
    }
    stratum_id <- validate_stratum_vector(
      stratum_assignments$stratum_id, "stratum_assignments"
    )
    assignment_lookup <- data.frame(
      person_id = as.character(person_id),
      treatment = as.integer(treatment),
      cohort_start_date = as.Date(cohort_start_date),
      stratum_id = stratum_id,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    check_lookup_context(assignment_lookup, "stratum_assignments")
    assignment_lookup <- assignment_lookup[
      order(assignment_lookup$person_id, method = "radix"),
      ,
      drop = FALSE
    ]
    rownames(assignment_lookup) <- NULL
  }

  legacy_lookup <- NULL
  if (!is.null(stratified_population)) {
    required_legacy <- c("rowId", "treatment", "cohortStartDate", "stratumId")
    .nco_require_columns(
      stratified_population, required_legacy, "stratified_population"
    )
    if (nrow(stratified_population) < 1L) {
      .nco_abort("stratified_population must contain at least one subject row.")
    }
    row_id <- stratified_population$rowId
    if (!is.numeric(row_id) || anyNA(row_id) ||
        any(!is.finite(row_id)) || any(row_id != floor(row_id))) {
      .nco_abort(
        "stratified_population rowId must contain nonmissing finite whole numbers."
      )
    }
    duplicate_row <- unique(row_id[duplicated(row_id)])
    if (length(duplicate_row) > 0L) {
      .nco_abort(
        "stratified_population rowId contains duplicate value(s): %s.",
        .nco_preview_values(duplicate_row)
      )
    }
    population_row_ids <- study$population$rowId
    missing_row <- setdiff(population_row_ids, row_id)
    unexpected_row <- setdiff(row_id, population_row_ids)
    if (length(missing_row) > 0L || length(unexpected_row) > 0L ||
        nrow(stratified_population) != nrow(study$population)) {
      .nco_abort(
        "Legacy stratified_population rowId parity failed against the retained primary study population: assignments contain %d row(s), retained population has %d row(s); missing rowId(s): [%s]; unexpected rowId(s): [%s].",
        as.integer(nrow(stratified_population)),
        as.integer(nrow(study$population)),
        .nco_preview_values(missing_row),
        .nco_preview_values(unexpected_row)
      )
    }
    cohort_match <- match(row_id, primary_cohorts$rowId)
    missing_cohort <- which(is.na(cohort_match))
    if (length(missing_cohort) > 0L) {
      .nco_abort(
        "Legacy stratified_population parity failed: rowId %s is absent from study$cohort_method_data$cohorts.",
        .nco_format_value(row_id[[missing_cohort[[1L]]]])
      )
    }
    treatment <- stratified_population$treatment
    if (!is.numeric(treatment) || anyNA(treatment) ||
        !all(treatment %in% c(0, 1))) {
      .nco_abort(
        "stratified_population treatment must contain only 0 and 1."
      )
    }
    cohort_start_date <- .nco_coerce_dates(
      stratified_population$cohortStartDate,
      "stratified_population cohortStartDate"
    )
    stratum_id <- validate_stratum_vector(
      stratified_population$stratumId, "stratified_population"
    )
    legacy_lookup <- data.frame(
      person_id = as.character(primary_cohorts$personId[cohort_match]),
      treatment = as.integer(treatment),
      cohort_start_date = as.Date(cohort_start_date),
      stratum_id = stratum_id,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    check_lookup_context(legacy_lookup, "stratified_population")
    legacy_lookup <- legacy_lookup[
      order(legacy_lookup$person_id, method = "radix"),
      ,
      drop = FALSE
    ]
    rownames(legacy_lookup) <- NULL
  }

  if (!is.null(assignment_lookup) && !is.null(legacy_lookup)) {
    if (nrow(assignment_lookup) != nrow(legacy_lookup) ||
        !setequal(assignment_lookup$person_id, legacy_lookup$person_id)) {
      .nco_abort(
        "Stratum assignment conflict: stratum_assignments and stratified_population cover different subject sets."
      )
    }
    legacy_match <- match(
      assignment_lookup$person_id, legacy_lookup$person_id
    )
    if (anyNA(legacy_match)) {
      .nco_abort(
        "Stratum assignment conflict: could not align stratum_assignments and stratified_population by person_id."
      )
    }
    bad_treatment <- which(
      as.integer(assignment_lookup$treatment) !=
        as.integer(legacy_lookup$treatment[legacy_match])
    )
    if (length(bad_treatment) > 0L) {
      index <- bad_treatment[[1L]]
      .nco_abort(
        "Stratum assignment conflict between stratum_assignments and stratified_population for subject %s on treatment: %s versus %s.",
        assignment_lookup$person_id[[index]],
        .nco_format_value(assignment_lookup$treatment[[index]]),
        .nco_format_value(legacy_lookup$treatment[[legacy_match[[index]]]])
      )
    }
    bad_date <- which(
      assignment_lookup$cohort_start_date !=
        legacy_lookup$cohort_start_date[legacy_match]
    )
    if (length(bad_date) > 0L) {
      index <- bad_date[[1L]]
      .nco_abort(
        "Stratum assignment conflict between stratum_assignments and stratified_population for subject %s on cohort_start_date: %s versus %s.",
        assignment_lookup$person_id[[index]],
        .nco_format_value(assignment_lookup$cohort_start_date[[index]]),
        .nco_format_value(
          legacy_lookup$cohort_start_date[[legacy_match[[index]]]]
        )
      )
    }
    bad_stratum <- which(
      as.integer(assignment_lookup$stratum_id) !=
        as.integer(legacy_lookup$stratum_id[legacy_match])
    )
    if (length(bad_stratum) > 0L) {
      index <- bad_stratum[[1L]]
      .nco_abort(
        "Stratum assignment conflict between stratum_assignments and stratified_population for subject %s on stratum_id: %s versus %s.",
        assignment_lookup$person_id[[index]],
        .nco_format_value(assignment_lookup$stratum_id[[index]]),
        .nco_format_value(
          legacy_lookup$stratum_id[[legacy_match[[index]]]]
        )
      )
    }
    lookup <- assignment_lookup
    source <- "both_verified"
  } else if (!is.null(assignment_lookup)) {
    lookup <- assignment_lookup
    source <- "stratum_assignments"
  } else {
    lookup <- legacy_lookup
    source <- "stratified_population"
  }

  n_strata <- length(unique(lookup$stratum_id))
  if (n_strata < 2L) {
    .nco_abort(
      "Verified stratum assignments contain only %d distinct stratum_id value(s); at least 2 strata are required for method 'ps_stratified'.",
      as.integer(n_strata)
    )
  }
  list(
    lookup = lookup,
    source = source,
    n_subjects = as.integer(nrow(lookup))
  )
}

.nco_snapshot_dag_covariates <- function(
    covariate_source, cohorts, planned_ids, subject_ids, label) {
  planned_numeric <- as.numeric(unname(planned_ids))
  covariates <- tryCatch(
    covariate_source |>
      dplyr::filter(.data$covariateId %in% local(planned_numeric)) |>
      dplyr::select("rowId", "covariateId", "covariateValue") |>
      dplyr::collect() |>
      as.data.frame(),
    error = function(error) {
      .nco_abort(
        "Could not collect %s: %s", label, conditionMessage(error)
      )
    }
  )
  .nco_require_columns(
    covariates, c("rowId", "covariateId", "covariateValue"), label
  )
  if (nrow(covariates) > 0L) {
    row_id <- covariates$rowId
    if (!is.numeric(row_id) || anyNA(row_id) ||
        any(!is.finite(row_id)) || any(row_id != floor(row_id))) {
      .nco_abort(
        "%s rowId must contain nonmissing finite whole numbers.", label
      )
    }
    cohort_match <- match(row_id, cohorts$rowId)
    unknown_row <- which(is.na(cohort_match))
    if (length(unknown_row) > 0L) {
      .nco_abort(
        "%s contains covariate rows for unknown extraction rowId %s.",
        label, .nco_format_value(row_id[[unknown_row[[1L]]]])
      )
    }
    person_id <- cohorts$personId[cohort_match]
    covariate_id <- covariates$covariateId
    if (!is.numeric(covariate_id) || anyNA(covariate_id) ||
        any(!is.finite(covariate_id)) ||
        any(covariate_id != floor(covariate_id))) {
      .nco_abort(
        "%s covariateId must contain finite whole numbers.", label
      )
    }
    planned_match <- match(as.numeric(covariate_id), planned_numeric)
    unknown_covariate <- which(is.na(planned_match))
    if (length(unknown_covariate) > 0L) {
      .nco_abort(
        "%s contains unexpected covariateId %s not present in the planned DAG covariate map.",
        label,
        .nco_format_value(covariate_id[[unknown_covariate[[1L]]]])
      )
    }
    covariate_value <- covariates$covariateValue
    if (!is.numeric(covariate_value) || anyNA(covariate_value) ||
        any(!is.finite(covariate_value))) {
      .nco_abort(
        "%s covariateValue must contain finite nonmissing numeric values.",
        label
      )
    }
    duplicate_pair <- which(duplicated(data.frame(
      person_id = as.character(person_id),
      covariate_id = as.integer(covariate_id)
    )))
    if (length(duplicate_pair) > 0L) {
      index <- duplicate_pair[[1L]]
      .nco_abort(
        "%s contains duplicate (person_id, covariateId) pair for subject %s and covariateId %s.",
        label, person_id[[index]],
        .nco_format_value(covariate_id[[index]])
      )
    }
    age_id <- as.integer(planned_ids[["age"]])
    binary_ids <- as.integer(unname(planned_ids[names(planned_ids) != "age"]))
    age_rows <- which(as.integer(covariate_id) == age_id)
    bad_age <- age_rows[
      covariate_value[age_rows] <= 0 |
        !is.finite(covariate_value[age_rows])
    ]
    if (length(bad_age) > 0L) {
      index <- bad_age[[1L]]
      .nco_abort(
        "%s age covariate %s must be finite and positive for subject %s; observed %s.",
        label, .nco_format_value(age_id), person_id[[index]],
        .nco_format_value(covariate_value[[index]])
      )
    }
    binary_rows <- which(as.integer(covariate_id) %in% binary_ids)
    bad_binary <- binary_rows[covariate_value[binary_rows] != 1]
    if (length(bad_binary) > 0L) {
      index <- bad_binary[[1L]]
      .nco_abort(
        "%s binary DAG covariate %s must equal 1 for every emitted row; subject %s observed %s.",
        label, .nco_format_value(covariate_id[[index]]),
        person_id[[index]],
        .nco_format_value(covariate_value[[index]])
      )
    }
    snapshot <- data.frame(
      person_id = as.character(person_id),
      covariate_id = as.integer(covariate_id),
      value = as.double(covariate_value),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else {
    snapshot <- data.frame(
      person_id = character(0),
      covariate_id = integer(0),
      value = double(0),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
  age_id <- as.integer(planned_ids[["age"]])
  age_present <- snapshot$person_id[
    snapshot$covariate_id == age_id
  ]
  missing_age <- setdiff(subject_ids, age_present)
  extra_age <- setdiff(age_present, subject_ids)
  if (length(missing_age) > 0L || length(extra_age) > 0L) {
    .nco_abort(
      "%s age covariate %s metadata coverage failed: missing subject(s) [%s]; unexpected subject(s) [%s].",
      label, .nco_format_value(age_id),
      .nco_preview_values(missing_age),
      .nco_preview_values(extra_age)
    )
  }
  rownames(snapshot) <- NULL
  snapshot
}

.nco_verify_dag_covariate_parity <- function(
    nco_cmd, nco_cohorts, study, resolved_map) {
  if (!is.list(resolved_map) ||
      !all(c("planned_ids", "planned_nodes", "binary_names") %in%
        names(resolved_map))) {
    .nco_abort(
      "resolved_map must contain planned_ids, planned_nodes, and binary_names for DAG covariate parity verification."
    )
  }
  planned_ids <- resolved_map$planned_ids
  planned_nodes <- resolved_map$planned_nodes
  canonical <- .nco_normalize_canonical(study$canonical)
  primary_snapshot <- resolved_map$primary_snapshot
  if (is.null(primary_snapshot)) {
    primary_cohorts <- .nco_collect_cohorts(
      study$cohort_method_data, "study$cohort_method_data"
    )
    .nco_verify_extraction_cohorts(primary_cohorts, canonical)
    primary_snapshot <- .nco_snapshot_dag_covariates(
      covariate_source = study$cohort_method_data$covariates,
      cohorts = primary_cohorts,
      planned_ids = planned_ids,
      subject_ids = canonical$person_id,
      label = "Primary DAG covariates"
    )
  }
  nco_snapshot <- .nco_snapshot_dag_covariates(
    covariate_source = nco_cmd$covariates,
    cohorts = nco_cohorts,
    planned_ids = planned_ids,
    subject_ids = canonical$person_id,
    label = "NCO DAG covariates"
  )
  covariate_label <- function(covariate_id) {
    matches <- which(as.integer(planned_ids) == as.integer(covariate_id))
    if (length(matches) == 1L) {
      term <- names(planned_ids)[[matches]]
      node <- planned_nodes[[term]]
      return(sprintf(
        "term '%s' (node '%s', covariateId %s)",
        term, node, .nco_format_value(covariate_id)
      ))
    }
    sprintf("covariateId %s", .nco_format_value(covariate_id))
  }
  for (covariate_id in as.integer(unname(planned_ids))) {
    primary_rows <- primary_snapshot[
      primary_snapshot$covariate_id == covariate_id,
      ,
      drop = FALSE
    ]
    nco_rows <- nco_snapshot[
      nco_snapshot$covariate_id == covariate_id,
      ,
      drop = FALSE
    ]
    if (length(primary_rows$person_id) != length(unique(primary_rows$person_id)) ||
        length(nco_rows$person_id) != length(unique(nco_rows$person_id))) {
      .nco_abort(
        "DAG covariate parity failed: duplicate covariate rows detected for %s.",
        covariate_label(covariate_id)
      )
    }
    if (identical(as.integer(covariate_id), as.integer(planned_ids[["age"]]))) {
      primary_values <- primary_rows$value[
        match(canonical$person_id, primary_rows$person_id)
      ]
      nco_values <- nco_rows$value[
        match(canonical$person_id, nco_rows$person_id)
      ]
      mismatch <- which(
        is.na(primary_values) | is.na(nco_values) |
          primary_values != nco_values
      )
      if (length(mismatch) > 0L) {
        index <- mismatch[[1L]]
        .nco_abort(
          "DAG covariate parity failed for %s subject %s: primary value %s, NCO extraction value %s.",
          covariate_label(covariate_id),
          canonical$person_id[[index]],
          .nco_format_value(primary_values[[index]]),
          .nco_format_value(nco_values[[index]])
        )
      }
    } else {
      missing_from_nco <- setdiff(
        primary_rows$person_id, nco_rows$person_id
      )
      unexpected_in_nco <- setdiff(
        nco_rows$person_id, primary_rows$person_id
      )
      if (length(missing_from_nco) > 0L ||
          length(unexpected_in_nco) > 0L) {
        .nco_abort(
          "DAG covariate parity failed for %s: subject(s) with value 1 in primary but absent in NCO extraction [%s]; subject(s) with value 1 in NCO extraction but absent in primary [%s].",
          covariate_label(covariate_id),
          .nco_preview_values(missing_from_nco),
          .nco_preview_values(unexpected_in_nco)
        )
      }
      common_ids <- intersect(
        primary_rows$person_id, nco_rows$person_id
      )
      primary_match <- match(common_ids, primary_rows$person_id)
      nco_match <- match(common_ids, nco_rows$person_id)
      mismatch <- which(
        primary_rows$value[primary_match] != nco_rows$value[nco_match]
      )
      if (length(mismatch) > 0L) {
        index <- mismatch[[1L]]
        .nco_abort(
          "DAG covariate parity failed for %s subject %s: primary value %s, NCO extraction value %s.",
          covariate_label(covariate_id), common_ids[[index]],
          .nco_format_value(primary_rows$value[primary_match[[index]]]),
          .nco_format_value(nco_rows$value[nco_match[[index]]])
        )
      }
    }
  }
  invisible(TRUE)
}

.nco_verify_stratum_lookup_against_cohorts <- function(
    stratum_lookup, nco_cohorts) {
  cohort_match <- match(
    stratum_lookup$person_id, nco_cohorts$personId
  )
  missing <- which(is.na(cohort_match))
  if (length(missing) > 0L) {
    .nco_abort(
      "PS stratum lookup parity failed: subject %s from verified stratum assignments is absent from NCO cohorts.",
      stratum_lookup$person_id[[missing[[1L]]]]
    )
  }
  bad_treatment <- which(
    as.numeric(stratum_lookup$treatment) !=
      as.numeric(nco_cohorts$treatment[cohort_match])
  )
  if (length(bad_treatment) > 0L) {
    index <- bad_treatment[[1L]]
    .nco_abort(
      "PS stratum lookup parity failed for treatment: subject %s stratum treatment %s, NCO cohort treatment %s.",
      stratum_lookup$person_id[[index]],
      .nco_format_value(stratum_lookup$treatment[[index]]),
      .nco_format_value(nco_cohorts$treatment[[cohort_match[[index]]]])
    )
  }
  bad_date <- which(
    stratum_lookup$cohort_start_date !=
      nco_cohorts$cohortStartDate[cohort_match]
  )
  if (length(bad_date) > 0L) {
    index <- bad_date[[1L]]
    .nco_abort(
      "PS stratum lookup parity failed for cohort_start_date: subject %s stratum date %s, NCO cohort date %s.",
      stratum_lookup$person_id[[index]],
      .nco_format_value(stratum_lookup$cohort_start_date[[index]]),
      .nco_format_value(nco_cohorts$cohortStartDate[[cohort_match[[index]]]])
    )
  }
  invisible(TRUE)
}

.nco_collect_outcomes <- function(nco_cmd, nco_cohorts) {
  outcomes <- tryCatch(
    as.data.frame(dplyr::collect(nco_cmd$outcomes)),
    error = function(error) {
      .nco_abort(
        "Could not collect NCO CohortMethodData$outcomes: %s",
        conditionMessage(error)
      )
    }
  )
  required <- c("rowId", "outcomeId", "daysToEvent")
  .nco_require_columns(outcomes, required, "NCO extraction outcomes")
  if (nrow(outcomes) > 0L) {
    row_id <- outcomes$rowId
    if (!is.numeric(row_id) || anyNA(row_id) ||
        any(!is.finite(row_id)) || any(row_id != floor(row_id))) {
      .nco_abort(
        "NCO extraction outcomes rowId must contain finite whole numbers."
      )
    }
    unknown_row <- which(!(row_id %in% nco_cohorts$rowId))
    if (length(unknown_row) > 0L) {
      .nco_abort(
        "NCO extraction outcomes reference unknown extraction rowId %s.",
        .nco_format_value(row_id[[unknown_row[[1L]]]])
      )
    }
    outcome_id <- outcomes$outcomeId
    if (!is.numeric(outcome_id) || anyNA(outcome_id) ||
        any(!is.finite(outcome_id)) ||
        any(outcome_id != floor(outcome_id))) {
      .nco_abort(
        "NCO extraction outcomes outcomeId must contain finite whole numbers."
      )
    }
    days_to_event <- outcomes$daysToEvent
    if (!is.numeric(days_to_event) || anyNA(days_to_event) ||
        any(!is.finite(days_to_event)) ||
        any(days_to_event != floor(days_to_event))) {
      .nco_abort(
        "NCO extraction outcomes daysToEvent must contain finite whole numbers."
      )
    }
  }
  outcomes
}

.nco_extract_control_counts <- function(
    nco_pop, require_stratum = FALSE) {
  if (!is.data.frame(nco_pop)) {
    .nco_abort("Negative-control study population must be a data.frame.")
  }
  required <- c(
    "rowId", "treatment", "outcomeCount", "survivalTime"
  )
  if (isTRUE(require_stratum)) {
    required <- c(required, "stratumId")
  }
  .nco_require_columns(nco_pop, required, "Negative-control study population")
  n_rows <- nrow(nco_pop)
  row_id <- nco_pop$rowId
  if (!is.numeric(row_id) || length(row_id) != n_rows ||
      anyNA(row_id) || any(!is.finite(row_id)) ||
      any(row_id != floor(row_id))) {
    .nco_abort(
      "Negative-control population rowId must contain finite whole numbers."
    )
  }
  if (anyDuplicated(row_id) > 0L) {
    .nco_abort(
      "Negative-control population rowId contains duplicate value %s.",
      .nco_format_value(row_id[[anyDuplicated(row_id)]])
    )
  }
  treatment <- nco_pop$treatment
  if (!is.numeric(treatment) || length(treatment) != n_rows ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .nco_abort(
      "Negative-control population treatment must contain only finite 0 and 1 values."
    )
  }
  outcome_count <- nco_pop$outcomeCount
  if (!is.numeric(outcome_count) || length(outcome_count) != n_rows ||
      anyNA(outcome_count) || any(!is.finite(outcome_count)) ||
      any(outcome_count < 0) ||
      any(outcome_count != floor(outcome_count))) {
    .nco_abort(
      "Negative-control population outcomeCount must contain finite nonnegative whole numbers."
    )
  }
  survival_time <- nco_pop$survivalTime
  if (!is.numeric(survival_time) || length(survival_time) != n_rows ||
      anyNA(survival_time) || any(!is.finite(survival_time)) ||
      any(survival_time <= 0)) {
    .nco_abort(
      "Negative-control population survivalTime must contain finite positive values."
    )
  }
  if (isTRUE(require_stratum)) {
    stratum_id <- nco_pop$stratumId
    if (!is.numeric(stratum_id) || length(stratum_id) != n_rows ||
        anyNA(stratum_id) || any(!is.finite(stratum_id)) ||
        any(stratum_id != floor(stratum_id)) ||
        any(stratum_id < 1) ||
        any(stratum_id > .Machine$integer.max)) {
      .nco_abort(
        "Negative-control population stratumId must contain finite positive whole stratum IDs within integer range."
      )
    }
  }
  event_status <- as.integer(outcome_count != 0)
  list(
    celecoxib_n = as.integer(sum(treatment == 1)),
    celecoxib_events = as.integer(sum(event_status[treatment == 1])),
    comparator_n = as.integer(sum(treatment == 0)),
    comparator_events = as.integer(sum(event_status[treatment == 0])),
    event_status = event_status
  )
}

.nco_outcome_metadata <- function(outcome_row) {
  if (!is.data.frame(outcome_row) || nrow(outcome_row) != 1L) {
    .nco_abort(
      "outcome_row must be a single-row data.frame from nco_concepts."
    )
  }
  .nco_require_columns(
    outcome_row,
    c("outcome_id", "concept_id", "concept_name"),
    "outcome_row"
  )
  outcome_id <- outcome_row$outcome_id[[1L]]
  concept_id <- outcome_row$concept_id[[1L]]
  concept_name <- outcome_row$concept_name[[1L]]
  if (!is.numeric(outcome_id) || !is.finite(outcome_id) ||
      outcome_id != floor(outcome_id) ||
      !is.numeric(concept_id) || !is.finite(concept_id) ||
      concept_id != floor(concept_id) ||
      !is.character(concept_name) || is.na(concept_name) ||
      !nzchar(trimws(concept_name))) {
    .nco_abort(
      "outcome_row must contain valid integer outcome_id/concept_id and nonblank character concept_name."
    )
  }
  list(
    outcome_id = as.integer(outcome_id),
    concept_id = as.integer(concept_id),
    concept_name = unname(concept_name)
  )
}

.nco_empty_nco_estimates <- function() {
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

.nco_estimate_row <- function(
    metadata, status, skip_reason, skip_detail, counts,
    log_hr = NA_real_, se_log_hr = NA_real_, hazard_ratio = NA_real_,
    ci_95_lower = NA_real_, ci_95_upper = NA_real_) {
  data.frame(
    outcome_id = as.integer(metadata$outcome_id),
    concept_id = as.integer(metadata$concept_id),
    concept_name = as.character(metadata$concept_name),
    status = as.character(status),
    skip_reason = if (is.na(skip_reason)) NA_character_ else
      as.character(skip_reason),
    skip_detail = if (is.na(skip_detail)) NA_character_ else
      as.character(skip_detail),
    celecoxib_n = as.integer(counts$celecoxib_n),
    celecoxib_events = as.integer(counts$celecoxib_events),
    comparator_n = as.integer(counts$comparator_n),
    comparator_events = as.integer(counts$comparator_events),
    log_hr = as.double(log_hr),
    se_log_hr = as.double(se_log_hr),
    hazard_ratio = as.double(hazard_ratio),
    ci_95_lower = as.double(ci_95_lower),
    ci_95_upper = as.double(ci_95_upper),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.nco_skip_row <- function(
    metadata, counts, skip_reason, skip_detail) {
  .nco_estimate_row(
    metadata = metadata,
    status = "SKIPPED",
    skip_reason = skip_reason,
    skip_detail = skip_detail,
    counts = counts
  )
}

.nco_ok_row <- function(metadata, counts, values) {
  .nco_estimate_row(
    metadata = metadata,
    status = "OK",
    skip_reason = NA_character_,
    skip_detail = NA_character_,
    counts = counts,
    log_hr = values$log_hr,
    se_log_hr = values$se_log_hr,
    hazard_ratio = values$hazard_ratio,
    ci_95_lower = values$ci_lower,
    ci_95_upper = values$ci_upper
  )
}

.nco_finalize_control_row <- function(
    metadata, counts, values, label, coefficient_model,
    record_coefficients = NULL) {
  if (!is.null(record_coefficients)) {
    record_coefficients(
      model = coefficient_model,
      outcome = paste0("nco:", metadata$concept_id),
      coefficients = values$coefficients,
      treatment_key = values$treatment_key
    )
  }
  usable_bound <- log(100)
  if (abs(values$log_hr) > usable_bound) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = sprintf(
        "%s Cox model log HR %.6g exceeds EmpiricalCalibration::fitNull usable range |logRr| <= log(100) (%.6g); classified as unestimable for calibration rather than silently dropped.",
        label, values$log_hr, usable_bound
      )
    ))
  }
  .nco_ok_row(metadata = metadata, counts = counts, values = values)
}

.nco_is_statistical_fit_warning <- function(text) {
  if (!is.character(text) || length(text) != 1L || is.na(text)) {
    return(FALSE)
  }
  grepl(
    paste(
      c(
        "separat", "monotone", "singular", "converg", "iteration",
        "iter\\.max", "infinite", "non[- ]?finite", "\\bnan\\b",
        "\\bna\\b", "variance", "covariance", "hessian",
        "ill[- ]conditioned", "identifiab", "positive definite",
        "likelihood", "profile", "confidence interval",
        "standard error", "overflow", "underflow", "coefficient",
        "collinear", "rank deficient", "fitted probabilities",
        "too large", "diverg", "\\bglm\\b", "\\bcoxph\\b",
        "\\bcyclops\\b"
      ),
      collapse = "|"
    ),
    text,
    ignore.case = TRUE,
    perl = TRUE
  )
}

.nco_forward_control_warnings <- function(warnings) {
  for (warning_text in warnings) {
    # Re-report unrelated/infrastructural warnings without letting caller
    # warning handlers or options(warn = 2) turn a valid control into a skip.
    tryCatch(
      warning(warning_text, call. = FALSE),
      error = function(error) message(warning_text)
    )
  }
  invisible(NULL)
}

.nco_run_cohort_method_fit <- function(
    population, fit_outcome_model_args, label,
    cohort_method_data = NULL) {
  statistical_warnings <- character(0)
  infrastructure_warnings <- character(0)
  captured_error <- NULL
  model <- tryCatch(
    withCallingHandlers(
      if (is.null(cohort_method_data)) {
        CohortMethod::fitOutcomeModel(
          population = population,
          fitOutcomeModelArgs = fit_outcome_model_args
        )
      } else {
        CohortMethod::fitOutcomeModel(
          population = population,
          cohortMethodData = cohort_method_data,
          fitOutcomeModelArgs = fit_outcome_model_args
        )
      },
      warning = function(w) {
        warning_text <- conditionMessage(w)
        if (.nco_is_statistical_fit_warning(warning_text)) {
          statistical_warnings <<- c(
            statistical_warnings, warning_text
          )
        } else {
          infrastructure_warnings <<- c(
            infrastructure_warnings, warning_text
          )
        }
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) {
      captured_error <<- conditionMessage(error)
      NULL
    }
  )
  .nco_forward_control_warnings(infrastructure_warnings)
  if (!is.null(captured_error) ||
      length(statistical_warnings) > 0L) {
    details <- c(
      if (!is.null(captured_error)) captured_error else character(0),
      statistical_warnings
    )
    detail_text <- paste(details, collapse = "; ")
    reason <- if (.nco_is_statistical_fit_warning(detail_text)) {
      "unidentifiable_or_separated"
    } else {
      "outcome_model_failed"
    }
    return(list(
      ok = FALSE,
      reason = reason,
      detail = sprintf(
        "%s CohortMethod::fitOutcomeModel failed or emitted statistical warning(s): %s",
        label, detail_text
      ),
      model = NULL
    ))
  }
  list(
    ok = TRUE,
    reason = NA_character_,
    detail = NA_character_,
    model = model
  )
}

.nco_check_positive_definite <- function(
    info, term_labels, context, min_eig = 1e-6, min_ratio = 1e-6) {
  if (!is.matrix(info) || !is.numeric(info) ||
      nrow(info) != length(term_labels) ||
      ncol(info) != length(term_labels)) {
    return(list(
      ok = FALSE,
      detail = sprintf(
        "%s has invalid dimensions; expected a %d x %d Fisher information matrix for terms [%s].",
        context, length(term_labels), length(term_labels),
        paste(term_labels, collapse = ", ")
      )
    ))
  }
  if (any(!is.finite(info))) {
    return(list(
      ok = FALSE,
      detail = sprintf(
        "%s is non-finite for Cox model term(s) [%s].",
        context, paste(term_labels, collapse = ", ")
      )
    ))
  }
  eig <- eigen(0.5 * (info + t(info)), symmetric = TRUE)
  eigs <- eig$values
  if (any(!is.finite(eigs))) {
    return(list(
      ok = FALSE,
      detail = sprintf(
        "%s has non-finite eigenvalues for Cox model term(s) [%s].",
        context, paste(term_labels, collapse = ", ")
      )
    ))
  }
  min_eig_value <- min(eigs)
  max_eig_value <- max(eigs)
  ratio <- if (max_eig_value > 0) {
    min_eig_value / max_eig_value
  } else {
    NA_real_
  }
  if (min_eig_value <= min_eig || !is.finite(ratio) ||
      ratio <= min_ratio) {
    smallest_vector <- eig$vectors[, which.min(eigs)]
    dominant <- abs(smallest_vector) >= 0.3 * max(abs(smallest_vector))
    weak_terms <- term_labels[dominant]
    if (length(weak_terms) == 0L) {
      weak_terms <- term_labels[[which.max(abs(smallest_vector))]]
    }
    return(list(
      ok = FALSE,
      detail = sprintf(
        "%s is not positive definite / is ill-conditioned in the event risk sets (minimum eigenvalue %.6g, maximum eigenvalue %.6g, ratio %.6g; required min > %.6g and ratio > %.6g). Weak term(s): %s.",
        context, min_eig_value, max_eig_value, ratio, min_eig, min_ratio,
        paste(weak_terms, collapse = ", ")
      )
    ))
  }
  list(ok = TRUE, detail = NA_character_)
}

.nco_eval_breslow_cox <- function(beta, X, time, status) {
  if (!is.numeric(beta) || length(beta) < 1L || any(!is.finite(beta))) {
    .nco_abort(
      "Breslow Cox evaluation requires a finite numeric coefficient vector."
    )
  }
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 1L ||
      ncol(X) < 1L || any(!is.finite(X))) {
    .nco_abort(
      "Breslow Cox evaluation requires a finite numeric design matrix with at least one row and one column."
    )
  }
  if (length(beta) != ncol(X)) {
    .nco_abort(
      "Breslow Cox coefficient length %d does not match design matrix columns %d.",
      as.integer(length(beta)), as.integer(ncol(X))
    )
  }
  if (!is.numeric(time) || length(time) != nrow(X) ||
      anyNA(time) || any(!is.finite(time)) || any(time <= 0)) {
    .nco_abort(
      "Breslow Cox evaluation requires finite positive times matching the design matrix rows."
    )
  }
  if (!is.numeric(status) || length(status) != nrow(X) ||
      anyNA(status) || any(!is.finite(status)) ||
      !all(status %in% c(0, 1))) {
    .nco_abort(
      "Breslow Cox evaluation requires binary finite status values matching the design matrix rows."
    )
  }

  ord <- order(time, decreasing = TRUE)
  t_ord <- as.numeric(time[ord])
  s_ord <- as.integer(status[ord])
  X_ord <- X[ord, , drop = FALSE]
  eta <- as.numeric(X_ord %*% beta)
  eta_max <- max(eta)
  w <- exp(eta - eta_max)
  runs <- rle(t_ord)
  ends <- cumsum(runs$lengths)
  starts <- c(1L, utils::head(ends, -1L) + 1L)
  p <- ncol(X_ord)
  s0 <- 0
  s1 <- numeric(p)
  s2 <- matrix(0, nrow = p, ncol = p)
  loglik <- 0
  score <- numeric(p)
  info <- matrix(0, nrow = p, ncol = p)
  for (g in seq_along(starts)) {
    idx <- starts[[g]]:ends[[g]]
    x_g <- X_ord[idx, , drop = FALSE]
    w_g <- w[idx]
    s0 <- s0 + sum(w_g)
    s1 <- s1 + as.numeric(crossprod(x_g, w_g))
    s2 <- s2 + crossprod(x_g, x_g * w_g)
    ev_local <- which(s_ord[idx] == 1L)
    d <- length(ev_local)
    if (d > 0L) {
      mean_x <- s1 / s0
      loglik <- loglik +
        sum(eta[idx[ev_local]]) -
        d * (log(s0) + eta_max)
      score <- score +
        colSums(x_g[ev_local, , drop = FALSE]) -
        d * mean_x
      info <- info +
        d * ((s2 / s0) - tcrossprod(mean_x))
    }
  }
  info <- 0.5 * (info + t(info))
  list(loglik = as.double(unname(loglik)), score = score, info = info)
}

.nco_eval_stratified_breslow_cox <- function(
    beta, treatment, time, status, stratum_id) {
  if (!is.numeric(beta) || length(beta) != 1L || is.na(beta) ||
      !is.finite(beta)) {
    .nco_abort(
      "Stratified Breslow Cox evaluation requires one finite numeric beta."
    )
  }
  if (!is.numeric(treatment) || length(treatment) < 1L ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .nco_abort(
      "Stratified Breslow Cox evaluation requires a nonempty finite binary 0/1 treatment vector."
    )
  }
  n <- length(treatment)
  if (!is.numeric(time) || length(time) != n || anyNA(time) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .nco_abort(
      "Stratified Breslow Cox evaluation requires finite positive times matching treatment length %d.",
      as.integer(n)
    )
  }
  if (!is.numeric(status) || length(status) != n || anyNA(status) ||
      any(!is.finite(status)) || !all(status %in% c(0, 1))) {
    .nco_abort(
      "Stratified Breslow Cox evaluation requires finite binary 0/1 status values matching treatment length %d.",
      as.integer(n)
    )
  }
  if (!is.numeric(stratum_id) || length(stratum_id) != n ||
      anyNA(stratum_id) || any(!is.finite(stratum_id))) {
    .nco_abort(
      "Stratified Breslow Cox evaluation requires finite non-missing numeric stratum_id values matching treatment length %d.",
      as.integer(n)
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

.nco_fit_breslow_cox_reference <- function(
    X, time, status, label, offset = NULL) {
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    .nco_abort(
      "Breslow reference label must be one nonmissing character string."
    )
  }
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 1L ||
      ncol(X) < 1L || any(!is.finite(X))) {
    .nco_abort(
      "%s Cox model reference requires a finite numeric design matrix.",
      label
    )
  }
  if (is.null(colnames(X)) || anyNA(colnames(X)) ||
      any(!nzchar(colnames(X))) || anyDuplicated(colnames(X)) > 0L) {
    .nco_abort(
      "%s Cox model reference requires unique, named design-matrix columns.",
      label
    )
  }
  if (!is.numeric(time) || length(time) != nrow(X) ||
      anyNA(time) || any(!is.finite(time)) || any(time <= 0)) {
    .nco_abort(
      "%s Cox model reference requires finite positive times matching the design matrix rows.",
      label
    )
  }
  if (!is.numeric(status) || length(status) != nrow(X) ||
      anyNA(status) || any(!is.finite(status)) ||
      !all(status %in% c(0, 1))) {
    .nco_abort(
      "%s Cox model reference requires binary finite status values matching the design matrix rows.",
      label
    )
  }
  if (!is.null(offset) &&
      (!is.numeric(offset) || length(offset) != nrow(X) ||
        anyNA(offset) || any(!is.finite(offset)))) {
    .nco_abort(
      "%s Cox model reference offset must be a finite numeric vector matching the design matrix rows.",
      label
    )
  }
  terms <- colnames(X)
  p <- ncol(X)
  df <- data.frame(
    time = as.numeric(time),
    status = as.integer(status),
    stringsAsFactors = FALSE
  )
  for (j in seq_len(p)) {
    df[[paste0("x_", j)]] <- as.numeric(X[, j])
  }
  rhs_terms <- paste0("x_", seq_len(p))
  if (!is.null(offset)) {
    df$offset_term <- as.numeric(offset)
    rhs_terms <- c(rhs_terms, "offset(offset_term)")
  }
  formula <- stats::as.formula(
    paste(
      "survival::Surv(time, status) ~",
      paste(rhs_terms, collapse = " + ")
    ),
    env = environment()
  )
  captured_warnings <- character(0)
  captured_error <- NULL
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        formula = formula,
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
          captured_warnings, conditionMessage(w)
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
    captured_text <- c(
      if (!is.null(captured_error)) captured_error else character(0),
      captured_warnings
    )
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s Cox model independent Breslow reference failed (separation / monotone likelihood / non-convergence / singular information): %s",
        label,
        if (length(captured_text) > 0L) {
          paste(captured_text, collapse = "; ")
        } else {
          "<no detail>"
        }
      ),
      reference = NULL
    ))
  }
  beta_values <- tryCatch(
    as.numeric(stats::coef(fit)),
    error = function(e) numeric(0)
  )
  if (length(beta_values) != p || any(!is.finite(beta_values))) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s Cox model independent Breslow reference produced non-finite or missing coefficients.",
        label
      ),
      reference = NULL
    ))
  }
  beta_ref <- beta_values
  names(beta_ref) <- terms
  variance_matrix <- fit$var
  if (!is.matrix(variance_matrix) ||
      !identical(dim(variance_matrix), c(p, p)) ||
      any(!is.finite(variance_matrix))) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s Cox model independent Breslow reference produced a non-finite or singular coefficient variance matrix.",
        label
      ),
      reference = NULL
    ))
  }
  if (is.null(offset)) {
    evaluated <- .nco_eval_breslow_cox(beta_ref, X, time, status)
    score <- evaluated$score
    info <- evaluated$info
    loglik <- evaluated$loglik
  } else {
    evaluated <- .nco_eval_breslow_cox(
      c(1, beta_ref), cbind(offset, X), time, status
    )
    score <- evaluated$score[-1L]
    info <- evaluated$info[-1L, -1L, drop = FALSE]
    loglik <- evaluated$loglik
  }
  n_events <- sum(status)
  if (!is.finite(loglik)) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s Cox model independent Breslow reference produced a non-finite log-likelihood.",
        label
      ),
      reference = NULL
    ))
  }
  stationarity_tolerance <- 1e-4 * max(1, n_events)
  max_score <- max(abs(score))
  if (!is.finite(max_score) ||
      max_score > stationarity_tolerance) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s Cox model failed independent Breslow stationarity check: max |score| %.6g exceeds tolerance %.6g at beta (%s).",
        label, max_score, stationarity_tolerance,
        paste(sprintf("%s=%.6g", terms, beta_ref), collapse = ", ")
      ),
      reference = NULL
    ))
  }
  pd_check <- .nco_check_positive_definite(
    info = info,
    term_labels = terms,
    context = sprintf(
      "%s Cox model observed Fisher information", label
    ),
    min_eig = 1e-6,
    min_ratio = 1e-6
  )
  if (!isTRUE(pd_check$ok)) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = pd_check$detail,
      reference = NULL
    ))
  }
  list(
    ok = TRUE,
    reason = NA_character_,
    detail = NA_character_,
    reference = list(
      beta = beta_ref,
      loglik = as.double(loglik),
      score = score,
      info = info,
      X = X,
      time = time,
      status = status,
      n_events = as.integer(n_events)
    )
  )
}

.nco_fit_stratified_breslow_reference <- function(population, label) {
  if (!is.data.frame(population) || nrow(population) == 0L) {
    .nco_abort(
      "%s stratified Cox reference requires a nonempty population data.frame.",
      label
    )
  }
  required <- c("treatment", "outcomeCount", "survivalTime", "stratumId")
  .nco_require_columns(
    population, required, sprintf("%s reference population", label)
  )
  n <- nrow(population)
  treatment <- population$treatment
  status <- as.integer(population$outcomeCount != 0)
  time <- population$survivalTime
  stratum_id <- population$stratumId
  if (!is.numeric(treatment) || length(treatment) != n ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .nco_abort(
      "%s stratified Cox reference treatment must contain finite binary 0/1 values.",
      label
    )
  }
  if (!is.numeric(time) || length(time) != n || anyNA(time) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .nco_abort(
      "%s stratified Cox reference survivalTime must contain finite positive values.",
      label
    )
  }
  if (!is.numeric(stratum_id) || length(stratum_id) != n ||
      anyNA(stratum_id) || any(!is.finite(stratum_id)) ||
      any(stratum_id != floor(stratum_id)) ||
      any(stratum_id > .Machine$integer.max) ||
      any(stratum_id < -.Machine$integer.max)) {
    .nco_abort(
      "%s stratified Cox reference stratumId must contain finite whole-number identifiers within integer range.",
      label
    )
  }
  treatment_values <- as.numeric(treatment)
  time_values <- as.numeric(time)
  stratum_values <- as.integer(stratum_id)
  df <- data.frame(
    survivalTime = time_values,
    event = status,
    treatment = treatment_values,
    stratumId = stratum_values,
    stringsAsFactors = FALSE
  )
  captured_warnings <- character(0)
  captured_error <- NULL
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        formula = survival::Surv(survivalTime, event) ~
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
          captured_warnings, conditionMessage(w)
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
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s stratified Cox reference survival::coxph() failed or emitted warning(s) (separation / monotone likelihood / non-convergence / singular information): %s",
        label,
        if (length(details) > 0L) {
          paste(details, collapse = "; ")
        } else {
          "<no detail>"
        }
      ),
      reference = NULL
    ))
  }
  coefficients <- tryCatch(
    stats::coef(fit),
    error = function(e) NULL
  )
  coefficient_names <- names(coefficients)
  if (!is.numeric(coefficients) || length(coefficients) != 1L ||
      is.null(coefficient_names) ||
      length(coefficient_names) != 1L ||
      is.na(coefficient_names[[1L]]) ||
      !identical(coefficient_names[[1L]], "treatment") ||
      is.na(coefficients[[1L]]) ||
      !is.finite(coefficients[[1L]])) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s stratified Cox reference survival::coxph() did not produce one finite numeric treatment coefficient named 'treatment'.",
        label
      ),
      reference = NULL
    ))
  }
  beta_value <- as.double(unname(coefficients[[1L]]))
  fit_loglik <- fit$loglik
  if (!is.numeric(fit_loglik) || length(fit_loglik) < 1L ||
      anyNA(fit_loglik) || any(!is.finite(fit_loglik))) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s stratified Cox reference survival::coxph() produced a non-finite log-likelihood.",
        label
      ),
      reference = NULL
    ))
  }
  evaluated <- .nco_eval_stratified_breslow_cox(
    beta = beta_value,
    treatment = treatment_values,
    time = time_values,
    status = status,
    stratum_id = stratum_values
  )
  if (!is.finite(evaluated$loglik) ||
      !is.finite(evaluated$score) ||
      !is.finite(evaluated$info)) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s stratified Cox reference independent Breslow evaluation produced non-finite log-likelihood, score, or observed Fisher information.",
        label
      ),
      reference = NULL
    ))
  }
  n_events <- as.integer(sum(status))
  stationarity_tolerance <- 1e-4 * max(1, n_events)
  if (abs(evaluated$score) > stationarity_tolerance) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s stratified Cox reference failed independent Breslow stationarity check: |score| %.6g exceeds tolerance %.6g at treatment coefficient %.6g.",
        label, abs(evaluated$score), stationarity_tolerance, beta_value
      ),
      reference = NULL
    ))
  }
  if (evaluated$info <= 1e-6) {
    return(list(
      ok = FALSE,
      reason = "unidentifiable_or_separated",
      detail = sprintf(
        "%s stratified Cox reference observed Fisher information %.6g must be finite and strictly greater than 1e-6.",
        label, evaluated$info
      ),
      reference = NULL
    ))
  }
  list(
    ok = TRUE,
    reason = NA_character_,
    detail = NA_character_,
    reference = list(
      beta = beta_value,
      loglik = as.double(evaluated$loglik),
      score = as.double(evaluated$score),
      info = as.double(evaluated$info),
      treatment = treatment_values,
      time = time_values,
      status = status,
      stratum_id = stratum_values,
      n_events = n_events
    )
  )
}

.nco_validate_model_treatment <- function(model, label) {
  failure <- function(reason, detail) {
    list(ok = FALSE, reason = reason, detail = detail, values = NULL)
  }
  if (!inherits(model, "OutcomeModel") || !is.list(model)) {
    return(failure(
      "outcome_model_failed",
      sprintf("%s must be a CohortMethod OutcomeModel object.", label)
    ))
  }
  status <- model$outcomeModelStatus
  if (!is.character(status) || length(status) != 1L ||
      is.na(status) || !identical(status, "OK")) {
    status_text <- if (length(status) == 0L) {
      "<missing>"
    } else {
      paste(as.character(status), collapse = ", ")
    }
    reason <- if (grepl("NO STRATA", status_text, ignore.case = TRUE)) {
      "no_informative_strata"
    } else {
      "unidentifiable_or_separated"
    }
    return(failure(
      reason,
      sprintf(
        "%s Cox model did not return status 'OK'; status was '%s'.",
        label, status_text
      )
    ))
  }
  treatment_estimate <- model$outcomeModelTreatmentEstimate
  required_fields <- c("logRr", "logLb95", "logUb95", "seLogRr")
  if (!is.data.frame(treatment_estimate) ||
      nrow(treatment_estimate) != 1L ||
      !all(required_fields %in% names(treatment_estimate))) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelTreatmentEstimate must be a one-row data.frame containing fields %s.",
        label, paste(required_fields, collapse = ", ")
      )
    ))
  }
  extracted <- list()
  for (field in required_fields) {
    column <- treatment_estimate[[field]]
    if (!is.numeric(column) || length(column) != 1L) {
      return(failure(
        "outcome_model_failed",
        sprintf(
          "%s Cox model outcomeModelTreatmentEstimate$%s must be one numeric value.",
          label, field
        )
      ))
    }
    value <- as.double(column[[1L]])
    if (is.na(value) || !is.finite(value)) {
      return(failure(
        "unidentifiable_or_separated",
        sprintf(
          "%s Cox model outcomeModelTreatmentEstimate$%s is non-finite (%s).",
          label, field, .nco_format_value(value)
        )
      ))
    }
    extracted[[field]] <- value
  }
  log_hr <- extracted$logRr
  log_lb <- extracted$logLb95
  log_ub <- extracted$logUb95
  se_log_hr <- extracted$seLogRr
  if (!(log_lb < log_ub)) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model log-scale 95%% CI bounds are not ordered: [%s, %s].",
        label, .nco_format_value(log_lb), .nco_format_value(log_ub)
      )
    ))
  }
  if (log_hr < log_lb || log_hr > log_ub) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model log-scale 95%% CI [%s, %s] does not contain log HR %s.",
        label, .nco_format_value(log_lb), .nco_format_value(log_ub),
        .nco_format_value(log_hr)
      )
    ))
  }
  hazard_ratio <- exp(log_hr)
  ci_lower <- exp(log_lb)
  ci_upper <- exp(log_ub)
  hr_values <- c(hazard_ratio, ci_lower, ci_upper)
  if (any(!is.finite(hr_values)) || any(hr_values <= 0) ||
      !(ci_lower < ci_upper) ||
      hazard_ratio < ci_lower || hazard_ratio > ci_upper) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model hazard ratio and 95%% CI must be finite, strictly positive, and ordered (HR %.6g, 95%% CI [%.6g, %.6g]).",
        label, hazard_ratio, ci_lower, ci_upper
      )
    ))
  }
  if (se_log_hr <= 0) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model seLogRr must be finite and positive; observed %.6g.",
        label, se_log_hr
      )
    ))
  }
  expected_se <- (log_ub - log_lb) / (2 * stats::qnorm(0.975))
  se_tolerance <- 1e-6 * max(1, expected_se)
  if (abs(se_log_hr - expected_se) > se_tolerance) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model seLogRr %.8g is inconsistent with profile-likelihood CI width (expected %.8g, difference %.8g, tolerance %.8g).",
        label, se_log_hr, expected_se,
        abs(se_log_hr - expected_se), se_tolerance
      )
    ))
  }
  treatment_id <- model$outcomeModelTreatmentVarId
  if (!is.numeric(treatment_id) || length(treatment_id) != 1L ||
      is.na(treatment_id) || !is.finite(treatment_id) ||
      treatment_id <= 0 || treatment_id != floor(treatment_id) ||
      treatment_id > .Machine$integer.max) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelTreatmentVarId must be one finite positive whole-number covariate ID.",
        label
      )
    ))
  }
  treatment_key <- format(
    treatment_id, trim = TRUE, scientific = FALSE
  )
  coefficients <- model$outcomeModelCoefficients
  coefficient_names <- names(coefficients)
  if (!is.numeric(coefficients) || is.null(coefficient_names) ||
      anyNA(coefficient_names) ||
      any(!nzchar(coefficient_names)) ||
      anyDuplicated(coefficient_names) > 0L ||
      !(treatment_key %in% coefficient_names)) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelCoefficients must contain a finite treatment coefficient named '%s'.",
        label, treatment_key
      )
    ))
  }
  treatment_coefficient <- coefficients[[treatment_key]]
  if (!is.numeric(treatment_coefficient) ||
      length(treatment_coefficient) != 1L ||
      is.na(treatment_coefficient) ||
      !is.finite(treatment_coefficient)) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model treatment coefficient is non-finite.",
        label
      )
    ))
  }
  if (abs(log_hr - treatment_coefficient) >
      1e-8 * max(1, abs(treatment_coefficient))) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model treatment log HR %.6g disagrees with named treatment coefficient %.6g.",
        label, log_hr, treatment_coefficient
      )
    ))
  }
  loglik <- model$outcomeModelLogLikelihood
  if (!is.numeric(loglik) || length(loglik) != 1L) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelLogLikelihood must be one numeric value.",
        label
      )
    ))
  }
  loglik <- as.double(loglik)
  if (is.na(loglik) || !is.finite(loglik)) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model outcomeModelLogLikelihood is non-finite.",
        label
      )
    ))
  }
  list(
    ok = TRUE,
    reason = NA_character_,
    detail = NA_character_,
    values = list(
      log_hr = log_hr,
      log_lb = log_lb,
      log_ub = log_ub,
      se_log_hr = se_log_hr,
      hazard_ratio = hazard_ratio,
      ci_lower = ci_lower,
      ci_upper = ci_upper,
      treatment_id = as.integer(treatment_id),
      treatment_key = treatment_key,
      coefficients = coefficients,
      loglik = loglik
    )
  )
}

.nco_validate_dag_main_effects <- function(
    main_effects, coefficients, planned_ids, label) {
  failure <- function(reason, detail) {
    list(ok = FALSE, reason = reason, detail = detail)
  }
  required_fields <- c(
    "covariateId", "logRr", "logLb95", "logUb95", "seLogRr"
  )
  if (!is.data.frame(main_effects) ||
      nrow(main_effects) != length(planned_ids) ||
      !all(required_fields %in% names(main_effects))) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelmainEffectEstimates must contain one row per planned DAG covariate with fields %s.",
        label, paste(required_fields, collapse = ", ")
      )
    ))
  }
  raw_ids <- main_effects$covariateId
  if (!is.numeric(raw_ids) ||
      length(raw_ids) != nrow(main_effects) ||
      anyNA(raw_ids) ||
      any(!is.finite(raw_ids)) ||
      any(raw_ids <= 0) ||
      any(raw_ids != floor(raw_ids)) ||
      any(raw_ids > .Machine$integer.max)) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelmainEffectEstimates covariateId values must be finite positive whole numbers within integer range; observed [%s].",
        label, paste(raw_ids, collapse = ", ")
      )
    ))
  }
  observed_ids <- as.integer(raw_ids)
  planned_int_ids <- as.integer(unname(planned_ids))
  if (length(unique(observed_ids)) != length(planned_int_ids) ||
      !setequal(observed_ids, planned_int_ids)) {
    return(failure(
      "outcome_model_failed",
      sprintf(
        "%s Cox model outcomeModelmainEffectEstimates covariateId set must match planned DAG covariate IDs [%s] exactly; observed [%s].",
        label,
        paste(planned_int_ids, collapse = ", "),
        paste(observed_ids, collapse = ", ")
      )
    ))
  }
  main_log_rr <- main_effects$logRr
  if (!is.numeric(main_log_rr) ||
      length(main_log_rr) != nrow(main_effects) ||
      anyNA(main_log_rr) || any(!is.finite(main_log_rr))) {
    return(failure(
      "unidentifiable_or_separated",
      sprintf(
        "%s Cox model DAG covariate main-effect logRr estimates must be finite numeric values.",
        label
      )
    ))
  }
  for (field in c("logLb95", "logUb95", "seLogRr")) {
    column <- main_effects[[field]]
    if (!is.numeric(column) ||
        length(column) != nrow(main_effects)) {
      return(failure(
        "outcome_model_failed",
        sprintf(
          "%s Cox model DAG covariate main-effect field %s must be numeric with one value per planned covariate.",
          label, field
        )
      ))
    }
  }
  # Nuisance main-effect confidence bounds/seLogRr are not used for calibration
  # and may be non-finite (e.g. +/-Inf) in Cyclops even when every coefficient
  # is finite and the treatment estimate passes independent Cox verification.
  # Stage 6 requires finite coefficients and a finite treatment CI, so require
  # numeric typed nuisance fields and finite main-effect logRr estimates.
  for (row_index in seq_len(nrow(main_effects))) {
    key <- as.character(observed_ids[[row_index]])
    if (!(key %in% names(coefficients))) {
      return(failure(
        "outcome_model_failed",
        sprintf(
          "%s Cox model main-effect estimate covariateId %s is missing from fitted coefficients.",
          label, key
        )
      ))
    }
    coefficient_value <- coefficients[[key]]
    if (!is.numeric(coefficient_value) ||
        length(coefficient_value) != 1L ||
        is.na(coefficient_value) ||
        !is.finite(coefficient_value)) {
      return(failure(
        "unidentifiable_or_separated",
        sprintf(
          "%s Cox model coefficient for covariateId %s is non-finite.",
          label, key
        )
      ))
    }
    coefficient_value <- as.double(unname(coefficient_value))
    main_value <- as.double(unname(main_log_rr[[row_index]]))
    tolerance <- 1e-8 * max(1, abs(coefficient_value))
    if (abs(main_value - coefficient_value) > tolerance) {
      return(failure(
        "outcome_model_failed",
        sprintf(
          "%s Cox model main-effect logRr %.8g for covariateId %s disagrees with fitted coefficient %.8g.",
          label, main_value, key, coefficient_value
        )
      ))
    }
  }
  list(ok = TRUE, reason = NA_character_, detail = NA_character_)
}

.nco_fit_ps_stratified_control <- function(
    nco_pop, outcome_row, record_coefficients = NULL) {
  metadata <- .nco_outcome_metadata(outcome_row)
  counts <- .nco_extract_control_counts(
    nco_pop, require_stratum = TRUE
  )
  label <- sprintf(
    "Negative control outcome %s (%s)",
    metadata$outcome_id, metadata$concept_name
  )
  if (counts$celecoxib_events == 0L || counts$comparator_events == 0L) {
    zero_arms <- c(
      if (counts$celecoxib_events == 0L) "celecoxib",
      if (counts$comparator_events == 0L) "comparator"
    )
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "zero_events_in_arm",
      skip_detail = sprintf(
        "%s has zero events in arm(s): %s (celecoxib %d/%d events, comparator %d/%d events).",
        label, paste(zero_arms, collapse = ", "),
        counts$celecoxib_events, counts$celecoxib_n,
        counts$comparator_events, counts$comparator_n
      )
    ))
  }
  stratum_id <- as.integer(nco_pop$stratumId)
  treatment <- as.numeric(nco_pop$treatment)
  event_status <- counts$event_status
  unique_strata <- sort(unique(stratum_id))
  informative <- vapply(
    unique_strata,
    function(stratum_value) {
      rows <- stratum_id == stratum_value
      any(treatment[rows] == 1) &&
        any(treatment[rows] == 0) &&
        any(event_status[rows] == 1L)
    },
    logical(1)
  )
  n_informative <- as.integer(sum(informative))
  if (n_informative < 1L) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "no_informative_strata",
      skip_detail = sprintf(
        "%s has no informative PS stratum containing both treatment arms and at least one event (n_strata=%d).",
        label, as.integer(length(unique_strata))
      )
    ))
  }
  fit_args <- CohortMethod::createFitOutcomeModelArgs(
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
  fit_result <- .nco_run_cohort_method_fit(
    population = nco_pop,
    fit_outcome_model_args = fit_args,
    label = label
  )
  if (!isTRUE(fit_result$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = fit_result$reason,
      skip_detail = fit_result$detail
    ))
  }
  model <- fit_result$model
  common <- .nco_validate_model_treatment(model, label)
  if (!isTRUE(common$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = common$reason,
      skip_detail = common$detail
    ))
  }
  if (!identical(model$outcomeModelStratified, TRUE) ||
      !identical(model$outcomeModelUseCovariates, FALSE)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s stratified Cox model flags are inconsistent (stratified must be TRUE and useCovariates FALSE).",
        label
      )
    ))
  }
  reference_attempt <- tryCatch(
    .nco_fit_stratified_breslow_reference(nco_pop, label),
    error = function(error) error
  )
  if (inherits(reference_attempt, "error")) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s independent stratified Breslow reference failed: %s",
        label, conditionMessage(reference_attempt)
      )
    ))
  }
  if (!isTRUE(reference_attempt$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = reference_attempt$reason,
      skip_detail = reference_attempt$detail
    ))
  }
  reference <- reference_attempt$reference
  values <- common$values
  treatment_tolerance <- 1e-4 * max(1, abs(reference$beta))
  if (abs(values$log_hr - reference$beta) > treatment_tolerance) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s Cox model treatment log HR %.6g disagrees with independent stratified Breslow reference %.6g (difference %.6g, tolerance %.6g).",
        label, values$log_hr, reference$beta,
        abs(values$log_hr - reference$beta), treatment_tolerance
      )
    ))
  }
  loglik_tolerance <- 1e-4 * max(1, abs(reference$loglik))
  if (abs(values$loglik - reference$loglik) > loglik_tolerance) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s Cox model log-likelihood %.6g disagrees with independent stratified Breslow reference %.6g (difference %.6g, tolerance %.6g).",
        label, values$loglik, reference$loglik,
        abs(values$loglik - reference$loglik), loglik_tolerance
      )
    ))
  }
  target_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  cutoff_tolerance <- 5e-3
  profile_bounds <- list(lower = values$log_lb, upper = values$log_ub)
  for (bound_name in names(profile_bounds)) {
    bound_value <- profile_bounds[[bound_name]]
    profile_loglik <- .nco_eval_stratified_breslow_cox(
      beta = bound_value,
      treatment = reference$treatment,
      time = reference$time,
      status = reference$status,
      stratum_id = reference$stratum_id
    )$loglik
    drop <- reference$loglik - profile_loglik
    if (!is.finite(profile_loglik) || !is.finite(drop) ||
        abs(drop - target_drop) > cutoff_tolerance) {
      return(.nco_skip_row(
        metadata = metadata,
        counts = counts,
        skip_reason = "outcome_model_failed",
        skip_detail = sprintf(
          "%s Cox model %s 95%% profile-likelihood CI bound %.6g failed independent stratified Breslow cutoff check: observed drop %.6g, expected %.4f (tolerance %.3g).",
          label, bound_name, bound_value, drop, target_drop,
          cutoff_tolerance
        )
      ))
    }
  }
  .nco_finalize_control_row(
    metadata = metadata,
    counts = counts,
    values = values,
    label = label,
    coefficient_model = "ps_stratified_cox",
    record_coefficients = record_coefficients
  )
}

.nco_fit_dag_adjusted_control <- function(
    nco_pop, nco_cmd, resolved_map, outcome_row,
    record_coefficients = NULL) {
  metadata <- .nco_outcome_metadata(outcome_row)
  if (!is.list(resolved_map) ||
      !all(c("planned_ids", "planned_nodes", "binary_names") %in%
        names(resolved_map))) {
    .nco_abort(
      "resolved_map must contain planned_ids, planned_nodes, and binary_names."
    )
  }
  planned_ids <- resolved_map$planned_ids
  planned_nodes <- resolved_map$planned_nodes
  binary_names <- resolved_map$binary_names
  if (!is.numeric(planned_ids) || is.null(names(planned_ids)) ||
      !("age" %in% names(planned_ids)) ||
      !all(binary_names %in% names(planned_ids)) ||
      "age" %in% binary_names ||
      anyDuplicated(names(planned_ids)) > 0L ||
      anyDuplicated(as.integer(planned_ids)) > 0L) {
    .nco_abort(
      "resolved_map planned_ids must be distinct named positive integer covariate IDs including 'age' and binary_names."
    )
  }
  counts <- .nco_extract_control_counts(
    nco_pop, require_stratum = FALSE
  )
  label <- sprintf(
    "Negative control outcome %s (%s)",
    metadata$outcome_id, metadata$concept_name
  )
  if (counts$celecoxib_events == 0L || counts$comparator_events == 0L) {
    zero_arms <- c(
      if (counts$celecoxib_events == 0L) "celecoxib",
      if (counts$comparator_events == 0L) "comparator"
    )
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "zero_events_in_arm",
      skip_detail = sprintf(
        "%s has zero events in arm(s): %s (celecoxib %d/%d events, comparator %d/%d events).",
        label, paste(zero_arms, collapse = ", "),
        counts$celecoxib_events, counts$celecoxib_n,
        counts$comparator_events, counts$comparator_n
      )
    ))
  }
  required_population <- c(
    "rowId", "treatment", "outcomeCount", "survivalTime",
    "cohortStartDate"
  )
  .nco_require_columns(
    nco_pop, required_population, "Negative-control study population"
  )
  row_ids <- as.numeric(nco_pop$rowId)
  planned_numeric <- as.numeric(unname(planned_ids))
  covariates <- tryCatch(
    nco_cmd$covariates |>
      dplyr::filter(
        .data$rowId %in% local(row_ids) &
          .data$covariateId %in% local(planned_numeric)
      ) |>
      dplyr::select("rowId", "covariateId", "covariateValue") |>
      dplyr::collect() |>
      as.data.frame(),
    error = function(error) {
      .nco_abort(
        "Could not collect NCO DAG covariates for outcome_id %s: %s",
        metadata$outcome_id, conditionMessage(error)
      )
    }
  )
  .nco_require_columns(
    covariates,
    c("rowId", "covariateId", "covariateValue"),
    "NCO DAG covariates"
  )
  if (nrow(covariates) > 0L) {
    covariate_row_id <- covariates$rowId
    if (!is.numeric(covariate_row_id) ||
        anyNA(covariate_row_id) || any(!is.finite(covariate_row_id)) ||
        any(covariate_row_id != floor(covariate_row_id))) {
      .nco_abort(
        "NCO DAG covariates rowId must contain finite whole numbers."
      )
    }
    covariate_id <- covariates$covariateId
    if (!is.numeric(covariate_id) || anyNA(covariate_id) ||
        any(!is.finite(covariate_id)) ||
        any(covariate_id != floor(covariate_id)) ||
        any(!(as.numeric(covariate_id) %in% planned_numeric))) {
      .nco_abort(
        "NCO DAG covariates covariateId must match planned DAG covariate IDs."
      )
    }
    covariate_value <- covariates$covariateValue
    if (!is.numeric(covariate_value) || anyNA(covariate_value) ||
        any(!is.finite(covariate_value))) {
      .nco_abort(
        "NCO DAG covariates covariateValue must be finite numeric values."
      )
    }
    duplicate_pair <- which(duplicated(data.frame(
      rowId = covariate_row_id,
      covariateId = covariate_id
    )))
    if (length(duplicate_pair) > 0L) {
      index <- duplicate_pair[[1L]]
      .nco_abort(
        "NCO DAG covariates contain duplicate (rowId, covariateId) pair for rowId %s and covariateId %s.",
        .nco_format_value(covariate_row_id[[index]]),
        .nco_format_value(covariate_id[[index]])
      )
    }
    binary_ids <- as.integer(unname(planned_ids[binary_names]))
    binary_rows <- which(as.integer(covariate_id) %in% binary_ids)
    bad_binary <- binary_rows[covariate_value[binary_rows] != 1]
    if (length(bad_binary) > 0L) {
      index <- bad_binary[[1L]]
      .nco_abort(
        "NCO DAG binary covariate %s must equal 1 for every emitted row; observed %s for rowId %s.",
        .nco_format_value(covariate_id[[index]]),
        .nco_format_value(covariate_value[[index]]),
        .nco_format_value(covariate_row_id[[index]])
      )
    }
  } else {
    covariate_row_id <- numeric(0)
    covariate_id <- numeric(0)
    covariate_value <- numeric(0)
  }
  age_id <- as.integer(planned_ids[["age"]])
  age_rows <- which(as.integer(covariate_id) == age_id)
  age_match <- match(row_ids, covariate_row_id[age_rows])
  if (anyNA(age_match)) {
    missing_index <- which(is.na(age_match))[[1L]]
    .nco_abort(
      "NCO DAG covariates are missing age covariate %s for rowId %s (outcome_id %s).",
      .nco_format_value(age_id),
      .nco_format_value(row_ids[[missing_index]]),
      metadata$outcome_id
    )
  }
  ages <- as.numeric(covariate_value[age_rows[age_match]])
  if (anyNA(ages) || any(!is.finite(ages)) || any(ages <= 0)) {
    .nco_abort(
      "NCO DAG age covariate %s must be finite and positive for every population subject.",
      .nco_format_value(age_id)
    )
  }
  if (length(unique(ages)) < 2L) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = sprintf(
        "%s age covariate %s has no variation in the NCO risk set; the age adjustment term is degenerate.",
        label, .nco_format_value(age_id)
      )
    ))
  }
  age_mean <- mean(ages)
  age_sd <- stats::sd(ages)
  age_max <- max(ages)
  if (!is.finite(age_mean) || !is.finite(age_sd) || age_sd <= 0 ||
      !is.finite(age_max) || age_max <= 0) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = sprintf(
        "%s age covariate %s has degenerate variation in the NCO risk set (mean %.6g, sd %.6g, max %.6g).",
        label, .nco_format_value(age_id), age_mean, age_sd, age_max
      )
    ))
  }
  age_std <- (ages - age_mean) / age_sd
  treatment <- as.numeric(nco_pop$treatment)
  binary_matrix <- matrix(
    0,
    nrow = length(row_ids),
    ncol = length(binary_names),
    dimnames = list(NULL, binary_names)
  )
  for (term in binary_names) {
    cov_id <- as.integer(planned_ids[[term]])
    node <- planned_nodes[[term]]
    cov_rows <- covariate_row_id[
      as.integer(covariate_id) == cov_id
    ]
    x_j <- as.integer(row_ids %in% cov_rows)
    for (level in c(0L, 1L)) {
      if (!any(counts$event_status == 1L & x_j == level)) {
        return(.nco_skip_row(
          metadata = metadata,
          counts = counts,
          skip_reason = "zero_events_in_covariate_level",
          skip_detail = sprintf(
            "%s binary DAG covariate term '%s' (node '%s', covariateId %s) has zero events in level %d.",
            label, term, node, .nco_format_value(cov_id), level
          )
        ))
      }
    }
    binary_matrix[, term] <- as.numeric(x_j)
  }
  design <- cbind(
    intercept = 1,
    treatment = treatment,
    age = age_std,
    binary_matrix
  )
  design_rank <- qr(design)$rank
  if (design_rank < ncol(design)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = sprintf(
        "%s DAG adjustment design matrix is not full rank (rank %d of %d); planned DAG terms are collinear or degenerate.",
        label, as.integer(design_rank), as.integer(ncol(design))
      )
    ))
  }
  X_std <- cbind(
    treatment = treatment,
    age = age_std,
    binary_matrix
  )
  colnames(X_std) <- c("treatment", "age", binary_names)
  time <- as.numeric(nco_pop$survivalTime)
  status <- counts$event_status
  info0 <- .nco_eval_breslow_cox(
    numeric(ncol(X_std)), X_std, time, status
  )$info
  pd0 <- .nco_check_positive_definite(
    info = info0,
    term_labels = colnames(X_std),
    context = sprintf(
      "%s DAG Cox model event risk-set information (beta = 0)", label
    ),
    min_eig = 1e-8,
    min_ratio = 1e-8
  )
  if (!isTRUE(pd0$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = pd0$detail
    ))
  }
  fit_args <- CohortMethod::createFitOutcomeModelArgs(
    modelType = "cox",
    stratified = FALSE,
    useCovariates = TRUE,
    includeCovariateIds = unname(as.numeric(planned_ids)),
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
  fit_result <- .nco_run_cohort_method_fit(
    population = nco_pop,
    fit_outcome_model_args = fit_args,
    label = label,
    cohort_method_data = nco_cmd
  )
  if (!isTRUE(fit_result$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = fit_result$reason,
      skip_detail = fit_result$detail
    ))
  }
  model <- fit_result$model
  common <- .nco_validate_model_treatment(model, label)
  if (!isTRUE(common$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = common$reason,
      skip_detail = common$detail
    ))
  }
  if (!identical(model$outcomeModelUseCovariates, TRUE) ||
      !identical(model$outcomeModelStratified, FALSE)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s DAG-adjusted Cox model flags are inconsistent (useCovariates must be TRUE and stratified FALSE).",
        label
      )
    ))
  }
  values <- common$values
  coefficients <- values$coefficients
  coefficient_names <- names(coefficients)
  expected_keys <- c(
    values$treatment_key,
    as.character(as.integer(unname(planned_ids)))
  )
  missing_keys <- setdiff(expected_keys, coefficient_names)
  unexpected_keys <- setdiff(coefficient_names, expected_keys)
  if (length(missing_keys) > 0L || length(unexpected_keys) > 0L ||
      length(coefficient_names) != length(expected_keys)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s Cox model coefficient set does not match treatment and planned DAG covariate IDs: missing [%s], unexpected [%s].",
        label,
        paste(missing_keys, collapse = ", "),
        paste(unexpected_keys, collapse = ", ")
      )
    ))
  }
  if (any(!is.finite(coefficients))) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = sprintf(
        "%s Cox model contains non-finite coefficient value(s).",
        label
      )
    ))
  }
  main_effects_attempt <- .nco_validate_dag_main_effects(
    main_effects = model$outcomeModelmainEffectEstimates,
    coefficients = coefficients,
    planned_ids = planned_ids,
    label = label
  )
  if (!isTRUE(main_effects_attempt$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = main_effects_attempt$reason,
      skip_detail = main_effects_attempt$detail
    ))
  }
  age_key <- as.character(as.integer(planned_ids[["age"]]))
  age_coefficient <- coefficients[[age_key]]
  beta_cm_std <- c(
    treatment = values$log_hr,
    age = unname(age_coefficient) * (age_sd / age_max)
  )
  for (term in binary_names) {
    key <- as.character(as.integer(planned_ids[[term]]))
    beta_cm_std[[term]] <- unname(coefficients[[key]])
  }
  if (length(beta_cm_std) != ncol(X_std) ||
      !setequal(names(beta_cm_std), colnames(X_std))) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s standardized Cox design terms [%s] do not match mapped coefficients [%s].",
        label,
        paste(colnames(X_std), collapse = ", "),
        paste(names(beta_cm_std), collapse = ", ")
      )
    ))
  }
  beta_cm_std <- beta_cm_std[colnames(X_std)]
  reference_attempt <- tryCatch(
    .nco_fit_breslow_cox_reference(
      X = X_std,
      time = time,
      status = status,
      label = label
    ),
    error = function(error) error
  )
  if (inherits(reference_attempt, "error")) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s independent multivariate Breslow reference failed: %s",
        label, conditionMessage(reference_attempt)
      )
    ))
  }
  if (!isTRUE(reference_attempt$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = reference_attempt$reason,
      skip_detail = reference_attempt$detail
    ))
  }
  reference <- reference_attempt$reference
  if (!setequal(names(reference$beta), colnames(X_std))) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s independent Breslow reference coefficients [%s] do not match design terms [%s].",
        label,
        paste(names(reference$beta), collapse = ", "),
        paste(colnames(X_std), collapse = ", ")
      )
    ))
  }
  reference_treatment <- reference$beta[["treatment"]]
  treatment_tolerance <- 1e-4 * max(1, abs(reference_treatment))
  if (abs(values$log_hr - reference_treatment) > treatment_tolerance) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s Cox model treatment log HR %.6g disagrees with independent Breslow reference %.6g (difference %.6g, tolerance %.6g).",
        label, values$log_hr, reference_treatment,
        abs(values$log_hr - reference_treatment), treatment_tolerance
      )
    ))
  }
  loglik_tolerance <- 1e-4 * max(1, abs(reference$loglik))
  if (abs(values$loglik - reference$loglik) > loglik_tolerance) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s Cox model log-likelihood %.6g disagrees with independent Breslow reference %.6g (difference %.6g, tolerance %.6g).",
        label, values$loglik, reference$loglik,
        abs(values$loglik - reference$loglik), loglik_tolerance
      )
    ))
  }
  for (term in names(beta_cm_std)) {
    reference_value <- reference$beta[[term]]
    tolerance <- if (identical(term, "treatment")) {
      1e-4 * max(1, abs(reference_value))
    } else {
      1e-3 * max(1, abs(reference_value))
    }
    if (!is.finite(beta_cm_std[[term]]) ||
        abs(beta_cm_std[[term]] - reference_value) > tolerance) {
      return(.nco_skip_row(
        metadata = metadata,
        counts = counts,
        skip_reason = "outcome_model_failed",
        skip_detail = sprintf(
          "%s rescaled Cyclops coefficient for term '%s' (%.6g) disagrees with independent Breslow reference (%.6g) (difference %.6g, tolerance %.6g).",
          label, term, beta_cm_std[[term]], reference_value,
          abs(beta_cm_std[[term]] - reference_value), tolerance
        )
      ))
    }
  }
  evaluated_cm <- .nco_eval_breslow_cox(
    beta_cm_std, reference$X, reference$time, reference$status
  )
  score_tolerance <- 1e-3 * max(1, reference$n_events)
  max_score <- max(abs(evaluated_cm$score))
  if (!is.finite(max_score) || max_score > score_tolerance) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "outcome_model_failed",
      skip_detail = sprintf(
        "%s Cyclops fitted estimate is not stationary under the exact Breslow score: max |score| %.6g exceeds tolerance %.6g.",
        label, max_score, score_tolerance
      )
    ))
  }
  pd_cm <- .nco_check_positive_definite(
    info = evaluated_cm$info,
    term_labels = colnames(reference$X),
    context = sprintf(
      "%s Cyclops fit observed Fisher information", label
    ),
    min_eig = 1e-6,
    min_ratio = 1e-6
  )
  if (!isTRUE(pd_cm$ok)) {
    return(.nco_skip_row(
      metadata = metadata,
      counts = counts,
      skip_reason = "unidentifiable_or_separated",
      skip_detail = pd_cm$detail
    ))
  }
  target_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  cutoff_tolerance <- 5e-3
  profile_bounds <- list(lower = values$log_lb, upper = values$log_ub)
  for (bound_name in names(profile_bounds)) {
    bound_value <- profile_bounds[[bound_name]]
    if (ncol(reference$X) == 1L) {
      profile_ll <- .nco_eval_breslow_cox(
        beta = bound_value,
        X = reference$X,
        time = reference$time,
        status = reference$status
      )$loglik
    } else {
      nuisance_attempt <- .nco_fit_breslow_cox_reference(
        X = reference$X[, -1L, drop = FALSE],
        time = reference$time,
        status = reference$status,
        label = sprintf(
          "%s %s 95%% profile CI nuisance", label, bound_name
        ),
        offset = bound_value * reference$X[, 1L]
      )
      if (!isTRUE(nuisance_attempt$ok)) {
        return(.nco_skip_row(
          metadata = metadata,
          counts = counts,
          skip_reason = nuisance_attempt$reason,
          skip_detail = nuisance_attempt$detail
        ))
      }
      profile_ll <- nuisance_attempt$reference$loglik
    }
    drop <- reference$loglik - profile_ll
    if (!is.finite(profile_ll) || !is.finite(drop) ||
        abs(drop - target_drop) > cutoff_tolerance) {
      return(.nco_skip_row(
        metadata = metadata,
        counts = counts,
        skip_reason = "outcome_model_failed",
        skip_detail = sprintf(
          "%s Cox model %s 95%% profile-likelihood CI bound %.6g failed independent Breslow cutoff check: observed drop %.6g, expected %.4f (tolerance %.3g).",
          label, bound_name, bound_value, drop, target_drop,
          cutoff_tolerance
        )
      ))
    }
  }
  .nco_finalize_control_row(
    metadata = metadata,
    counts = counts,
    values = values,
    label = label,
    coefficient_model = "dag_adjusted_cox",
    record_coefficients = record_coefficients
  )
}

.nco_verify_dag_population <- function(
    nco_pop, nco_cohorts, canonical, outcome_id) {
  required <- c(
    "rowId", "treatment", "outcomeCount", "survivalTime",
    "cohortStartDate"
  )
  .nco_require_columns(
    nco_pop, required, "Negative-control study population"
  )
  row_id <- nco_pop$rowId
  if (!is.numeric(row_id) || anyNA(row_id) ||
      any(!is.finite(row_id)) || any(row_id != floor(row_id))) {
    .nco_abort(
      "Negative-control population rowId must contain finite whole numbers."
    )
  }
  if (anyDuplicated(row_id) > 0L) {
    .nco_abort(
      "Negative-control population rowId contains duplicate value %s.",
      .nco_format_value(row_id[[anyDuplicated(row_id)]])
    )
  }
  cohort_match <- match(row_id, nco_cohorts$rowId)
  missing_cohort <- which(is.na(cohort_match))
  if (length(missing_cohort) > 0L) {
    .nco_abort(
      "DAG NCO population parity failed for outcome_id %s: rowId %s is absent from NCO cohorts.",
      outcome_id,
      .nco_format_value(row_id[[missing_cohort[[1L]]]])
    )
  }
  person_id <- nco_cohorts$personId[cohort_match]
  canonical_match <- match(person_id, canonical$person_id)
  missing_canonical <- which(is.na(canonical_match))
  if (length(missing_canonical) > 0L) {
    .nco_abort(
      "DAG NCO population parity failed for outcome_id %s: subject %s is absent from study$canonical.",
      outcome_id, person_id[[missing_canonical[[1L]]]]
    )
  }
  treatment <- nco_pop$treatment
  if (!is.numeric(treatment) || length(treatment) != nrow(nco_pop) ||
      anyNA(treatment) || any(!is.finite(treatment)) ||
      !all(treatment %in% c(0, 1))) {
    .nco_abort(
      "Negative-control population treatment must contain only finite 0 and 1 values."
    )
  }
  bad_treatment <- which(
    as.numeric(treatment) !=
      as.numeric(nco_cohorts$treatment[cohort_match])
  )
  if (length(bad_treatment) > 0L) {
    index <- bad_treatment[[1L]]
    .nco_abort(
      "DAG NCO population parity failed for treatment for outcome_id %s subject %s: population %s, NCO cohorts %s.",
      outcome_id, person_id[[index]],
      .nco_format_value(treatment[[index]]),
      .nco_format_value(nco_cohorts$treatment[[cohort_match[[index]]]])
    )
  }
  population_dates <- .nco_coerce_dates(
    nco_pop$cohortStartDate,
    "Negative-control population cohortStartDate"
  )
  bad_date <- which(
    population_dates != nco_cohorts$cohortStartDate[cohort_match]
  )
  if (length(bad_date) > 0L) {
    index <- bad_date[[1L]]
    .nco_abort(
      "DAG NCO population parity failed for cohortStartDate for outcome_id %s subject %s: population %s, NCO cohorts %s.",
      outcome_id, person_id[[index]],
      .nco_format_value(population_dates[[index]]),
      .nco_format_value(
        nco_cohorts$cohortStartDate[[cohort_match[[index]]]]
      )
    )
  }
  outcome_count <- nco_pop$outcomeCount
  if (!is.numeric(outcome_count) || length(outcome_count) != nrow(nco_pop) ||
      anyNA(outcome_count) || any(!is.finite(outcome_count)) ||
      any(outcome_count < 0) ||
      any(outcome_count != floor(outcome_count))) {
    .nco_abort(
      "Negative-control population outcomeCount must contain finite nonnegative whole numbers."
    )
  }
  survival_time <- nco_pop$survivalTime
  if (!is.numeric(survival_time) || length(survival_time) != nrow(nco_pop) ||
      anyNA(survival_time) || any(!is.finite(survival_time)) ||
      any(survival_time <= 0)) {
    .nco_abort(
      "Negative-control population survivalTime must contain finite positive values."
    )
  }
  invisible(TRUE)
}

.nco_align_ps_population <- function(
    nco_pop, nco_cohorts, nco_outcomes, stratum_lookup, study, outcome_id) {
  if (!is.data.frame(nco_pop)) {
    .nco_abort("Negative-control study population must be a data.frame.")
  }
  pop_metadata <- attr(nco_pop, "metaData")
  required_pop <- c(
    "rowId", "treatment", "outcomeCount", "survivalTime",
    "cohortStartDate"
  )
  .nco_require_columns(
    nco_pop, required_pop, "Negative-control study population"
  )
  pop_row_id <- nco_pop$rowId
  if (!is.numeric(pop_row_id) || anyNA(pop_row_id) ||
      any(!is.finite(pop_row_id)) ||
      any(pop_row_id != floor(pop_row_id)) ||
      anyDuplicated(pop_row_id) > 0L) {
    .nco_abort(
      "Negative-control population rowId must contain unique finite whole numbers."
    )
  }
  pop_cohort_match <- match(pop_row_id, nco_cohorts$rowId)
  missing_cohort <- which(is.na(pop_cohort_match))
  if (length(missing_cohort) > 0L) {
    .nco_abort(
      "PS alignment failed: NCO population rowId %s is absent from NCO cohorts.",
      .nco_format_value(pop_row_id[[missing_cohort[[1L]]]])
    )
  }
  pop_person_id <- nco_cohorts$personId[pop_cohort_match]
  if (anyDuplicated(pop_person_id) > 0L) {
    .nco_abort(
      "PS alignment failed: duplicate subject %s in NCO population.",
      pop_person_id[[anyDuplicated(pop_person_id)]]
    )
  }
  pop_treatment <- nco_pop$treatment
  if (!is.numeric(pop_treatment) || anyNA(pop_treatment) ||
      !all(pop_treatment %in% c(0, 1))) {
    .nco_abort(
      "PS alignment failed: NCO population treatment must contain only 0 and 1."
    )
  }
  bad_treatment <- which(
    as.numeric(pop_treatment) !=
      as.numeric(nco_cohorts$treatment[pop_cohort_match])
  )
  if (length(bad_treatment) > 0L) {
    index <- bad_treatment[[1L]]
    .nco_abort(
      "PS alignment failed for treatment: subject %s population treatment %s, NCO cohorts treatment %s.",
      pop_person_id[[index]],
      .nco_format_value(pop_treatment[[index]]),
      .nco_format_value(
        nco_cohorts$treatment[[pop_cohort_match[[index]]]]
      )
    )
  }
  pop_dates <- .nco_coerce_dates(
    nco_pop$cohortStartDate,
    "Negative-control population cohortStartDate"
  )
  bad_date <- which(
    pop_dates != nco_cohorts$cohortStartDate[pop_cohort_match]
  )
  if (length(bad_date) > 0L) {
    index <- bad_date[[1L]]
    .nco_abort(
      "PS alignment failed for cohortStartDate: subject %s population date %s, NCO cohorts date %s.",
      pop_person_id[[index]],
      .nco_format_value(pop_dates[[index]]),
      .nco_format_value(
        nco_cohorts$cohortStartDate[[pop_cohort_match[[index]]]]
      )
    )
  }
  risk_window_start <- .nco_validate_risk_window_start(
    study$risk_window_start
  )
  lookup_ids <- stratum_lookup$person_id
  pop_ids <- pop_person_id
  .nco_verify_stratum_lookup_against_cohorts(
    stratum_lookup, nco_cohorts
  )

  if (risk_window_start == 1L) {
    missing_in_pop <- setdiff(lookup_ids, pop_ids)
    extra_in_pop <- setdiff(pop_ids, lookup_ids)
    if (length(missing_in_pop) > 0L ||
        length(extra_in_pop) > 0L ||
        length(pop_ids) != length(lookup_ids)) {
      .nco_abort(
        "PS stratum alignment parity failed at risk_window_start 1: NCO population has %d subject(s), verified stratum assignments have %d subject(s); missing from NCO population: [%s]; unexpected in NCO population: [%s].",
        as.integer(length(pop_ids)),
        as.integer(length(lookup_ids)),
        .nco_preview_values(missing_in_pop),
        .nco_preview_values(extra_in_pop)
      )
    }
    lookup_match <- match(pop_ids, lookup_ids)
    if (anyNA(lookup_match)) {
      .nco_abort(
        "PS stratum alignment parity failed at risk_window_start 1: could not align NCO population to verified stratum assignments by person_id."
      )
    }
    bad_lookup_treatment <- which(
      as.numeric(pop_treatment) !=
        as.numeric(stratum_lookup$treatment[lookup_match])
    )
    if (length(bad_lookup_treatment) > 0L) {
      index <- bad_lookup_treatment[[1L]]
      .nco_abort(
        "PS alignment failed for treatment: subject %s population treatment %s, stratum assignment treatment %s.",
        pop_ids[[index]],
        .nco_format_value(pop_treatment[[index]]),
        .nco_format_value(
          stratum_lookup$treatment[[lookup_match[[index]]]]
        )
      )
    }
    bad_lookup_date <- which(
      pop_dates != stratum_lookup$cohort_start_date[lookup_match]
    )
    if (length(bad_lookup_date) > 0L) {
      index <- bad_lookup_date[[1L]]
      .nco_abort(
        "PS alignment failed for cohortStartDate: subject %s population date %s, stratum assignment cohort_start_date %s.",
        pop_ids[[index]],
        .nco_format_value(pop_dates[[index]]),
        .nco_format_value(
          stratum_lookup$cohort_start_date[[lookup_match[[index]]]]
        )
      )
    }
    aligned <- nco_pop
    aligned$stratumId <- as.integer(
      stratum_lookup$stratum_id[lookup_match]
    )
    attr(aligned, "metaData") <- pop_metadata
    rownames(aligned) <- NULL
    return(aligned)
  }

  missing_lookup_from_pop <- setdiff(lookup_ids, pop_ids)
  if (length(missing_lookup_from_pop) > 0L) {
    .nco_require_columns(
      nco_outcomes, c("rowId", "outcomeId", "daysToEvent"),
      "NCO extraction outcomes"
    )
    if (nrow(nco_outcomes) > 0L) {
      outcomes_match <- match(
        nco_outcomes$rowId, nco_cohorts$rowId
      )
      if (anyNA(outcomes_match)) {
        .nco_abort(
          "PS landmark alignment failed: NCO outcomes reference unknown rowId %s.",
          .nco_format_value(
            nco_outcomes$rowId[[which(is.na(outcomes_match))[[1L]]]]
          )
        )
      }
      outcome_person <- nco_cohorts$personId[outcomes_match]
      outcome_ids <- as.numeric(nco_outcomes$outcomeId)
      outcome_days <- as.numeric(nco_outcomes$daysToEvent)
    } else {
      outcome_person <- character(0)
      outcome_ids <- numeric(0)
      outcome_days <- numeric(0)
    }
    for (subject_id in missing_lookup_from_pop) {
      matching_rows <- which(
        outcome_person == subject_id &
          outcome_ids == as.numeric(outcome_id)
      )
      observed_days <- outcome_days[matching_rows]
      has_prior_nco <- any(
        is.finite(observed_days) &
          observed_days >= 1 &
          observed_days <= (risk_window_start - 1L)
      )
      if (!has_prior_nco) {
        .nco_abort(
          "PS landmark alignment failed: subject %s is in verified stratum assignments but absent from the NCO population for outcome_id %s without an extraction-recorded NCO occurrence on days 1..%d; observed daysToEvent: [%s].",
          subject_id, .nco_format_value(outcome_id),
          as.integer(risk_window_start - 1L),
          .nco_preview_values(observed_days)
        )
      }
    }
  }

  pop_extra_not_lookup <- setdiff(pop_ids, lookup_ids)
  if (length(pop_extra_not_lookup) > 0L) {
    canonical <- .nco_normalize_canonical(study$canonical)
    primary_cohorts <- .nco_collect_cohorts(
      study$cohort_method_data, "study$cohort_method_data"
    )
    primary_population <- .nco_primary_population_person_ids(
      study = study,
      primary_cohorts = primary_cohorts,
      canonical = canonical
    )
    for (subject_id in pop_extra_not_lookup) {
      if (subject_id %in% primary_population$person_id) {
        .nco_abort(
          "PS landmark alignment failed: subject %s is in the retained primary study population but absent from verified stratum assignments while present in the NCO population for outcome_id %s.",
          subject_id, .nco_format_value(outcome_id)
        )
      }
      canonical_index <- match(subject_id, canonical$person_id)
      if (is.na(canonical_index)) {
        .nco_abort(
          "PS landmark alignment failed: subject %s is absent from study$canonical.",
          subject_id
        )
      }
      event_date <- canonical$recorded_gi_bleed_date[[canonical_index]]
      index_date <- canonical$index_date[[canonical_index]]
      event_day <- if (is.na(event_date)) {
        NA_integer_
      } else {
        as.integer(event_date - index_date)
      }
      is_early_gi_bleed <- !is.na(event_day) &&
        event_day >= 1L &&
        event_day <= (risk_window_start - 1L)
      if (!is_early_gi_bleed) {
        .nco_abort(
          "PS landmark alignment failed: subject %s is present in the NCO population for outcome_id %s but absent from verified stratum assignments without exclusion from study$population by early GI bleed on days 1..%d (recorded_gi_bleed_date %s, index_date %s, event day %s).",
          subject_id, .nco_format_value(outcome_id),
          as.integer(risk_window_start - 1L),
          .nco_format_value(event_date),
          .nco_format_value(index_date),
          .nco_format_value(event_day)
        )
      }
    }
  }

  keep <- pop_ids %in% lookup_ids
  aligned <- nco_pop[keep, , drop = FALSE]
  joined_ids <- pop_ids[keep]
  lookup_match <- match(joined_ids, lookup_ids)
  if (anyNA(lookup_match)) {
    .nco_abort(
      "PS landmark alignment failed: could not align NCO population intersection to verified stratum assignments by person_id."
    )
  }
  joined_treatment <- aligned$treatment
  bad_treatment <- which(
    as.numeric(joined_treatment) !=
      as.numeric(stratum_lookup$treatment[lookup_match])
  )
  if (length(bad_treatment) > 0L) {
    index <- bad_treatment[[1L]]
    .nco_abort(
      "PS alignment failed for treatment: subject %s population treatment %s, stratum assignment treatment %s.",
      joined_ids[[index]],
      .nco_format_value(joined_treatment[[index]]),
      .nco_format_value(
        stratum_lookup$treatment[[lookup_match[[index]]]]
      )
    )
  }
  joined_dates <- .nco_coerce_dates(
    aligned$cohortStartDate,
    "Negative-control population cohortStartDate"
  )
  bad_date <- which(
    joined_dates !=
      stratum_lookup$cohort_start_date[lookup_match]
  )
  if (length(bad_date) > 0L) {
    index <- bad_date[[1L]]
    .nco_abort(
      "PS alignment failed for cohortStartDate: subject %s population date %s, stratum assignment cohort_start_date %s.",
      joined_ids[[index]],
      .nco_format_value(joined_dates[[index]]),
      .nco_format_value(
        stratum_lookup$cohort_start_date[[lookup_match[[index]]]]
      )
    )
  }
  aligned$stratumId <- as.integer(
    stratum_lookup$stratum_id[lookup_match]
  )
  attr(aligned, "metaData") <- pop_metadata
  rownames(aligned) <- NULL
  aligned
}

.nco_skip_reason_counts <- function(nco_estimates) {
  skipped <- nco_estimates$skip_reason[
    nco_estimates$status == "SKIPPED"
  ]
  if (length(skipped) == 0L) {
    return(data.frame(
      skip_reason = character(0),
      n = integer(0),
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  reasons <- sort(unique(as.character(skipped)), method = "radix")
  counts <- as.integer(vapply(
    reasons,
    function(reason) sum(skipped == reason),
    integer(1)
  ))
  result <- data.frame(
    skip_reason = as.character(reasons),
    n = counts,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

.nco_build_calibrated_row <- function(
    method, status, status_reason, follow_up_mode, risk_window_start,
    n_nco_total, n_nco_estimable, n_nco_skipped, min_estimable,
    primary, null_mean = NA_real_, null_sd = NA_real_,
    calibrated_values = NULL) {
  uncalibrated_p <- 2 * stats::pnorm(
    -abs(primary$log_hr / primary$se_log_hr)
  )
  if (is.null(calibrated_values)) {
    calibrated_hr <- NA_real_
    calibrated_ci_lower <- NA_real_
    calibrated_ci_upper <- NA_real_
    calibrated_log_hr <- NA_real_
    calibrated_se_log_hr <- NA_real_
    calibrated_p <- NA_real_
  } else {
    calibrated_hr <- as.double(calibrated_values$hr)
    calibrated_ci_lower <- as.double(calibrated_values$ci_lower)
    calibrated_ci_upper <- as.double(calibrated_values$ci_upper)
    calibrated_log_hr <- as.double(calibrated_values$log_hr)
    calibrated_se_log_hr <- as.double(calibrated_values$se_log_hr)
    calibrated_p <- as.double(calibrated_values$p)
  }
  result <- data.frame(
    method = as.character(method),
    status = as.character(status),
    status_reason = if (is.na(status_reason)) NA_character_ else
      as.character(status_reason),
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    n_nco_total = as.integer(n_nco_total),
    n_nco_estimable = as.integer(n_nco_estimable),
    n_nco_skipped = as.integer(n_nco_skipped),
    min_estimable = as.integer(min_estimable),
    null_mean = as.double(null_mean),
    null_sd = as.double(null_sd),
    uncalibrated_hr = as.double(primary$hazard_ratio),
    uncalibrated_ci_lower = as.double(primary$ci_95_lower),
    uncalibrated_ci_upper = as.double(primary$ci_95_upper),
    uncalibrated_log_hr = as.double(primary$log_hr),
    uncalibrated_se_log_hr = as.double(primary$se_log_hr),
    uncalibrated_p = as.double(uncalibrated_p),
    calibrated_hr = calibrated_hr,
    calibrated_ci_lower = calibrated_ci_lower,
    calibrated_ci_upper = calibrated_ci_upper,
    calibrated_log_hr = calibrated_log_hr,
    calibrated_se_log_hr = calibrated_se_log_hr,
    calibrated_p = calibrated_p,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

.nco_build_diagnostics <- function(
    method, status, reason, follow_up_mode, risk_window_start,
    n_nco_total, n_nco_estimable, n_nco_skipped, min_estimable,
    skip_reason_counts, staged_table_name, stratum_input_source,
    n_aligned_subjects) {
  list(
    method = as.character(method),
    status = as.character(status),
    reason = if (is.na(reason)) NA_character_ else as.character(reason),
    follow_up_mode = as.character(follow_up_mode),
    risk_window_start = as.integer(risk_window_start),
    n_nco_total = as.integer(n_nco_total),
    n_nco_estimable = as.integer(n_nco_estimable),
    n_nco_skipped = as.integer(n_nco_skipped),
    min_estimable = as.integer(min_estimable),
    skip_reason_counts = skip_reason_counts,
    staged_table_name = if (is.na(staged_table_name)) NA_character_ else
      as.character(staged_table_name),
    stratum_input_source = if (is.na(stratum_input_source)) NA_character_
      else as.character(stratum_input_source),
    n_aligned_subjects = as.integer(n_aligned_subjects)
  )
}

.nco_build_insufficient_result <- function(
    nco_estimates, method, follow_up_mode, risk_window_start,
    min_estimable, primary, skip_reason_counts,
    staged_table_name = NA_character_,
    stratum_input_source = NA_character_,
    n_aligned_subjects = NA_integer_) {
  n_total <- as.integer(nrow(nco_estimates))
  n_estimable <- as.integer(sum(nco_estimates$status == "OK"))
  n_skipped <- as.integer(sum(nco_estimates$status == "SKIPPED"))
  reason <- sprintf(
    "insufficient_estimable_controls: %d of %d discovered negative controls estimable (required >= %d)",
    n_estimable, n_total, as.integer(min_estimable)
  )
  calibrated <- .nco_build_calibrated_row(
    method = method,
    status = "INSUFFICIENT_CONTROLS",
    status_reason = reason,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    n_nco_total = n_total,
    n_nco_estimable = n_estimable,
    n_nco_skipped = n_skipped,
    min_estimable = min_estimable,
    primary = primary,
    null_mean = NA_real_,
    null_sd = NA_real_,
    calibrated_values = NULL
  )
  diagnostics <- .nco_build_diagnostics(
    method = method,
    status = "INSUFFICIENT_CONTROLS",
    reason = reason,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    n_nco_total = n_total,
    n_nco_estimable = n_estimable,
    n_nco_skipped = n_skipped,
    min_estimable = min_estimable,
    skip_reason_counts = skip_reason_counts,
    staged_table_name = staged_table_name,
    stratum_input_source = stratum_input_source,
    n_aligned_subjects = n_aligned_subjects
  )
  list(
    nco_estimates = nco_estimates,
    null = NULL,
    error_model = NULL,
    calibrated = calibrated,
    calibration_diagnostics = diagnostics
  )
}

.nco_connect <- function(connection_details, context) {
  tryCatch(
    DatabaseConnector::connect(connectionDetails = connection_details),
    error = function(error) {
      .nco_abort(
        "Could not connect to private study database during %s: %s",
        context, conditionMessage(error)
      )
    }
  )
}

.nco_with_short_connection <- function(
    connection_details, context, callback) {
  if (!is.function(callback)) {
    .nco_abort("callback must be a function.")
  }
  connection <- .nco_connect(connection_details, context)
  on.exit(
    DatabaseConnector::disconnect(connection = connection),
    add = TRUE
  )
  callback(connection)
}

run_nsaid_negative_control_calibration <- function(
    study,
    primary_estimate,
    method = c("ps_stratified", "dag_adjusted"),
    stratum_assignments = NULL,
    stratified_population = NULL,
    min_estimable = 5L,
    record_coefficients = NULL) {
  if (!is.null(record_coefficients) && !is.function(record_coefficients)) {
    .nco_abort("record_coefficients must be NULL or a function.")
  }
  if (is.character(method) && length(method) == 2L &&
      identical(method, c("ps_stratified", "dag_adjusted"))) {
    method <- "ps_stratified"
  }
  method <- .nco_validate_method(method)
  min_estimable <- .nco_validate_whole_number(
    min_estimable, "min_estimable", min_value = 1L
  )
  validated_study <- .nco_validate_study(study, method)
  primary <- .nco_validate_primary_estimate(primary_estimate, study)
  follow_up_mode <- validated_study$follow_up_mode
  risk_window_start <- validated_study$risk_window_start
  canonical <- validated_study$canonical
  cdm_schema <- validated_study$cdm_schema
  results_schema <- validated_study$results_schema
  connection_details <- study[["connection_details"]]

  old_options <- options(
    errorReportFileLocation = dirname(validated_study$server_path)
  )
  on.exit(options(old_options), add = TRUE)

  # Shared pre-DB identity validation for both estimators: primary cohorts must
  # match canonical subjects 1:1, and the retained primary study population must
  # map uniquely to those cohorts with matching treatment and index date.
  primary_cohorts <- .nco_collect_cohorts(
    study[["cohort_method_data"]], "study$cohort_method_data"
  )
  .nco_verify_extraction_cohorts(primary_cohorts, canonical)
  .nco_primary_population_person_ids(
    study = study,
    primary_cohorts = primary_cohorts,
    canonical = canonical
  )

  stratum_lookup <- NULL
  stratum_source <- NA_character_
  resolved_map <- NULL
  # Deterministic alignment-reference count: for ps_stratified this is the
  # number of subjects in the verified person_id-keyed stratum lookup (the
  # retained primary study population); for dag_adjusted this is the number of
  # canonical subjects in the verified 1:1 cohort parity. Per-control risk sets
  # may be smaller after outcome-specific landmark exclusions, so this fixed
  # reference count is reported even when no NCO concepts are discovered.
  n_aligned_subjects <- NA_integer_
  if (identical(method, "dag_adjusted")) {
    if (!is.null(stratum_assignments) || !is.null(stratified_population)) {
      .nco_abort(
        "stratum_assignments and stratified_population must both be NULL when method == 'dag_adjusted'; method-specific stratum inputs cannot be mixed."
      )
    }
    resolved_map <- .nco_resolve_dag_covariate_map(
      study[["covariate_map"]]
    )
    resolved_map$primary_snapshot <- .nco_snapshot_dag_covariates(
      covariate_source = study[["cohort_method_data"]]$covariates,
      cohorts = primary_cohorts,
      planned_ids = resolved_map$planned_ids,
      subject_ids = canonical$person_id,
      label = "Primary DAG covariates"
    )
    n_aligned_subjects <- as.integer(nrow(canonical))
  } else {
    resolved_ps <- .nco_resolve_stratum_lookup(
      study = study,
      stratum_assignments = stratum_assignments,
      stratified_population = stratified_population
    )
    stratum_lookup <- resolved_ps$lookup
    stratum_source <- resolved_ps$source
    n_aligned_subjects <- as.integer(nrow(stratum_lookup))
  }

  cleanup_state <- new.env(parent = emptyenv())
  cleanup_state$table_owned <- FALSE
  cleanup_state$table_name <- NA_character_
  cleanup_state$table_dropped <- FALSE
  on.exit(
    {
      if (isTRUE(cleanup_state$table_owned) &&
          !isTRUE(cleanup_state$table_dropped)) {
        # Error/exit cleanup must never mask a prior error; suppress helper
        # warnings/errors here because this path only runs while unwinding.
        tryCatch(
          suppressWarnings(
            .nco_drop_ephemeral_table(
              connection_details = connection_details,
              results_schema = results_schema,
              table_name = cleanup_state$table_name
            )
          ),
          error = function(error) NULL
        )
      }
    },
    add = TRUE
  )

  nco_concepts <- .nco_with_short_connection(
    connection_details = connection_details,
    context = "negative-control discovery",
    callback = function(connection) {
      discover_negative_control_concepts(
        connection = connection,
        min_controls = 0L,
        cdm_schema = cdm_schema
      )
    }
  )
  nco_concepts <- .nco_validate_concepts(
    nco_concepts, allow_empty = TRUE
  )
  if (nrow(nco_concepts) == 0L) {
    empty_estimates <- .nco_empty_nco_estimates()
    skip_reason_counts <- .nco_skip_reason_counts(empty_estimates)
    return(.nco_build_insufficient_result(
      nco_estimates = empty_estimates,
      method = method,
      follow_up_mode = follow_up_mode,
      risk_window_start = risk_window_start,
      min_estimable = min_estimable,
      primary = primary,
      skip_reason_counts = skip_reason_counts,
      staged_table_name = NA_character_,
      stratum_input_source = stratum_source,
      n_aligned_subjects = n_aligned_subjects
    ))
  }

  staged_info <- .nco_with_short_connection(
    connection_details = connection_details,
    context = "negative-control staging",
    callback = function(connection) {
      staged_table <- .nco_allocate_ephemeral_table_name(
        connection = connection,
        results_schema = results_schema
      )
      staged_table <- .nco_validate_sql_identifier(
        staged_table, "ephemeral NCO staging table name"
      )
      staged_rows <- stage_negative_control_outcomes(
        connection = connection,
        nco_concepts = nco_concepts,
        results_schema = results_schema,
        table_name = staged_table,
        cdm_schema = cdm_schema
      )
      cleanup_state$table_owned <- TRUE
      cleanup_state$table_name <- staged_table
      list(table_name = staged_table, staged_rows = staged_rows)
    }
  )
  staged_table <- staged_info$table_name
  staged_rows <- staged_info$staged_rows
  if (!is.numeric(staged_rows) || length(staged_rows) != 1L ||
      is.na(staged_rows) || !is.finite(staged_rows) ||
      staged_rows < 0 || staged_rows != floor(staged_rows)) {
    .nco_abort(
      "stage_negative_control_outcomes returned invalid staged row count %s.",
      .nco_format_value(staged_rows)
    )
  }

  nco_cmd <- tryCatch(
    {
      covariate_settings <- if (identical(method, "ps_stratified")) {
        FeatureExtraction::createCovariateSettings(
          useDemographicsAge = TRUE
        )
      } else {
        study[["dag_covariate_settings"]]
      }
      get_args <- CohortMethod::createGetDbCohortMethodDataArgs(
        removeDuplicateSubjects = "keep all",
        firstExposureOnly = FALSE,
        washoutPeriod = 0L,
        restrictToCommonPeriod = FALSE,
        maxCohortSize = 0L,
        studyStartDate = "",
        studyEndDate = "",
        covariateSettings = covariate_settings
      )
      CohortMethod::getDbCohortMethodData(
        connectionDetails = connection_details,
        cdmDatabaseSchema = cdm_schema,
        tempEmulationSchema = NULL,
        targetId = validated_study$target_id,
        comparatorId = validated_study$comparator_id,
        outcomeIds = as.integer(nco_concepts$outcome_id),
        exposureDatabaseSchema = results_schema,
        exposureTable = validated_study$cohort_table,
        outcomeDatabaseSchema = results_schema,
        outcomeTable = staged_table,
        getDbCohortMethodDataArgs = get_args
      )
    },
    error = function(error) error
  )
  if (inherits(nco_cmd, "error")) {
    .nco_abort(
      "Failed to extract negative-control CohortMethodData: %s",
      conditionMessage(nco_cmd)
    )
  }
  nco_cmd_valid <- inherits(nco_cmd, "CohortMethodData")
  if (nco_cmd_valid) {
    nco_cmd_valid <- tryCatch(
      isTRUE(Andromeda::isValidAndromeda(nco_cmd)),
      error = function(error) FALSE
    )
  }
  if (!nco_cmd_valid) {
    if (inherits(nco_cmd, "CohortMethodData")) {
      tryCatch(Andromeda::close(nco_cmd), error = function(error) NULL)
    }
    .nco_abort(
      "CohortMethod::getDbCohortMethodData returned an invalid or closed CohortMethodData handle for negative controls."
    )
  }
  on.exit(
    Andromeda::close(nco_cmd),
    add = TRUE,
    after = FALSE
  )

  drop_warnings <- character(0)
  drop_outcome <- tryCatch(
    withCallingHandlers(
      .nco_drop_ephemeral_table(
        connection_details = connection_details,
        results_schema = results_schema,
        table_name = staged_table
      ),
      warning = function(w) {
        drop_warnings <<- c(
          drop_warnings, conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )
  warning_suffix <- if (length(drop_warnings) > 0L) {
    sprintf("; warning(s): %s", paste(drop_warnings, collapse = "; "))
  } else {
    ""
  }
  if (inherits(drop_outcome, "error")) {
    .nco_abort(
      "Failed to drop ephemeral negative-control staging table %s.%s after extraction: %s%s",
      results_schema, staged_table,
      conditionMessage(drop_outcome), warning_suffix
    )
  }
  if (!isTRUE(drop_outcome) || length(drop_warnings) > 0L) {
    .nco_abort(
      "Failed to drop ephemeral negative-control staging table %s.%s after extraction: cleanup helper returned %s%s",
      results_schema, staged_table,
      .nco_format_value(drop_outcome), warning_suffix
    )
  }
  cleanup_state$table_dropped <- TRUE

  nco_cohorts <- .nco_collect_cohorts(
    nco_cmd, "NCO CohortMethodData"
  )
  .nco_verify_extraction_cohorts(nco_cohorts, canonical)
  nco_outcomes <- NULL
  if (identical(method, "dag_adjusted")) {
    .nco_verify_dag_covariate_parity(
      nco_cmd = nco_cmd,
      nco_cohorts = nco_cohorts,
      study = study,
      resolved_map = resolved_map
    )
  } else {
    .nco_verify_stratum_lookup_against_cohorts(
      stratum_lookup, nco_cohorts
    )
    nco_outcomes <- .nco_collect_outcomes(nco_cmd, nco_cohorts)
  }

  rows <- vector("list", nrow(nco_concepts))
  for (index in seq_len(nrow(nco_concepts))) {
    outcome_row <- nco_concepts[index, , drop = FALSE]
    outcome_id <- as.integer(outcome_row$outcome_id[[1L]])
    population_args <- CohortMethod::createCreateStudyPopulationArgs(
      removeSubjectsWithPriorOutcome = risk_window_start > 1L,
      priorOutcomeLookback = 0L,
      riskWindowStart = risk_window_start,
      startAnchor = "cohort start",
      riskWindowEnd = 0L,
      endAnchor = "cohort end",
      minDaysAtRisk = 1L,
      maxDaysAtRisk = 99999L,
      censorAtNewRiskWindow = FALSE
    )
    nco_pop <- tryCatch(
      CohortMethod::createStudyPopulation(
        cohortMethodData = nco_cmd,
        outcomeId = outcome_id,
        createStudyPopulationArgs = population_args
      ),
      error = function(error) error
    )
    if (inherits(nco_pop, "error")) {
      .nco_abort(
        "Failed to create negative-control study population for outcome_id %s (%s): %s",
        outcome_id,
        as.character(outcome_row$concept_name[[1L]]),
        conditionMessage(nco_pop)
      )
    }
    if (!is.data.frame(nco_pop)) {
      .nco_abort(
        "CohortMethod::createStudyPopulation returned a non-data.frame population for outcome_id %s.",
        outcome_id
      )
    }
    if (identical(method, "ps_stratified")) {
      aligned_pop <- .nco_align_ps_population(
        nco_pop = nco_pop,
        nco_cohorts = nco_cohorts,
        nco_outcomes = nco_outcomes,
        stratum_lookup = stratum_lookup,
        study = study,
        outcome_id = outcome_id
      )
      rows[[index]] <- .nco_fit_ps_stratified_control(
        nco_pop = aligned_pop,
        outcome_row = outcome_row,
        record_coefficients = record_coefficients
      )
    } else {
      .nco_verify_dag_population(
        nco_pop = nco_pop,
        nco_cohorts = nco_cohorts,
        canonical = canonical,
        outcome_id = outcome_id
      )
      rows[[index]] <- .nco_fit_dag_adjusted_control(
        nco_pop = nco_pop,
        nco_cmd = nco_cmd,
        resolved_map = resolved_map,
        outcome_row = outcome_row,
        record_coefficients = record_coefficients
      )
    }
  }
  nco_estimates <- do.call(rbind, rows)
  rownames(nco_estimates) <- NULL
  nco_estimates <- nco_estimates[
    order(nco_estimates$outcome_id),
    ,
    drop = FALSE
  ]
  rownames(nco_estimates) <- NULL

  ok <- nco_estimates[nco_estimates$status == "OK", , drop = FALSE]
  skip_reason_counts <- .nco_skip_reason_counts(nco_estimates)
  n_total <- as.integer(nrow(nco_estimates))
  n_estimable <- as.integer(nrow(ok))
  n_skipped <- as.integer(sum(nco_estimates$status == "SKIPPED"))
  if (n_estimable < min_estimable) {
    return(.nco_build_insufficient_result(
      nco_estimates = nco_estimates,
      method = method,
      follow_up_mode = follow_up_mode,
      risk_window_start = risk_window_start,
      min_estimable = min_estimable,
      primary = primary,
      skip_reason_counts = skip_reason_counts,
      staged_table_name = staged_table,
      stratum_input_source = stratum_source,
      n_aligned_subjects = n_aligned_subjects
    ))
  }

  if (!all(is.finite(ok$log_hr)) ||
      !all(is.finite(ok$se_log_hr)) ||
      any(ok$se_log_hr <= 0) ||
      any(abs(ok$log_hr) > log(100))) {
    .nco_abort(
      "Calibration audit inconsistency: all status 'OK' controls must have finite log_hr, finite positive se_log_hr, and |log_hr| <= log(100) before EmpiricalCalibration::fitNull()."
    )
  }
  fit_null_warnings <- character(0)
  null <- tryCatch(
    withCallingHandlers(
      EmpiricalCalibration::fitNull(
        logRr = ok$log_hr,
        seLogRr = ok$se_log_hr
      ),
      warning = function(w) {
        fit_null_warnings <<- c(
          fit_null_warnings, conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )
  if (inherits(null, "error") ||
      !inherits(null, "null") || !is.numeric(null) ||
      !all(c("mean", "sd") %in% names(null))) {
    detail <- if (inherits(null, "error")) {
      conditionMessage(null)
    } else {
      "unexpected return shape"
    }
    if (inherits(null, "error")) {
      .nco_abort(
        "EmpiricalCalibration::fitNull failed: %s", detail
      )
    }
    .nco_abort(
      "EmpiricalCalibration::fitNull returned an invalid null object: %s.",
      detail
    )
  }
  if (length(fit_null_warnings) > 0L) {
    .nco_abort(
      "EmpiricalCalibration::fitNull emitted warning(s) that may indicate silent control exclusion; refusing to proceed with inconsistent estimable counts: %s.",
      paste(fit_null_warnings, collapse = "; ")
    )
  }
  null_mean <- as.double(unname(null[["mean"]][[1L]]))
  null_sd <- as.double(unname(null[["sd"]][[1L]]))
  if (!is.finite(null_mean) || !is.finite(null_sd) ||
      null_sd < 0) {
    .nco_abort(
      "EmpiricalCalibration::fitNull returned non-finite or invalid null parameters (mean %s, sd %s).",
      .nco_format_value(null_mean), .nco_format_value(null_sd)
    )
  }
  if (!is.null(record_coefficients)) {
    record_coefficients(
      model = paste0(method, "_calibration"),
      outcome = "",
      coefficients = c(mean = null_mean, sd = null_sd)
    )
  }

  error_model <- tryCatch(
    EmpiricalCalibration::convertNullToErrorModel(null),
    error = function(error) error
  )
  if (inherits(error_model, "error")) {
    .nco_abort(
      "EmpiricalCalibration::convertNullToErrorModel failed: %s",
      conditionMessage(error_model)
    )
  }
  if (!inherits(error_model, "systematicErrorModel") ||
      !is.numeric(error_model) ||
      !all(is.finite(as.double(error_model)))) {
    .nco_abort(
      "EmpiricalCalibration::convertNullToErrorModel returned an invalid or non-finite systematicErrorModel."
    )
  }

  cal_ci <- tryCatch(
    EmpiricalCalibration::calibrateConfidenceInterval(
      logRr = primary$log_hr,
      seLogRr = primary$se_log_hr,
      model = error_model,
      ciWidth = 0.95
    ),
    error = function(error) error
  )
  if (inherits(cal_ci, "error")) {
    .nco_abort(
      "EmpiricalCalibration::calibrateConfidenceInterval failed: %s",
      conditionMessage(cal_ci)
    )
  }
  required_cal_ci <- c(
    "logRr", "logLb95Rr", "logUb95Rr", "seLogRr"
  )
  if (!is.data.frame(cal_ci) || nrow(cal_ci) != 1L ||
      !all(required_cal_ci %in% names(cal_ci))) {
    .nco_abort(
      "EmpiricalCalibration::calibrateConfidenceInterval returned an invalid result shape."
    )
  }
  cal_values <- list()
  for (field in required_cal_ci) {
    column <- cal_ci[[field]]
    value <- column[[1L]]
    if (!is.numeric(column) || length(column) != 1L ||
        is.na(value) || !is.finite(value)) {
      .nco_abort(
        "EmpiricalCalibration::calibrateConfidenceInterval returned non-finite %s for the primary estimate.",
        field
      )
    }
    cal_values[[field]] <- as.double(unname(value))
  }
  if (!(cal_values$logLb95Rr < cal_values$logUb95Rr)) {
    .nco_abort(
      "EmpiricalCalibration::calibrateConfidenceInterval returned unordered log-scale 95%% CI bounds [%s, %s].",
      .nco_format_value(cal_values$logLb95Rr),
      .nco_format_value(cal_values$logUb95Rr)
    )
  }
  if (cal_values$seLogRr <= 0) {
    .nco_abort(
      "EmpiricalCalibration::calibrateConfidenceInterval returned non-positive calibrated seLogRr %s.",
      .nco_format_value(cal_values$seLogRr)
    )
  }
  calibrated_hr <- exp(cal_values$logRr)
  calibrated_ci_lower <- exp(cal_values$logLb95Rr)
  calibrated_ci_upper <- exp(cal_values$logUb95Rr)
  calibrated_hr_values <- c(
    calibrated_hr, calibrated_ci_lower, calibrated_ci_upper
  )
  if (any(!is.finite(calibrated_hr_values)) ||
      any(calibrated_hr_values <= 0)) {
    .nco_abort(
      "EmpiricalCalibration::calibrateConfidenceInterval produced non-finite or non-positive exponentiated calibrated HR/CI."
    )
  }

  calibrate_p_value <- tryCatch(
    EmpiricalCalibration::calibrateP(
      null = null,
      logRr = primary$log_hr,
      seLogRr = primary$se_log_hr,
      twoSided = TRUE
    ),
    error = function(error) error
  )
  if (inherits(calibrate_p_value, "error")) {
    .nco_abort(
      "EmpiricalCalibration::calibrateP failed: %s",
      conditionMessage(calibrate_p_value)
    )
  }
  if (!is.numeric(calibrate_p_value) ||
      length(calibrate_p_value) != 1L ||
      is.na(calibrate_p_value[[1L]]) ||
      !is.finite(calibrate_p_value[[1L]]) ||
      calibrate_p_value[[1L]] < 0 ||
      calibrate_p_value[[1L]] > 1) {
    .nco_abort(
      "EmpiricalCalibration::calibrateP returned an invalid p-value %s.",
      .nco_format_value(calibrate_p_value)
    )
  }
  calibrated_p <- as.double(unname(calibrate_p_value[[1L]]))

  calibrated <- .nco_build_calibrated_row(
    method = method,
    status = "OK",
    status_reason = NA_character_,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    n_nco_total = n_total,
    n_nco_estimable = n_estimable,
    n_nco_skipped = n_skipped,
    min_estimable = min_estimable,
    primary = primary,
    null_mean = null_mean,
    null_sd = null_sd,
    calibrated_values = list(
      hr = calibrated_hr,
      ci_lower = calibrated_ci_lower,
      ci_upper = calibrated_ci_upper,
      log_hr = cal_values$logRr,
      se_log_hr = cal_values$seLogRr,
      p = calibrated_p
    )
  )
  diagnostics <- .nco_build_diagnostics(
    method = method,
    status = "OK",
    reason = NA_character_,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    n_nco_total = n_total,
    n_nco_estimable = n_estimable,
    n_nco_skipped = n_skipped,
    min_estimable = min_estimable,
    skip_reason_counts = skip_reason_counts,
    staged_table_name = staged_table,
    stratum_input_source = stratum_source,
    n_aligned_subjects = n_aligned_subjects
  )
  list(
    nco_estimates = nco_estimates,
    null = null,
    error_model = error_model,
    calibrated = calibrated,
    calibration_diagnostics = diagnostics
  )
}
# Discover synthetic negative-control outcome concepts and stage their
# condition occurrences in the private DuckDB copy. Ephemeral staging table
# allocation and cleanup keep repeated calibration calls collision-free.
#
# Sourcing this file has no execution side effects. `.nco_abort()` is supplied
# by the main Stage 6 module.

.nco_storage_format_value <- function(value) {
  if (length(value) == 0L) {
    return("NA")
  }
  if (length(value) > 1L) {
    rendered <- vapply(
      X = value,
      FUN = function(element) .nco_storage_format_value(element),
      FUN.VALUE = character(1)
    )
    return(paste(x = rendered, collapse = ", "))
  }
  if (is.numeric(value) && is.nan(value)) {
    return("NaN")
  }
  if (is.na(value)) {
    return("NA")
  }
  if (inherits(value, "Date")) {
    return(format(x = value, format = "%Y-%m-%d"))
  }
  if (is.numeric(value)) {
    return(format(
      x = value,
      trim = TRUE,
      scientific = FALSE
    ))
  }
  as.character(value)
}

.nco_storage_validate_sql_identifier <- function(name, label) {
  valid <- is.character(name) &&
    length(name) == 1L &&
    !is.na(name) &&
    grepl(
      pattern = "^[A-Za-z_][A-Za-z0-9_]*\\z",
      x = name,
      perl = TRUE
    )
  if (!valid) {
    .nco_abort(
      "%s must be a simple SQL identifier; observed '%s'.",
      label,
      .nco_storage_format_value(name)
    )
  }
  unname(name)
}

.nco_storage_validate_ephemeral_table_name <- function(
    name, label = "table_name") {
  valid <- is.character(name) &&
    length(name) == 1L &&
    !is.na(name) &&
    grepl(
      pattern = "^dag_nco_outcomes_[0-9a-f]{12}\\z",
      x = name,
      perl = TRUE
    )
  if (!valid) {
    .nco_abort(
      paste0(
        "%s must exactly match an owned ephemeral NCO staging table name ",
        "('^dag_nco_outcomes_[0-9a-f]{12}$'); observed '%s'."
      ),
      label,
      .nco_storage_format_value(name)
    )
  }
  unname(name)
}

.nco_storage_validate_connection <- function(connection, context) {
  connection_valid <- tryCatch(
    expr = isTRUE(DBI::dbIsValid(connection)),
    error = function(error) FALSE
  )
  if (!connection_valid) {
    .nco_abort(
      "%s requires an open valid DuckDB connection.",
      context
    )
  }
  invisible(TRUE)
}

.nco_storage_validate_min_controls <- function(min_controls) {
  valid <- is.numeric(min_controls) &&
    length(min_controls) == 1L &&
    !is.na(min_controls) &&
    is.finite(min_controls) &&
    min_controls == floor(min_controls) &&
    min_controls >= 0 &&
    min_controls <= .Machine$integer.max
  if (!valid) {
    .nco_abort(
      paste0(
        "Invalid min_controls %s: min_controls must be a single finite ",
        "nonnegative whole number (>= 0)."
      ),
      .nco_storage_format_value(min_controls)
    )
  }
  as.integer(unname(min_controls))
}

.nco_storage_random_hex <- function(n_chars) {
  valid_length <- is.numeric(n_chars) &&
    length(n_chars) == 1L &&
    !is.na(n_chars) &&
    is.finite(n_chars) &&
    n_chars == floor(n_chars) &&
    n_chars >= 1 &&
    n_chars <= 1024
  if (!valid_length) {
    .nco_abort(
      paste0(
        "random hex length must be a single positive whole number; ",
        "observed %s."
      ),
      .nco_storage_format_value(n_chars)
    )
  }
  n_chars <- as.integer(n_chars)
  temp_token <- tryCatch(
    expr = basename(
      tempfile(
        pattern = "",
        tmpdir = "",
        fileext = ""
      )
    ),
    error = function(error) error
  )
  if (inherits(temp_token, "error") ||
      !is.character(temp_token) ||
      length(temp_token) != 1L ||
      is.na(temp_token) ||
      !nzchar(temp_token)) {
    detail <- if (inherits(temp_token, "error")) {
      conditionMessage(temp_token)
    } else {
      "empty tempfile token"
    }
    .nco_abort(
      paste0(
        "Could not generate candidate hex suffix for ephemeral NCO ",
        "table: %s"
      ),
      detail
    )
  }
  timestamp <- tryCatch(
    expr = format(
      x = Sys.time(),
      format = "%Y%m%d%H%M%OS6",
      tz = "UTC"
    ),
    error = function(error) ""
  )
  entropy <- paste(
    temp_token,
    Sys.getpid(),
    timestamp,
    sep = "|"
  )
  entropy_bytes <- as.integer(charToRaw(entropy))
  modulus <- 16777216
  multipliers <- c(257, 65599, 1000003, 16777619)
  n_chunks <- as.integer(ceiling(n_chars / 6))
  parts <- character(n_chunks)
  for (chunk_index in seq_len(n_chunks)) {
    multiplier <- multipliers[[
      (chunk_index - 1L) %% length(multipliers) + 1L
    ]]
    hash_value <- (chunk_index * 1315423911) %% modulus
    for (byte in entropy_bytes) {
      hash_value <- (hash_value * multiplier + byte) %% modulus
    }
    hash_value <- (hash_value * multiplier + chunk_index) %% modulus
    parts[[chunk_index]] <- sprintf(
      "%06x",
      as.integer(hash_value)
    )
  }
  substr(
    x = paste(x = parts, collapse = ""),
    start = 1L,
    stop = n_chars
  )
}

.nco_storage_query <- function(connection, sql, context) {
  result <- tryCatch(
    expr = DBI::dbGetQuery(
      conn = connection,
      statement = sql
    ),
    error = function(error) error
  )
  if (inherits(result, "error")) {
    .nco_abort(
      "Failed to %s: %s",
      context,
      conditionMessage(result)
    )
  }
  if (!is.data.frame(result)) {
    .nco_abort(
      "Failed to %s: query did not return a data.frame.",
      context
    )
  }
  result
}

.nco_storage_schema_exists <- function(connection, schema) {
  result <- .nco_storage_query(
    connection = connection,
    sql = paste0(
      "SELECT schema_name ",
      "FROM information_schema.schemata ",
      "WHERE lower(schema_name) = lower('",
      schema,
      "') ",
      "LIMIT 1"
    ),
    context = sprintf(
      "check whether schema %s exists",
      schema
    )
  )
  nrow(result) > 0L
}

.nco_storage_table_exists <- function(connection, schema, table) {
  result <- .nco_storage_query(
    connection = connection,
    sql = paste0(
      "SELECT table_name ",
      "FROM information_schema.tables ",
      "WHERE lower(table_schema) = lower('",
      schema,
      "') ",
      "AND lower(table_name) = lower('",
      table,
      "') ",
      "LIMIT 1"
    ),
    context = sprintf(
      "check whether %s.%s exists",
      schema,
      table
    )
  )
  nrow(result) > 0L
}

.nco_storage_require_table_columns <- function(
    connection, schema, table, required_columns) {
  if (!.nco_storage_table_exists(
    connection = connection,
    schema = schema,
    table = table
  )) {
    .nco_abort(
      "Required table %s.%s is missing (does not exist).",
      schema,
      table
    )
  }
  column_result <- .nco_storage_query(
    connection = connection,
    sql = paste0(
      "SELECT DISTINCT lower(column_name) AS column_name ",
      "FROM information_schema.columns ",
      "WHERE lower(table_schema) = lower('",
      schema,
      "') ",
      "AND lower(table_name) = lower('",
      table,
      "')"
    ),
    context = sprintf(
      "check required columns for %s.%s",
      schema,
      table
    )
  )
  found_columns <- as.character(column_result[["column_name"]])
  missing_columns <- setdiff(required_columns, found_columns)
  if (length(missing_columns) > 0L) {
    .nco_abort(
      "Required column(s) missing from %s.%s: %s.",
      schema,
      table,
      paste(x = missing_columns, collapse = ", ")
    )
  }
  invisible(TRUE)
}

.nco_storage_require_column_types <- function(
    connection, schema, table, integer_columns = character(0),
    date_columns = character(0)) {
  column_result <- .nco_storage_query(
    connection = connection,
    sql = paste0(
      "SELECT lower(column_name) AS column_name, ",
      "upper(data_type) AS data_type ",
      "FROM information_schema.columns ",
      "WHERE lower(table_schema) = lower('",
      schema,
      "') ",
      "AND lower(table_name) = lower('",
      table,
      "')"
    ),
    context = sprintf(
      "check SQL column types for %s.%s",
      schema,
      table
    )
  )
  if (!all(c("column_name", "data_type") %in% names(column_result))) {
    .nco_abort(
      paste0(
        "Could not inspect SQL column types for %s.%s: ",
        "metadata query returned an unexpected result."
      ),
      schema,
      table
    )
  }
  integer_types <- c(
    "TINYINT", "SMALLINT", "INTEGER", "BIGINT", "HUGEINT",
    "UTINYINT", "USMALLINT", "UINTEGER", "UBIGINT", "UHUGEINT"
  )
  expected_columns <- c(
    stats::setNames(
      rep(x = "integer", times = length(integer_columns)),
      integer_columns
    ),
    stats::setNames(
      rep(x = "date", times = length(date_columns)),
      date_columns
    )
  )
  for (column_name in names(expected_columns)) {
    found_types <- unique(as.character(
      column_result[["data_type"]][
        column_result[["column_name"]] == tolower(column_name)
      ]
    ))
    found_types <- found_types[!is.na(found_types)]
    expected_type <- expected_columns[[column_name]]
    type_ok <- if (identical(expected_type, "integer")) {
      length(found_types) == 1L && found_types %in% integer_types
    } else {
      length(found_types) == 1L && identical(found_types, "DATE")
    }
    if (!isTRUE(type_ok)) {
      found_label <- if (length(found_types) == 0L) {
        "<missing>"
      } else {
        paste(x = found_types, collapse = ", ")
      }
      expected_label <- if (identical(expected_type, "integer")) {
        "an integral SQL type"
      } else {
        "DATE SQL type"
      }
      .nco_abort(
        "%s.%s %s must have %s; found %s.",
        schema,
        table,
        column_name,
        expected_label,
        found_label
      )
    }
  }
  invisible(TRUE)
}

.nco_storage_validate_stage_count <- function(count_result, target_ref) {
  if (!is.data.frame(count_result) ||
      nrow(count_result) != 1L ||
      !"n_rows" %in% names(count_result)) {
    .nco_abort(
      paste0(
        "Could not count staged rows in %s: ",
        "query returned an unexpected result."
      ),
      target_ref
    )
  }
  count_value <- count_result[["n_rows"]][[1L]]
  valid_count <- is.numeric(count_value) &&
    length(count_value) == 1L &&
    !is.na(count_value) &&
    is.finite(count_value) &&
    count_value == floor(count_value) &&
    count_value >= 0 &&
    count_value <= .Machine$integer.max
  if (!valid_count) {
    .nco_abort(
      "Could not report staged row count for %s: invalid count %s.",
      target_ref,
      .nco_storage_format_value(count_value)
    )
  }
  as.integer(count_value)
}

.nco_storage_assign_outcome_ids <- function(n_concepts, cdm_schema) {
  valid_count <- is.numeric(n_concepts) &&
    length(n_concepts) == 1L &&
    !is.na(n_concepts) &&
    is.finite(n_concepts) &&
    n_concepts == floor(n_concepts) &&
    n_concepts >= 0
  if (!valid_count) {
    .nco_abort(
      "Invalid negative-control count for %s.concept: %s.",
      cdm_schema,
      .nco_storage_format_value(n_concepts)
    )
  }
  if (n_concepts == 0) {
    return(integer(0L))
  }
  max_controls <- .Machine$integer.max - 1000L
  if (n_concepts > max_controls) {
    .nco_abort(
      paste0(
        "Cannot assign outcome_id values in %s.concept: found %s ",
        "negative controls, exceeding the maximum supported %d."
      ),
      cdm_schema,
      .nco_storage_format_value(n_concepts),
      max_controls
    )
  }
  1000L + seq_len(as.integer(n_concepts))
}

.nco_storage_validate_id_values <- function(
    values, label, allow_empty = FALSE, exclude_values = integer(0)) {
  if (length(values) == 0L) {
    if (isTRUE(allow_empty)) {
      return(integer(0L))
    }
    .nco_abort(
      "%s must contain at least one value.",
      label
    )
  }
  if (!is.numeric(values)) {
    .nco_abort(
      paste0(
        "%s must contain numeric finite positive whole-number ",
        "identifiers; observed %s."
      ),
      label,
      .nco_storage_format_value(values)
    )
  }
  invalid_mask <- is.na(values) |
    !is.finite(values) |
    values != floor(values) |
    values < 1 |
    values > .Machine$integer.max
  if (any(invalid_mask)) {
    .nco_abort(
      paste0(
        "%s must contain only finite positive whole-number identifiers ",
        "within integer range; invalid value(s): %s."
      ),
      label,
      .nco_storage_format_value(values[invalid_mask])
    )
  }
  integer_values <- as.integer(values)
  duplicated_mask <- duplicated(integer_values) |
    duplicated(
      x = integer_values,
      fromLast = TRUE
    )
  if (any(duplicated_mask)) {
    duplicate_values <- unique(integer_values[duplicated_mask])
    .nco_abort(
      "%s contains duplicate identifier value(s): %s.",
      label,
      paste(x = as.character(duplicate_values), collapse = ", ")
    )
  }
  if (length(exclude_values) > 0L &&
      any(integer_values %in% exclude_values)) {
    collisions <- unique(integer_values[integer_values %in% exclude_values])
    .nco_abort(
      paste0(
        "%s collides with reserved exposure/outcome identifier(s) %s ",
        "(reserved IDs: %s)."
      ),
      label,
      paste(x = as.character(collisions), collapse = ", "),
      paste(
        x = as.character(sort(unique(exclude_values))),
        collapse = ", "
      )
    )
  }
  integer_values
}

.nco_storage_validate_concepts <- function(
    nco_concepts, allow_empty = FALSE, label = "nco_concepts") {
  if (!is.data.frame(nco_concepts)) {
    .nco_abort(
      "%s must be a data.frame.",
      label
    )
  }
  required_columns <- c("outcome_id", "concept_id", "concept_name")
  missing_columns <- setdiff(required_columns, names(nco_concepts))
  if (length(missing_columns) > 0L) {
    .nco_abort(
      "%s is missing required column(s): %s.",
      label,
      paste(x = missing_columns, collapse = ", ")
    )
  }
  if (nrow(nco_concepts) == 0L && !isTRUE(allow_empty)) {
    .nco_abort(
      "%s must contain at least one row.",
      label
    )
  }
  outcome_ids <- .nco_storage_validate_id_values(
    values = nco_concepts[["outcome_id"]],
    label = paste0(label, "$outcome_id"),
    allow_empty = allow_empty,
    exclude_values = c(1L, 2L, 3L)
  )
  concept_ids <- .nco_storage_validate_id_values(
    values = nco_concepts[["concept_id"]],
    label = paste0(label, "$concept_id"),
    allow_empty = allow_empty
  )
  concept_names <- nco_concepts[["concept_name"]]
  invalid_names <- if (is.character(concept_names)) {
    is.na(concept_names) | !nzchar(trimws(concept_names))
  } else {
    rep(x = TRUE, times = length(concept_names))
  }
  if (!is.character(concept_names) ||
      length(concept_names) != nrow(nco_concepts) ||
      any(invalid_names)) {
    invalid_rows <- which(invalid_names)
    detail <- if (length(invalid_rows) > 0L) {
      paste0(
        "invalid row(s): ",
        paste(x = as.character(invalid_rows), collapse = ", ")
      )
    } else {
      "invalid column type or length"
    }
    .nco_abort(
      paste0(
        "%s$concept_name must contain nonmissing nonblank character ",
        "values (%s)."
      ),
      label,
      detail
    )
  }
  result <- data.frame(
    outcome_id = outcome_ids,
    concept_id = concept_ids,
    concept_name = as.character(concept_names),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

discover_negative_control_concepts <- function(
    connection, min_controls = 5L, cdm_schema = "main") {
  .nco_storage_validate_connection(
    connection = connection,
    context = "discover_negative_control_concepts()"
  )
  min_controls <- .nco_storage_validate_min_controls(min_controls)
  cdm_schema <- .nco_storage_validate_sql_identifier(
    name = cdm_schema,
    label = "cdm_schema"
  )
  .nco_storage_require_table_columns(
    connection = connection,
    schema = cdm_schema,
    table = "concept",
    required_columns = c("concept_id", "concept_name", "domain_id")
  )
  concepts <- .nco_storage_query(
    connection = connection,
    sql = paste0(
      "SELECT concept_id, concept_name ",
      "FROM ",
      cdm_schema,
      ".concept ",
      "WHERE concept_name LIKE 'Synthetic control:%' ",
      "AND domain_id = 'Condition' ",
      "ORDER BY concept_id, concept_name"
    ),
    context = sprintf(
      "query synthetic negative-control concepts from %s.concept",
      cdm_schema
    )
  )
  if (!all(c("concept_id", "concept_name") %in% names(concepts))) {
    .nco_abort(
      paste0(
        "Query of %s.concept did not return concept_id and ",
        "concept_name columns."
      ),
      cdm_schema
    )
  }
  concept_ids <- .nco_storage_validate_id_values(
    values = concepts[["concept_id"]],
    label = sprintf("%s.concept concept_id", cdm_schema),
    allow_empty = TRUE
  )
  concept_names <- concepts[["concept_name"]]
  invalid_names <- if (is.character(concept_names)) {
    is.na(concept_names) | !nzchar(trimws(concept_names))
  } else {
    rep(x = TRUE, times = length(concept_names))
  }
  if (!is.character(concept_names) ||
      length(concept_names) != length(concept_ids) ||
      any(invalid_names)) {
    bad_rows <- which(invalid_names)
    detail <- if (length(bad_rows) > 0L &&
        length(concept_ids) >= max(bad_rows)) {
      paste0(
        "concept_id(s): ",
        paste(
          x = as.character(concept_ids[bad_rows]),
          collapse = ", "
        )
      )
    } else {
      "invalid concept_name column type or length"
    }
    .nco_abort(
      paste0(
        "Corrupt %s.concept synthetic negative-control rows: ",
        "concept_name must be nonmissing nonblank character (%s)."
      ),
      cdm_schema,
      detail
    )
  }
  if (length(concept_ids) < min_controls) {
    .nco_abort(
      paste0(
        "Insufficient synthetic negative-control concepts in %s.concept: ",
        "found %d, required at least %d."
      ),
      cdm_schema,
      length(concept_ids),
      min_controls
    )
  }
  n_concepts <- length(concept_ids)
  order_index <- order(concept_ids)
  concept_ids <- concept_ids[order_index]
  concept_names <- as.character(concept_names[order_index])
  outcome_ids <- .nco_storage_assign_outcome_ids(
    n_concepts = n_concepts,
    cdm_schema = cdm_schema
  )
  result <- data.frame(
    outcome_id = as.integer(outcome_ids),
    concept_id = as.integer(concept_ids),
    concept_name = concept_names,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

stage_negative_control_outcomes <- function(
    connection, nco_concepts, results_schema = "results",
    table_name = "dag_nco_outcomes", cdm_schema = "main") {
  .nco_storage_validate_connection(
    connection = connection,
    context = "stage_negative_control_outcomes()"
  )
  results_schema <- .nco_storage_validate_sql_identifier(
    name = results_schema,
    label = "results_schema"
  )
  table_name <- .nco_storage_validate_sql_identifier(
    name = table_name,
    label = "table_name"
  )
  cdm_schema <- .nco_storage_validate_sql_identifier(
    name = cdm_schema,
    label = "cdm_schema"
  )
  concepts <- .nco_storage_validate_concepts(
    nco_concepts = nco_concepts,
    allow_empty = FALSE
  )
  if (!.nco_storage_schema_exists(
    connection = connection,
    schema = results_schema
  )) {
    .nco_abort(
      paste0(
        "Target results schema '%s' does not exist in ",
        "information_schema.schemata."
      ),
      results_schema
    )
  }
  .nco_storage_require_table_columns(
    connection = connection,
    schema = cdm_schema,
    table = "condition_occurrence",
    required_columns = c(
      "person_id",
      "condition_concept_id",
      "condition_start_date"
    )
  )
  .nco_storage_require_column_types(
    connection = connection,
    schema = cdm_schema,
    table = "condition_occurrence",
    integer_columns = c("person_id", "condition_concept_id"),
    date_columns = "condition_start_date"
  )
  if (.nco_storage_table_exists(
    connection = connection,
    schema = results_schema,
    table = table_name
  )) {
    .nco_abort(
      paste0(
        "Cannot stage negative-control outcomes: staging table collision ",
        "on %s.%s; an existing table or view already uses that name."
      ),
      results_schema,
      table_name
    )
  }
  outcome_ids <- as.integer(concepts[["outcome_id"]])
  concept_ids <- as.integer(concepts[["concept_id"]])
  concept_id_sql <- paste(
    x = as.character(concept_ids),
    collapse = ", "
  )
  invalid_rows <- .nco_storage_query(
    connection = connection,
    sql = paste0(
      "SELECT CAST(co.condition_concept_id AS VARCHAR) ",
      "AS concept_id_text, ",
      "COALESCE(CAST(co.person_id AS VARCHAR), 'NULL') ",
      "AS person_id_text, ",
      "COALESCE(CAST(co.condition_start_date AS VARCHAR), 'NULL') ",
      "AS condition_start_date_text ",
      "FROM ",
      cdm_schema,
      ".condition_occurrence AS co ",
      "WHERE co.condition_concept_id IN (",
      concept_id_sql,
      ") AND (",
      "co.person_id IS NULL ",
      "OR TRY_CAST(co.person_id AS BIGINT) IS NULL ",
      "OR TRY_CAST(co.person_id AS DOUBLE) IS NULL ",
      "OR NOT isfinite(TRY_CAST(co.person_id AS DOUBLE)) ",
      "OR co.person_id <> TRY_CAST(co.person_id AS BIGINT) ",
      "OR co.condition_start_date IS NULL ",
      "OR NOT isfinite(co.condition_start_date)",
      ") ",
      "ORDER BY co.condition_concept_id, ",
      "person_id_text NULLS FIRST, ",
      "condition_start_date_text NULLS FIRST ",
      "LIMIT 1"
    ),
    context = sprintf(
      "validate matched %s.condition_occurrence rows",
      cdm_schema
    )
  )
  if (nrow(invalid_rows) > 0L) {
    .nco_abort(
      paste0(
        "Cannot stage negative-control outcomes into %s.%s: matched ",
        "%s.condition_occurrence row has an invalid person_id or ",
        "condition_start_date (NULL, non-finite, non-integral, or ",
        "out-of-range; concept_id %s, person_id %s, ",
        "condition_start_date %s)."
      ),
      results_schema,
      table_name,
      cdm_schema,
      .nco_storage_format_value(
        invalid_rows[["concept_id_text"]][[1L]]
      ),
      .nco_storage_format_value(
        invalid_rows[["person_id_text"]][[1L]]
      ),
      .nco_storage_format_value(
        invalid_rows[["condition_start_date_text"]][[1L]]
      )
    )
  }
  target_ref <- paste0(results_schema, ".", table_name)
  create_sql <- paste0(
    "CREATE TABLE ",
    target_ref,
    " (",
    "cohort_definition_id BIGINT NOT NULL, ",
    "subject_id BIGINT NOT NULL, ",
    "cohort_start_date DATE NOT NULL, ",
    "cohort_end_date DATE NOT NULL",
    ")"
  )
  mapping_rows <- paste0(
    "(CAST(",
    outcome_ids,
    " AS BIGINT), CAST(",
    concept_ids,
    " AS BIGINT))"
  )
  insert_sql <- paste0(
    "INSERT INTO ",
    target_ref,
    " (cohort_definition_id, subject_id, ",
    "cohort_start_date, cohort_end_date) ",
    "SELECT CAST(map.outcome_id AS BIGINT), ",
    "CAST(co.person_id AS BIGINT), ",
    "CAST(co.condition_start_date AS DATE), ",
    "CAST(co.condition_start_date AS DATE) ",
    "FROM ",
    cdm_schema,
    ".condition_occurrence AS co ",
    "INNER JOIN (VALUES ",
    paste(x = mapping_rows, collapse = ", "),
    ") AS map(outcome_id, concept_id) ",
    "ON co.condition_concept_id = map.concept_id"
  )
  count_sql <- paste0(
    "SELECT COUNT(*) AS n_rows FROM ",
    target_ref
  )
  begin_error <- tryCatch(
    expr = {
      DBI::dbExecute(
        conn = connection,
        statement = "BEGIN TRANSACTION"
      )
      NULL
    },
    error = function(error) error
  )
  if (inherits(begin_error, "error")) {
    .nco_abort(
      "Failed to begin atomic staging transaction for %s: %s",
      target_ref,
      conditionMessage(begin_error)
    )
  }
  state <- new.env(parent = emptyenv())
  state$target_created <- FALSE
  state$staged_count <- NA_integer_
  sequence_error <- tryCatch(
    expr = {
      DBI::dbExecute(
        conn = connection,
        statement = create_sql
      )
      state$target_created <- TRUE
      DBI::dbExecute(
        conn = connection,
        statement = insert_sql
      )
      count_result <- .nco_storage_query(
        connection = connection,
        sql = count_sql,
        context = sprintf("count staged rows in %s", target_ref)
      )
      state$staged_count <- .nco_storage_validate_stage_count(
        count_result = count_result,
        target_ref = target_ref
      )
      NULL
    },
    error = function(error) error
  )
  if (inherits(sequence_error, "error")) {
    rollback_error <- tryCatch(
      expr = {
        DBI::dbExecute(
          conn = connection,
          statement = "ROLLBACK"
        )
        NULL
      },
      error = function(error) error
    )
    drop_error <- NULL
    if (isTRUE(state$target_created) &&
        inherits(rollback_error, "error")) {
      drop_error <- tryCatch(
        expr = {
          DBI::dbExecute(
            conn = connection,
            statement = paste0("DROP TABLE IF EXISTS ", target_ref)
          )
          NULL
        },
        error = function(error) error
      )
    }
    cleanup_notes <- character(0)
    if (inherits(rollback_error, "error")) {
      cleanup_notes <- c(
        cleanup_notes,
        paste0(
          "rollback failed: ",
          conditionMessage(rollback_error)
        )
      )
    }
    if (inherits(drop_error, "error")) {
      cleanup_notes <- c(
        cleanup_notes,
        paste0(
          "partial table cleanup failed: ",
          conditionMessage(drop_error)
        )
      )
    }
    cleanup_suffix <- if (length(cleanup_notes) > 0L) {
      paste0(" (", paste(x = cleanup_notes, collapse = "; "), ")")
    } else {
      ""
    }
    .nco_abort(
      paste0(
        "Failed to stage negative-control outcomes into %s atomically: ",
        "%s%s"
      ),
      target_ref,
      conditionMessage(sequence_error),
      cleanup_suffix
    )
  }
  commit_error <- tryCatch(
    expr = {
      DBI::dbExecute(
        conn = connection,
        statement = "COMMIT"
      )
      NULL
    },
    error = function(error) error
  )
  if (inherits(commit_error, "error")) {
    rollback_error <- tryCatch(
      expr = {
        DBI::dbExecute(
          conn = connection,
          statement = "ROLLBACK"
        )
        NULL
      },
      error = function(error) error
    )
    drop_error <- NULL
    if (inherits(rollback_error, "error")) {
      drop_error <- tryCatch(
        expr = {
          DBI::dbExecute(
            conn = connection,
            statement = paste0("DROP TABLE IF EXISTS ", target_ref)
          )
          NULL
        },
        error = function(error) error
      )
    }
    cleanup_notes <- character(0)
    if (inherits(rollback_error, "error")) {
      cleanup_notes <- c(
        cleanup_notes,
        paste0("rollback failed: ", conditionMessage(rollback_error))
      )
    }
    if (inherits(drop_error, "error")) {
      cleanup_notes <- c(
        cleanup_notes,
        paste0(
          "partial table cleanup failed: ",
          conditionMessage(drop_error)
        )
      )
    }
    cleanup_suffix <- if (length(cleanup_notes) > 0L) {
      paste0(" (", paste(x = cleanup_notes, collapse = "; "), ")")
    } else {
      ""
    }
    .nco_abort(
      "Failed to commit staging table %s: %s%s",
      target_ref,
      conditionMessage(commit_error),
      cleanup_suffix
    )
  }
  invisible(state$staged_count)
}

.nco_allocate_ephemeral_table_name <- function(connection, results_schema) {
  .nco_storage_validate_connection(
    connection = connection,
    context = ".nco_allocate_ephemeral_table_name()"
  )
  results_schema <- .nco_storage_validate_sql_identifier(
    name = results_schema,
    label = "results_schema"
  )
  if (!.nco_storage_schema_exists(
    connection = connection,
    schema = results_schema
  )) {
    .nco_abort(
      paste0(
        "Target results schema '%s' does not exist in ",
        "information_schema.schemata."
      ),
      results_schema
    )
  }
  max_attempts <- 32L
  for (attempt_index in seq_len(max_attempts)) {
    suffix <- .nco_storage_random_hex(n_chars = 12L)
    candidate <- paste0("dag_nco_outcomes_", suffix)
    collision <- .nco_storage_table_exists(
      connection = connection,
      schema = results_schema,
      table = candidate
    )
    if (!collision) {
      return(candidate)
    }
  }
  .nco_abort(
    paste0(
      "Could not allocate a collision-free ephemeral NCO staging table ",
      "name in schema '%s' after %d attempts."
    ),
    results_schema,
    max_attempts
  )
}

.nco_storage_report_cleanup_problem <- function(text) {
  tryCatch(
    expr = suppressWarnings(
      cat(
        x = paste0(text, "\n"),
        file = stderr()
      )
    ),
    error = function(error) NULL
  )
  invisible(FALSE)
}

.nco_storage_drop_ephemeral_table_once <- function(
    connection_details, results_schema, table_name) {
  results_schema <- .nco_storage_validate_sql_identifier(
    name = results_schema,
    label = "results_schema"
  )
  table_name <- .nco_storage_validate_ephemeral_table_name(
    name = table_name,
    label = "table_name"
  )
  connection <- DatabaseConnector::connect(
    connectionDetails = connection_details
  )
  on.exit(
    expr = tryCatch(
      expr = DatabaseConnector::disconnect(connection = connection),
      error = function(error) NULL
    ),
    add = TRUE
  )
  DBI::dbExecute(
    conn = connection,
    statement = paste0(
      "DROP TABLE IF EXISTS ",
      results_schema,
      ".",
      table_name
    )
  )
  invisible(TRUE)
}

# Only call with a table_name returned by
# .nco_allocate_ephemeral_table_name() for a table created by the current
# call. Returns invisibly TRUE on success. On failure it reports the problem on
# stderr without signaling a warning and returns invisibly FALSE: callers on
# the normal-success path should treat FALSE as an error via .nco_abort(),
# while on.exit handlers during error unwinding should ignore the return value
# so reporting cannot mask the primary error.
.nco_drop_ephemeral_table <- function(
    connection_details, results_schema, table_name) {
  results_schema <- .nco_storage_validate_sql_identifier(
    name = results_schema,
    label = "results_schema"
  )
  table_name <- .nco_storage_validate_ephemeral_table_name(
    name = table_name,
    label = "table_name"
  )
  server_path <- tryCatch(
    expr = if (is.function(connection_details$server)) {
      connection_details$server()
    } else {
      NULL
    },
    error = function(error) NULL
  )
  if (is.character(server_path) &&
      length(server_path) == 1L &&
      !is.na(server_path) &&
      nzchar(server_path)) {
    old_options <- options(
      errorReportFileLocation = dirname(server_path)
    )
    on.exit(
      expr = options(old_options),
      add = TRUE
    )
  }
  cleanup_attempt <- tryCatch(
    expr = .nco_storage_drop_ephemeral_table_once(
      connection_details = connection_details,
      results_schema = results_schema,
      table_name = table_name
    ),
    error = function(error) error
  )
  if (inherits(cleanup_attempt, "error")) {
    return(.nco_storage_report_cleanup_problem(
      sprintf(
        paste0(
          "Failed to drop ephemeral NCO staging table %s.%s: %s"
        ),
        results_schema,
        table_name,
        conditionMessage(cleanup_attempt)
      )
    ))
  }
  invisible(TRUE)
}
