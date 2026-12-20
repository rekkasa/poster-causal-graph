# Build the CohortMethod study population for the recorded NSAID cohorts.
#
# Sourcing this file has no execution side effects.

.nsaid_abort <- function(format, ...) stop(sprintf(format, ...), call. = FALSE)

.nsaid_display_value <- function(value) {
  if (length(value) == 0L || is.na(value)) return("NA")
  if (inherits(value, "Date")) return(format(value, "%Y-%m-%d"))
  if (is.numeric(value)) {
    return(format(value, trim = TRUE, scientific = FALSE))
  }
  as.character(value)
}

.nsaid_require_columns <- function(data, required, label) {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) {
    .nsaid_abort(
      "%s is missing required column(s): %s.",
      label, paste(missing, collapse = ", ")
    )
  }
  invisible(NULL)
}

.nsaid_check_integer_key <- function(values, label, unique = TRUE) {
  if (!is.numeric(values) || anyNA(values) ||
      any(!is.finite(values)) || any(values != floor(values))) {
    .nsaid_abort("%s must contain nonmissing whole numbers.", label)
  }
  if (!unique) return(invisible(NULL))
  duplicate <- which(duplicated(values))
  if (length(duplicate) > 0L) {
    .nsaid_abort(
      "%s contains duplicate key %s.",
      label, .nsaid_display_value(values[[duplicate[[1L]]]])
    )
  }
  invisible(NULL)
}

.nsaid_check_character_key <- function(values, label) {
  if (!is.character(values) || anyNA(values)) {
    .nsaid_abort("%s must contain nonmissing character keys.", label)
  }
  duplicate <- which(duplicated(values))
  if (length(duplicate) > 0L) {
    .nsaid_abort(
      "%s contains duplicate key %s.",
      label, values[[duplicate[[1L]]]]
    )
  }
  invisible(NULL)
}

# Compare aligned records; numeric/Date/logical values compare as numbers and
# other values as characters. NA equals NA only for columns in na_equal.
.nsaid_compare_records <- function(
    actual, expected, context, subjects, row_ids, na_equal = character()) {
  first_mismatch <- list()
  for (column in names(expected)) {
    observed <- actual[[column]]
    wanted <- expected[[column]]
    both_na <- is.na(observed) & is.na(wanted)
    present <- !is.na(observed) & !is.na(wanted)
    numeric_observed <- inherits(observed, "Date") || is.numeric(observed) ||
      is.logical(observed)
    numeric_wanted <- inherits(wanted, "Date") || is.numeric(wanted) ||
      is.logical(wanted)
    if (numeric_observed && numeric_wanted) {
      same_value <- present & as.numeric(observed) == as.numeric(wanted)
    } else if (!numeric_observed && !numeric_wanted) {
      same_value <- present & as.character(observed) == as.character(wanted)
    } else {
      same_value <- rep(FALSE, length(observed))
    }
    bad <- which(!(same_value | (column %in% na_equal & both_na)))
    if (length(bad) > 0L) first_mismatch[[column]] <- bad[[1L]]
  }
  if (length(first_mismatch) == 0L) return(invisible(NULL))
  first_row <- min(unlist(first_mismatch, use.names = FALSE))
  column <- names(first_mismatch)[
    vapply(first_mismatch, function(index) index == first_row, logical(1))
  ][[1L]]
  subject <- subjects[[first_row]]
  if (is.na(subject)) subject <- "<unknown>"
  .nsaid_abort(
    "%s parity failed for %s: subject %s (rowId %s) expected %s, observed %s.",
    context, column, subject, .nsaid_display_value(row_ids[[first_row]]),
    .nsaid_display_value(expected[[column]][[first_row]]),
    .nsaid_display_value(actual[[column]][[first_row]])
  )
}

.nsaid_validate_follow_up_mode <- function(follow_up_mode) {
  default_modes <- c("on_treatment", "itt_365")
  if (identical(follow_up_mode, default_modes)) return("on_treatment")
  if (!is.character(follow_up_mode) || length(follow_up_mode) != 1L ||
      is.na(follow_up_mode) || !(follow_up_mode %in% default_modes)) {
    observed <- if (
      length(follow_up_mode) == 1L && !is.na(follow_up_mode)
    ) {
      sprintf("'%s'", as.character(follow_up_mode))
    } else {
      "<invalid>"
    }
    .nsaid_abort(
      "Invalid follow_up_mode %s: follow_up_mode must be exactly 'on_treatment' or 'itt_365' (no partial matching).",
      observed
    )
  }
  follow_up_mode
}

.nsaid_follow_up_mode_spec <- function(follow_up_mode) {
  mode <- .nsaid_validate_follow_up_mode(follow_up_mode)
  if (identical(mode, "on_treatment")) {
    spec <- list(
      follow_up_mode = "on_treatment",
      follow_up_table_name = "nsaid_on_treatment",
      follow_up_table = "results.nsaid_on_treatment",
      cohort_table_name = "cohort_on_treatment",
      cohort_table = "results.cohort_on_treatment",
      has_first_era_end_date = TRUE,
      validator_name = "validate_on_treatment_rows"
    )
  } else {
    spec <- list(
      follow_up_mode = "itt_365",
      follow_up_table_name = "nsaid_follow_up",
      follow_up_table = "results.nsaid_follow_up",
      cohort_table_name = "cohort",
      cohort_table = "results.cohort",
      has_first_era_end_date = FALSE,
      validator_name = "validate_follow_up_rows"
    )
  }
  validator <- tryCatch(
    get(spec$validator_name, mode = "function", inherits = TRUE),
    error = function(error) NULL
  )
  if (!is.function(validator)) {
    .nsaid_abort(
      "Required Stage 1 validator function '%s' is not available in scope for follow_up_mode '%s'.",
      spec$validator_name, mode
    )
  }
  spec$validator_name <- NULL
  spec$validator <- validator
  spec
}

.nsaid_validate_risk_window_start <- function(risk_window_start) {
  if (is.null(risk_window_start) ||
      !is.numeric(risk_window_start) ||
      length(risk_window_start) != 1L ||
      is.na(risk_window_start) ||
      !is.finite(risk_window_start) ||
      risk_window_start != floor(risk_window_start) ||
      risk_window_start < 1 ||
      risk_window_start > .Machine$integer.max) {
    .nsaid_abort(
      "Invalid risk_window_start: risk_window_start must be a single finite positive whole number day offset (>= 1)."
    )
  }
  as.integer(risk_window_start)
}

.nsaid_normalize_extra_covariate_settings <- function(extra_covariate_settings) {
  if (is.null(extra_covariate_settings)) return(list())
  if (inherits(extra_covariate_settings, "covariateSettings")) {
    return(list(extra_covariate_settings))
  }
  if (!is.list(extra_covariate_settings) ||
      length(extra_covariate_settings) < 1L) {
    .nsaid_abort(
      "Invalid extra_covariate_settings: must be NULL, a single FeatureExtraction covariateSettings object, or a nonempty list of covariateSettings objects."
    )
  }
  valid_element <- vapply(
    extra_covariate_settings,
    function(element) inherits(element, "covariateSettings"),
    logical(1)
  )
  if (!all(valid_element)) {
    first_bad <- which(!valid_element)[[1L]]
    invalid_class <- paste(
      class(extra_covariate_settings[[first_bad]]),
      collapse = "/"
    )
    if (!nzchar(invalid_class)) {
      invalid_class <- typeof(extra_covariate_settings[[first_bad]])
    }
    .nsaid_abort(
      "Invalid extra_covariate_settings element at position %d (class %s): every element must inherit from 'covariateSettings'.",
      as.integer(first_bad), invalid_class
    )
  }
  extra_covariate_settings
}

.nsaid_missing_on_treatment_abort <- function(missing_tables) {
  if (!is.character(missing_tables) || length(missing_tables) < 1L ||
      anyNA(missing_tables) || any(!nzchar(missing_tables))) {
    missing_tables <- c(
      "results.nsaid_on_treatment", "results.cohort_on_treatment"
    )
  }
  .nsaid_abort(
    paste0(
      "On-treatment follow-up tables are missing (do not exist): %s. ",
      "Older pre-Stage-1 databases do not contain on-treatment tables. ",
      "Regenerate the database with updated scripts/generate_simulated_cohorts.R ",
      "or pass follow_up_mode = \"itt_365\" explicitly."
    ),
    paste(unique(missing_tables), collapse = ", ")
  )
}

stage_nsaid_study_inputs <- function(
    con, follow_up_mode = c("on_treatment", "itt_365")) {
  connection_valid <- tryCatch(
    inherits(con, "DBIConnection") && isTRUE(DBI::dbIsValid(con)),
    error = function(error) FALSE
  )
  if (!connection_valid) {
    .nsaid_abort("stage_nsaid_study_inputs() requires an open DuckDB connection.")
  }
  spec <- .nsaid_follow_up_mode_spec(
    .nsaid_validate_follow_up_mode(follow_up_mode)
  )
  integer_types <- c(
    "TINYINT", "SMALLINT", "INTEGER", "BIGINT", "HUGEINT",
    "UTINYINT", "USMALLINT", "UINTEGER", "UBIGINT", "UHUGEINT"
  )

  follow_up_columns <- data.frame(
    table_name = rep(spec$follow_up_table, 14L),
    column_name = c(
      "person_id", "cohort_definition_id", "arm", "index_date", "age_years",
      "observation_end_date", "recorded_death_date",
      "available_follow_up_end_date", "recorded_gi_bleed_date",
      "follow_up_status", "prior_peptic_ulcer", "prior_gi_bleed",
      "prior_hypertension", "prior_cad"
    ),
    type = c(
      "integer", "integer", "VARCHAR", "DATE", NA, "DATE", "DATE", "DATE",
      "DATE", "VARCHAR", NA, "BOOLEAN", NA, NA
    ),
    stringsAsFactors = FALSE
  )
  if (isTRUE(spec$has_first_era_end_date)) {
    follow_up_columns <- rbind(
      follow_up_columns,
      data.frame(
        table_name = spec$follow_up_table,
        column_name = "first_era_end_date",
        type = "DATE",
        stringsAsFactors = FALSE
      )
    )
  }
  input_columns <- rbind(
    follow_up_columns,
    data.frame(
      table_name = rep(spec$cohort_table, 4L),
      column_name = c(
        "cohort_definition_id", "subject_id", "cohort_start_date",
        "cohort_end_date"
      ),
      type = c("integer", "integer", "DATE", "DATE"),
      stringsAsFactors = FALSE
    ),
    data.frame(
      table_name = rep("main.person", 2L),
      column_name = c("person_id", "year_of_birth"),
      type = c("integer", "numeric"),
      stringsAsFactors = FALSE
    ),
    data.frame(
      table_name = rep("main.observation_period", 3L),
      column_name = c(
        "person_id", "observation_period_start_date",
        "observation_period_end_date"
      ),
      type = c("integer", "DATE", "DATE"),
      stringsAsFactors = FALSE
    )
  )

  column_info <- DBI::dbGetQuery(con, "
    SELECT lower(t.table_schema) || '.' || lower(t.table_name) AS table_name,
           lower(c.column_name) AS column_name,
           upper(c.data_type) AS data_type
    FROM information_schema.tables AS t
    LEFT JOIN information_schema.columns AS c
      ON lower(c.table_schema) = lower(t.table_schema)
     AND lower(c.table_name) = lower(t.table_name)
    WHERE lower(t.table_schema) IN ('results', 'main')
  ")
  missing_tables <- setdiff(
    unique(input_columns$table_name), unique(column_info$table_name)
  )
  if (length(missing_tables) > 0L) {
    if (identical(spec$follow_up_mode, "on_treatment")) {
      missing_on_treatment <- intersect(
        c("results.nsaid_on_treatment", "results.cohort_on_treatment"),
        missing_tables
      )
      if (length(missing_on_treatment) > 0L) {
        .nsaid_missing_on_treatment_abort(missing_on_treatment)
      }
    }
    .nsaid_abort(
      "Required input table(s) are missing (do not exist): %s.",
      paste(missing_tables, collapse = ", ")
    )
  }
  for (table_name in unique(input_columns$table_name)) {
    info <- column_info[column_info$table_name == table_name, , drop = FALSE]
    table_spec <- input_columns[
      input_columns$table_name == table_name, , drop = FALSE
    ]
    missing_columns <- setdiff(table_spec$column_name, info$column_name)
    if (length(missing_columns) > 0L) {
      .nsaid_abort(
        "Required column(s) missing from %s: %s.",
        table_name, paste(missing_columns, collapse = ", ")
      )
    }
    typed <- table_spec[!is.na(table_spec$type), , drop = FALSE]
    for (row_index in seq_len(nrow(typed))) {
      column_name <- typed$column_name[[row_index]]
      expected_type <- typed$type[[row_index]]
      found_type <- info$data_type[info$column_name == column_name]
      type_ok <- if (identical(expected_type, "integer")) {
        length(found_type) == 1L && found_type %in% integer_types
      } else if (identical(expected_type, "numeric")) {
        length(found_type) == 1L && grepl(
          "^(TINYINT|SMALLINT|INTEGER|BIGINT|HUGEINT|UTINYINT|USMALLINT|UINTEGER|UBIGINT|UHUGEINT|DOUBLE|FLOAT|REAL|DECIMAL)",
          found_type
        )
      } else {
        length(found_type) == 1L && identical(found_type, expected_type)
      }
      if (!isTRUE(type_ok)) {
        expected_label <- switch(
          expected_type,
          integer = "an integral",
          numeric = "a numeric",
          expected_type
        )
        .nsaid_abort(
          "%s %s must have %s SQL type; found %s.",
          table_name, column_name, expected_label,
          if (length(found_type) == 0L) "<missing>" else
            paste(found_type, collapse = ", ")
        )
      }
    }
  }

  first_era_issue <- if (isTRUE(spec$has_first_era_end_date)) {
    paste0(
      "WHEN first_era_end_date IS NULL OR NOT isfinite(first_era_end_date)\n",
      "                 THEN 'first_era_end_date is missing or nonfinite'\n"
    )
  } else {
    ""
  }
  follow_up_ordering_checks <- if (isTRUE(spec$has_first_era_end_date)) {
    paste0(
      "WHEN observation_end_date < index_date\n",
      "                 THEN 'observation_end_date precedes index_date (reversed date order)'\n",
      "               WHEN available_follow_up_end_date < index_date\n",
      "                 THEN 'available_follow_up_end_date precedes index_date (reversed date order)'\n",
      "               WHEN first_era_end_date < index_date\n",
      "                 THEN 'first_era_end_date precedes index_date (reversed date order)'\n",
      "               WHEN available_follow_up_end_date > first_era_end_date\n",
      "                 THEN 'available_follow_up_end_date exceeds first_era_end_date'\n",
      "               WHEN available_follow_up_end_date > observation_end_date\n",
      "                 THEN 'available_follow_up_end_date exceeds observation_end_date'\n"
    )
  } else {
    paste0(
      "WHEN observation_end_date < index_date\n",
      "                 THEN 'observation_end_date precedes index_date (reversed date order)'\n",
      "               WHEN available_follow_up_end_date < index_date\n",
      "                 THEN 'available_follow_up_end_date precedes index_date (reversed date order)'\n",
      "               WHEN available_follow_up_end_date > index_date + 365\n",
      "                 THEN 'available_follow_up_end_date exceeds index_date + 365'\n",
      "               WHEN available_follow_up_end_date > observation_end_date\n",
      "                 THEN 'available_follow_up_end_date exceeds observation_end_date'\n"
    )
  }
  follow_up_temporal_checks <- paste0(
    "WHEN recorded_death_date IS NOT NULL\n",
    "                 AND recorded_death_date < index_date\n",
    "                 THEN 'recorded_death_date precedes index_date'\n",
    "               WHEN recorded_gi_bleed_date IS NOT NULL\n",
    "                 AND (recorded_gi_bleed_date <= index_date\n",
    "                      OR recorded_gi_bleed_date > available_follow_up_end_date)\n",
    "                 THEN 'recorded_gi_bleed_date lies outside days 1 to available_follow_up_end_date'\n"
  )
  date_issues <- DBI::dbGetQuery(con, sprintf("
    WITH follow_up_invalid AS (
      SELECT person_id,
             CASE
               WHEN index_date IS NULL OR NOT isfinite(index_date)
                 THEN 'index_date is missing or nonfinite'
               WHEN observation_end_date IS NULL
                 OR NOT isfinite(observation_end_date)
                 THEN 'observation_end_date is missing or nonfinite'
               WHEN available_follow_up_end_date IS NULL
                 OR NOT isfinite(available_follow_up_end_date)
                 THEN 'available_follow_up_end_date is missing or nonfinite'
               %s
               WHEN recorded_death_date IS NOT NULL
                 AND NOT isfinite(recorded_death_date)
                 THEN 'recorded_death_date is missing or nonfinite'
               WHEN recorded_gi_bleed_date IS NOT NULL
                 AND NOT isfinite(recorded_gi_bleed_date)
                 THEN 'recorded_gi_bleed_date is missing or nonfinite'
               %s%s
             END AS issue
      FROM %s
    ),
    cohort_invalid AS (
      SELECT subject_id AS person_id,
             CASE
               WHEN cohort_start_date IS NULL
                 OR NOT isfinite(cohort_start_date)
                 THEN 'cohort_start_date is missing or nonfinite'
               WHEN cohort_end_date IS NULL
                 OR NOT isfinite(cohort_end_date)
                 THEN 'cohort_end_date is missing or nonfinite'
               WHEN cohort_end_date < cohort_start_date
                 THEN 'cohort_end_date precedes cohort_start_date (reversed date order)'
             END AS issue
      FROM %s
    ),
    observation_invalid AS (
      SELECT period.person_id,
             CASE
               WHEN period.observation_period_start_date IS NULL
                 OR NOT isfinite(period.observation_period_start_date)
                 THEN 'observation_period_start_date is missing or nonfinite'
               WHEN period.observation_period_end_date IS NULL
                 OR NOT isfinite(period.observation_period_end_date)
                 THEN 'observation_period_end_date is missing or nonfinite'
               WHEN period.observation_period_end_date <
                    period.observation_period_start_date
                 THEN 'observation_period_end_date precedes observation_period_start_date (reversed date order)'
             END AS issue
      FROM main.observation_period AS period
      WHERE EXISTS (
        SELECT 1 FROM %s AS cohort
        WHERE cohort.subject_id = period.person_id
      )
    )
    SELECT table_name, person_id, issue
    FROM (
      SELECT '%s' AS table_name,
             CAST(person_id AS VARCHAR) AS person_id, issue
      FROM follow_up_invalid WHERE issue IS NOT NULL
      UNION ALL
      SELECT '%s' AS table_name,
             CAST(person_id AS VARCHAR) AS person_id, issue
      FROM cohort_invalid WHERE issue IS NOT NULL
      UNION ALL
      SELECT 'main.observation_period' AS table_name,
             CAST(person_id AS VARCHAR) AS person_id, issue
      FROM observation_invalid WHERE issue IS NOT NULL
    ) AS invalid
    ORDER BY table_name, person_id
    LIMIT 1
  ", first_era_issue, follow_up_ordering_checks,
  follow_up_temporal_checks, spec$follow_up_table, spec$cohort_table,
  spec$cohort_table, spec$follow_up_table, spec$cohort_table))
  if (nrow(date_issues) > 0L) {
    .nsaid_abort(
      "%s has invalid dates for subject %s: %s.",
      date_issues$table_name[[1L]], date_issues$person_id[[1L]],
      date_issues$issue[[1L]]
    )
  }

  spec$validator(con, spec$follow_up_table)

  cohort_count <- DBI::dbGetQuery(con, sprintf(
    "SELECT COUNT(*) AS n FROM %s",
    spec$cohort_table
  ))$n[[1L]]
  if (as.numeric(cohort_count) == 0) {
    .nsaid_abort(
      "Prepared cohort table %s is empty (contains no prepared study index rows).",
      spec$cohort_table
    )
  }
  duplicate_cohort <- DBI::dbGetQuery(con, sprintf("
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM %s
    GROUP BY subject_id
    HAVING COUNT(*) > 1
    ORDER BY subject_id
    LIMIT 1
  ", spec$cohort_table))
  if (nrow(duplicate_cohort) > 0L) {
    .nsaid_abort(
      "Prepared cohort table %s contains duplicate subject_id row(s): %s; each subject must appear exactly once.",
      spec$cohort_table, duplicate_cohort$subject_id[[1L]]
    )
  }

  prepared_mismatch <- DBI::dbGetQuery(con, sprintf("
    SELECT CAST(person_id AS VARCHAR) AS person_id, issue
    FROM (
      SELECT COALESCE(cohort.subject_id, follow_up.person_id) AS person_id,
             CASE
               WHEN cohort.subject_id IS NULL
                 THEN 'missing from %s'
               WHEN follow_up.person_id IS NULL
                 THEN 'missing from %s'
               WHEN cohort.cohort_definition_id IS DISTINCT FROM
                    follow_up.cohort_definition_id
                 THEN 'cohort_definition_id mismatch'
               WHEN cohort.cohort_start_date IS DISTINCT FROM
                    follow_up.index_date
                 THEN 'index_date mismatch'
               WHEN cohort.cohort_end_date IS DISTINCT FROM
                    follow_up.available_follow_up_end_date
                 THEN 'available_follow_up_end_date mismatch'
             END AS issue
      FROM %s AS cohort
      FULL OUTER JOIN %s AS follow_up
        ON cohort.subject_id = follow_up.person_id
    ) AS compared
    WHERE issue IS NOT NULL
    ORDER BY person_id
    LIMIT 1
  ", spec$cohort_table, spec$follow_up_table,
  spec$cohort_table, spec$follow_up_table))
  if (nrow(prepared_mismatch) > 0L) {
    .nsaid_abort(
      "Prepared-table mismatch between %s and %s for subject %s: %s.",
      spec$cohort_table, spec$follow_up_table,
      prepared_mismatch$person_id[[1L]], prepared_mismatch$issue[[1L]]
    )
  }

  collisions <- DBI::dbGetQuery(con, "
    SELECT 'schema' AS kind FROM information_schema.schemata
    WHERE lower(schema_name) = 'dag_study_cdm'
    UNION ALL
    SELECT 'table' AS kind FROM information_schema.tables
    WHERE lower(table_schema) = 'results'
      AND lower(table_name) = 'dag_gi_bleed_outcome'
  ")
  if (any(collisions$kind == "schema")) {
    .nsaid_abort(
      "Staging schema collision: schema 'dag_study_cdm' already exists."
    )
  }
  if (nrow(collisions) > 0L) {
    .nsaid_abort(
      "Staging table collision: table or view results.dag_gi_bleed_outcome already exists."
    )
  }

  create_observation_spells(con)

  spell_issue <- DBI::dbGetQuery(con, sprintf("
    WITH containing AS (
      SELECT
        follow_up.person_id,
        follow_up.index_date,
        follow_up.observation_end_date,
        COUNT(spell.spell_number) AS n_spells,
        MIN(spell.spell_start_date) AS spell_start_date,
        MAX(spell.spell_end_date) AS spell_end_date
      FROM %s AS follow_up
      LEFT JOIN observation_spells AS spell
        ON spell.person_id = follow_up.person_id
       AND spell.spell_start_date <= follow_up.index_date
       AND spell.spell_end_date >= follow_up.index_date
      GROUP BY follow_up.person_id, follow_up.index_date,
               follow_up.observation_end_date
    )
    SELECT
      CAST(person_id AS VARCHAR) AS person_id,
      CAST(index_date AS VARCHAR) AS index_date,
      CAST(observation_end_date AS VARCHAR) AS observation_end_date,
      CAST(spell_start_date AS VARCHAR) AS spell_start_date,
      CAST(spell_end_date AS VARCHAR) AS spell_end_date,
      CASE
        WHEN n_spells = 0 THEN 'absent'
        WHEN n_spells > 1 THEN 'multiple'
        WHEN spell_start_date > index_date - 365 THEN 'late_start'
        WHEN spell_end_date <> observation_end_date THEN 'end_mismatch'
      END AS issue
    FROM containing
    WHERE n_spells <> 1
       OR spell_start_date > index_date - 365
       OR spell_end_date <> observation_end_date
    ORDER BY person_id
    LIMIT 1
  ", spec$follow_up_table))
  if (nrow(spell_issue) > 0L) {
    issue <- spell_issue$issue[[1L]]
    subject <- spell_issue$person_id[[1L]]
    message <- switch(
      issue,
      absent = sprintf(
        "Observation spell validation failed: no merged observation_period spell contains index date for subject %s.",
        subject
      ),
      multiple = sprintf(
        "Observation spell validation failed: multiple merged observation_period spells contain index date for subject %s.",
        subject
      ),
      late_start = sprintf(
        "Observation spell validation failed for subject %s: merged observation_period spell starts on %s, later than index - 365 days.",
        subject, spell_issue$spell_start_date[[1L]]
      ),
      end_mismatch = sprintf(
        "Observation spell validation failed for subject %s: merged observation_period spell ends on %s, not at canonical observation_end_date %s.",
        subject, spell_issue$spell_end_date[[1L]],
        spell_issue$observation_end_date[[1L]]
      )
    )
    .nsaid_abort("%s", message)
  }

  DBI::dbExecute(con, "CREATE SCHEMA dag_study_cdm")
  DBI::dbExecute(
    con, "CREATE VIEW dag_study_cdm.person AS SELECT * FROM main.person"
  )
  DBI::dbExecute(con, sprintf("
    CREATE TABLE dag_study_cdm.observation_period AS
    SELECT follow_up.person_id,
           spell.spell_start_date AS observation_period_start_date,
           spell.spell_end_date AS observation_period_end_date
    FROM %s AS follow_up
    INNER JOIN observation_spells AS spell
      ON spell.person_id = follow_up.person_id
     AND spell.spell_start_date <= follow_up.index_date - 365
     AND spell.spell_end_date >= follow_up.index_date
     AND spell.spell_end_date = follow_up.observation_end_date
  ", spec$follow_up_table))
  staged_counts <- DBI::dbGetQuery(con, sprintf("
    SELECT (SELECT COUNT(*) FROM dag_study_cdm.observation_period) AS n_periods,
           (SELECT COUNT(*) FROM %s) AS n_prepared
  ", spec$follow_up_table))
  if (as.numeric(staged_counts$n_periods[[1L]]) !=
      as.numeric(staged_counts$n_prepared[[1L]])) {
    .nsaid_abort(
      "Staged dag_study_cdm.observation_period must contain exactly one selected spell per prepared subject."
    )
  }

  allowlisted_cdm_tables <- c(
    "condition_occurrence", "condition_era", "drug_exposure", "drug_era",
    "drug_strength", "measurement", "observation", "visit_occurrence",
    "visit_detail", "procedure_occurrence", "device_exposure", "death",
    "care_site", "provider", "location", "cdm_source", "concept",
    "concept_ancestor", "concept_relationship", "vocabulary", "domain",
    "concept_class", "relationship"
  )
  existing_main_tables <- DBI::dbGetQuery(con, "
    SELECT lower(table_name) AS table_name
    FROM information_schema.tables
    WHERE lower(table_schema) = 'main'
  ")$table_name
  cdm_view_tables <- sort(intersect(
    setdiff(allowlisted_cdm_tables, c("person", "observation_period")),
    unique(existing_main_tables)
  ))
  for (table_name in cdm_view_tables) {
    DBI::dbExecute(con, sprintf(
      "CREATE VIEW dag_study_cdm.%s AS SELECT * FROM main.%s",
      table_name, table_name
    ))
  }

  DBI::dbExecute(con, "
    CREATE TABLE results.dag_gi_bleed_outcome (
      cohort_definition_id BIGINT NOT NULL,
      subject_id BIGINT NOT NULL,
      cohort_start_date DATE NOT NULL,
      cohort_end_date DATE NOT NULL
    )
  ")
  DBI::dbExecute(con, sprintf("
    INSERT INTO results.dag_gi_bleed_outcome (
      cohort_definition_id, subject_id, cohort_start_date, cohort_end_date
    )
    SELECT CAST(3 AS BIGINT), person_id, recorded_gi_bleed_date,
           recorded_gi_bleed_date
    FROM %s
    WHERE recorded_gi_bleed_date IS NOT NULL
  ", spec$follow_up_table))

  canonical <- DBI::dbGetQuery(con, sprintf("
    SELECT CAST(follow_up.person_id AS VARCHAR) AS person_id,
           follow_up.cohort_definition_id,
           follow_up.arm,
           follow_up.follow_up_status,
           follow_up.prior_gi_bleed,
           follow_up.index_date,
           observation.observation_period_start_date AS spell_start_date,
           follow_up.observation_end_date,
           follow_up.available_follow_up_end_date,
           follow_up.recorded_death_date,
           follow_up.recorded_gi_bleed_date
    FROM %s AS follow_up
    INNER JOIN dag_study_cdm.observation_period AS observation
      ON observation.person_id = follow_up.person_id
    ORDER BY CAST(follow_up.person_id AS VARCHAR)
  ", spec$follow_up_table))
  canonical$person_id <- as.character(canonical$person_id)
  canonical$cohort_definition_id <- as.integer(canonical$cohort_definition_id)
  canonical$arm <- as.character(canonical$arm)
  canonical$follow_up_status <- as.character(canonical$follow_up_status)
  canonical$prior_gi_bleed <- as.logical(canonical$prior_gi_bleed)
  for (column_name in c(
    "index_date", "spell_start_date", "observation_end_date",
    "available_follow_up_end_date", "recorded_death_date",
    "recorded_gi_bleed_date"
  )) {
    canonical[[column_name]] <- as.Date(canonical[[column_name]])
  }
  rownames(canonical) <- NULL
  canonical
}

audit_nsaid_study_population <- function(
    canonical, cohort_method_data, population, covariate_map,
    risk_window_start = 1L, allow_extra_covariates = FALSE) {
  if (!inherits(cohort_method_data, "CohortMethodData")) {
    .nsaid_abort("cohort_method_data must be a CohortMethodData object.")
  }
  risk_start <- .nsaid_validate_risk_window_start(risk_window_start)
  if (!is.logical(allow_extra_covariates) ||
      length(allow_extra_covariates) != 1L ||
      is.na(allow_extra_covariates)) {
    .nsaid_abort(
      "allow_extra_covariates must be a single nonmissing logical value."
    )
  }
  if (!is.data.frame(canonical)) {
    .nsaid_abort(
      "canonical must be a data.frame snapshot of study subjects."
    )
  }
  canonical_columns <- c(
    "person_id", "cohort_definition_id", "arm", "follow_up_status",
    "prior_gi_bleed", "index_date", "spell_start_date",
    "observation_end_date", "available_follow_up_end_date",
    "recorded_death_date", "recorded_gi_bleed_date"
  )
  .nsaid_require_columns(canonical, canonical_columns, "Canonical snapshot")
  canonical_ids <- canonical$person_id
  if (!is.character(canonical_ids) || anyNA(canonical_ids) ||
      anyDuplicated(canonical_ids) > 0L) {
    .nsaid_abort("Canonical snapshot has invalid person_id keys.")
  }

  cohorts <- as.data.frame(dplyr::collect(cohort_method_data$cohorts))
  outcomes <- as.data.frame(dplyr::collect(cohort_method_data$outcomes))
  covariates <- as.data.frame(dplyr::collect(cohort_method_data$covariates))
  .nsaid_require_columns(
    cohorts,
    c("rowId", "personId", "treatment", "cohortStartDate",
      "daysFromObsStart", "daysToObsEnd", "daysToCohortEnd"),
    "Ingested cohorts"
  )
  .nsaid_check_character_key(cohorts$personId, "Ingested cohorts personId")
  .nsaid_check_integer_key(cohorts$rowId, "Ingested cohorts rowId")

  missing_from_cohorts <- setdiff(canonical_ids, cohorts$personId)
  if (length(missing_from_cohorts) > 0L) {
    .nsaid_abort(
      "Cohort ingestion parity failed: ingested cohorts is missing canonical subject %s.",
      missing_from_cohorts[[1L]]
    )
  }
  extra_in_cohorts <- setdiff(cohorts$personId, canonical_ids)
  if (length(extra_in_cohorts) > 0L) {
    extra_row_id <- cohorts$rowId[
      match(extra_in_cohorts[[1L]], cohorts$personId)
    ]
    .nsaid_abort(
      "Cohort ingestion parity failed: ingested cohorts contains subject %s (rowId %s) absent from the canonical snapshot.",
      extra_in_cohorts[[1L]], .nsaid_display_value(extra_row_id)
    )
  }
  ingested <- cohorts[match(canonical_ids, cohorts$personId), , drop = FALSE]
  study_row_ids <- ingested$rowId
  subject_for_row <- function(row_id) {
    index <- match(row_id, study_row_ids)
    if (is.na(index)) "<unknown>" else canonical_ids[[index]]
  }
  expected_treatment <- ifelse(canonical$cohort_definition_id == 1L, 1, 0)
  expected_ingested <- data.frame(
    personId = canonical_ids,
    treatment = expected_treatment,
    cohortStartDate = canonical$index_date,
    daysFromObsStart = as.integer(
      canonical$index_date - canonical$spell_start_date
    ),
    daysToObsEnd = as.integer(
      canonical$observation_end_date - canonical$index_date
    ),
    daysToCohortEnd = as.integer(
      canonical$available_follow_up_end_date - canonical$index_date
    )
  )
  .nsaid_compare_records(
    ingested[, names(expected_ingested), drop = FALSE],
    expected_ingested, "Cohort ingestion", canonical_ids, study_row_ids
  )

  .nsaid_require_columns(
    outcomes, c("rowId", "outcomeId", "daysToEvent"), "Ingested outcomes"
  )
  outcome_row_id <- outcomes$rowId
  .nsaid_check_integer_key(outcome_row_id, "Ingested outcomes rowId")
  event_canonical <- which(!is.na(canonical$recorded_gi_bleed_date))
  expected_outcomes <- data.frame(
    rowId = study_row_ids[event_canonical],
    outcomeId = rep(3L, length(event_canonical)),
    daysToEvent = as.integer(
      canonical$recorded_gi_bleed_date[event_canonical] -
        canonical$index_date[event_canonical]
    )
  )
  expected_event_subjects <- canonical_ids[event_canonical]
  missing_event <- which(!(expected_outcomes$rowId %in% outcome_row_id))
  if (length(missing_event) > 0L) {
    index <- missing_event[[1L]]
    .nsaid_abort(
      "Outcome ingestion parity failed: missing ingested outcome for subject %s (rowId %s, expected daysToEvent %s).",
      expected_event_subjects[[index]],
      .nsaid_display_value(expected_outcomes$rowId[[index]]),
      .nsaid_display_value(expected_outcomes$daysToEvent[[index]])
    )
  }
  extra_event <- which(!(outcome_row_id %in% expected_outcomes$rowId))
  if (length(extra_event) > 0L) {
    index <- extra_event[[1L]]
    row_id <- outcome_row_id[[index]]
    .nsaid_abort(
      "Outcome ingestion parity failed: unexpected ingested outcome for subject %s (rowId %s, daysToEvent %s).",
      subject_for_row(row_id), .nsaid_display_value(row_id),
      .nsaid_display_value(outcomes$daysToEvent[[index]])
    )
  }
  aligned_outcomes <- match(expected_outcomes$rowId, outcome_row_id)
  .nsaid_compare_records(
    outcomes[aligned_outcomes, names(expected_outcomes), drop = FALSE],
    expected_outcomes, "Outcome ingestion",
    expected_event_subjects, expected_outcomes$rowId
  )

  risk_end_all <- as.integer(
    canonical$available_follow_up_end_date - canonical$index_date
  )
  event_day_all <- as.integer(
    canonical$recorded_gi_bleed_date - canonical$index_date
  )
  bad_risk_days <- which(is.na(risk_end_all) | risk_end_all < 0L)
  if (length(bad_risk_days) > 0L) {
    index <- bad_risk_days[[1L]]
    .nsaid_abort(
      "Canonical snapshot has invalid follow-up dates for subject %s (risk window end day %s).",
      canonical_ids[[index]], .nsaid_display_value(risk_end_all[[index]])
    )
  }
  too_long <- which(risk_end_all - risk_start > 99999L)
  if (length(too_long) > 0L) {
    index <- too_long[[1L]]
    .nsaid_abort(
      "Canonical follow-up for subject %s (rowId %s) exceeds maxDaysAtRisk 99999 days after risk_window_start %d: available_follow_up_end_date %s, index_date %s.",
      canonical_ids[[index]], .nsaid_display_value(study_row_ids[[index]]),
      risk_start,
      .nsaid_display_value(canonical$available_follow_up_end_date[[index]]),
      .nsaid_display_value(canonical$index_date[[index]])
    )
  }
  zero_days_mask <- risk_end_all == 0L
  early_bleed_mask <- !zero_days_mask & !is.na(event_day_all) &
    event_day_all < risk_start
  short_fu_mask <- !zero_days_mask & !early_bleed_mask &
    risk_end_all < risk_start
  retained_mask <- !(zero_days_mask | early_bleed_mask | short_fu_mask)

  if (!is.data.frame(population)) {
    .nsaid_abort("Population must be a data.frame.")
  }
  population_columns <- c(
    "rowId", "treatment", "cohortStartDate", "riskStart", "riskEnd",
    "outcomeCount", "timeAtRisk", "daysToEvent", "survivalTime"
  )
  .nsaid_require_columns(population, population_columns, "Population")
  population_row_id <- population$rowId
  .nsaid_check_integer_key(population_row_id, "Population rowId")
  population_canonical <- match(population_row_id, study_row_ids)
  unknown_population <- which(is.na(population_canonical))
  if (length(unknown_population) > 0L) {
    .nsaid_abort(
      "Population parity failed: unknown study rowId %s.",
      .nsaid_display_value(population_row_id[[unknown_population[[1L]]]])
    )
  }
  expected_retained_canonical <- which(retained_mask)
  expected_retained_ids <- study_row_ids[expected_retained_canonical]
  missing_retained <- which(!(expected_retained_ids %in% population_row_id))
  if (length(missing_retained) > 0L) {
    canonical_index <- expected_retained_canonical[[missing_retained[[1L]]]]
    .nsaid_abort(
      "Population parity failed: subject %s (rowId %s) was expected to be retained (risk_window_start %d, available_follow_up_end_date %s, index_date %s, recorded_gi_bleed_date %s) but is missing from the population.",
      canonical_ids[[canonical_index]],
      .nsaid_display_value(study_row_ids[[canonical_index]]),
      risk_start,
      .nsaid_display_value(
        canonical$available_follow_up_end_date[[canonical_index]]
      ),
      .nsaid_display_value(canonical$index_date[[canonical_index]]),
      .nsaid_display_value(
        canonical$recorded_gi_bleed_date[[canonical_index]]
      )
    )
  }
  exclusion_cause <- function(index) {
    if (isTRUE(zero_days_mask[[index]])) {
      return(sprintf(
        "was retained despite zero_days_at_risk (available_follow_up_end_date %s equals index_date %s)",
        .nsaid_display_value(canonical$available_follow_up_end_date[[index]]),
        .nsaid_display_value(canonical$index_date[[index]])
      ))
    }
    if (isTRUE(early_bleed_mask[[index]])) {
      return(sprintf(
        "was retained despite bleed_before_risk_start (recorded_gi_bleed_date %s is day %d before risk_window_start %d)",
        .nsaid_display_value(canonical$recorded_gi_bleed_date[[index]]),
        event_day_all[[index]], risk_start
      ))
    }
    if (isTRUE(short_fu_mask[[index]])) {
      return(sprintf(
        "was retained despite follow_up_ended_before_risk_start (follow-up ends on day %d before risk_window_start %d)",
        risk_end_all[[index]], risk_start
      ))
    }
    sprintf(
      "was retained without meeting the risk-window retention criteria (risk end day %d, risk_window_start %d)",
      risk_end_all[[index]], risk_start
    )
  }
  extra_population <- which(!(population_row_id %in% expected_retained_ids))
  if (length(extra_population) > 0L) {
    population_index <- extra_population[[1L]]
    canonical_index <- population_canonical[[population_index]]
    .nsaid_abort(
      "Population parity failed: subject %s (rowId %s) %s.",
      canonical_ids[[canonical_index]],
      .nsaid_display_value(population_row_id[[population_index]]),
      exclusion_cause(canonical_index)
    )
  }

  retained_canonical <- population_canonical
  retained_subjects <- canonical_ids[retained_canonical]
  risk_days <- risk_end_all[retained_canonical]
  event_day <- event_day_all[retained_canonical]
  retained_event <- !is.na(event_day)
  outcome_count <- as.integer(retained_event)
  time_at_risk <- as.integer(risk_days - risk_start + 1L)
  survival_time <- as.integer(ifelse(
    retained_event,
    event_day - risk_start + 1L,
    time_at_risk
  ))
  expected_population <- data.frame(
    rowId = study_row_ids[retained_canonical],
    treatment = expected_treatment[retained_canonical],
    cohortStartDate = canonical$index_date[retained_canonical],
    riskStart = rep(risk_start, length(retained_canonical)),
    riskEnd = risk_days,
    outcomeCount = outcome_count,
    timeAtRisk = time_at_risk,
    daysToEvent = event_day,
    survivalTime = survival_time,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  .nsaid_compare_records(
    as.data.frame(population)[, names(expected_population), drop = FALSE],
    expected_population, "Population", retained_subjects,
    population_row_id, na_equal = "daysToEvent"
  )

  if (!is.data.frame(covariate_map)) {
    .nsaid_abort(
      "covariate_map must be a data.frame with one demographics row and at least one Capr row."
    )
  }
  .nsaid_require_columns(
    covariate_map,
    c("node", "alias", "binding_type", "covariate_id", "value_type"),
    "Covariate map"
  )
  if (!is.character(covariate_map$binding_type) ||
      anyNA(covariate_map$binding_type)) {
    .nsaid_abort(
      "covariate_map binding_type must contain nonmissing character values."
    )
  }
  demographics_rows <- which(covariate_map$binding_type == "demographics")
  map_capr_rows <- which(covariate_map$binding_type == "capr")
  if (length(demographics_rows) != 1L || length(map_capr_rows) < 1L ||
      length(demographics_rows) + length(map_capr_rows) != nrow(covariate_map)) {
    .nsaid_abort(
      "covariate_map must contain exactly one demographics row and at least one Capr row; found %d demographics and %d Capr row(s).",
      as.integer(length(demographics_rows)),
      as.integer(length(map_capr_rows))
    )
  }
  map_ids <- covariate_map$covariate_id
  if (!is.numeric(map_ids) || anyNA(map_ids) ||
      any(!is.finite(map_ids)) || any(map_ids <= 0) ||
      any(map_ids != floor(map_ids))) {
    .nsaid_abort(
      "covariate_map covariate_id values must be finite positive distinct whole numbers."
    )
  }
  if (anyDuplicated(map_ids) > 0L) {
    duplicate_id <- map_ids[[anyDuplicated(map_ids)]]
    .nsaid_abort(
      "covariate_map covariate_id values must be distinct; duplicate covariate_id %s found.",
      .nsaid_display_value(duplicate_id)
    )
  }
  age_id <- map_ids[demographics_rows[[1L]]]
  capr_map <- covariate_map[map_capr_rows, , drop = FALSE]
  planned_ids <- c(age_id, capr_map$covariate_id)

  .nsaid_require_columns(
    covariates, c("rowId", "covariateId", "covariateValue"),
    "Ingested covariates"
  )
  covariate_row_id <- covariates$rowId
  covariate_id <- covariates$covariateId
  covariate_value <- covariates$covariateValue
  .nsaid_check_integer_key(
    covariate_row_id, "Ingested covariates rowId", unique = FALSE
  )
  if (!is.numeric(covariate_id) || anyNA(covariate_id) ||
      any(!is.finite(covariate_id)) ||
      any(covariate_id != floor(covariate_id))) {
    .nsaid_abort(
      "Covariate audit failed: covariateId must contain nonmissing whole numbers."
    )
  }
  duplicate_pair <- which(duplicated(data.frame(
    rowId = covariate_row_id, covariateId = covariate_id
  )))
  if (length(duplicate_pair) > 0L) {
    index <- duplicate_pair[[1L]]
    row_id <- covariate_row_id[[index]]
    .nsaid_abort(
      "Covariate audit failed: duplicate (rowId, covariateId) pair for subject %s (rowId %s, covariateId %s).",
      subject_for_row(row_id), .nsaid_display_value(row_id),
      .nsaid_display_value(covariate_id[[index]])
    )
  }
  covariate_canonical <- match(covariate_row_id, study_row_ids)
  unknown_covariate <- which(is.na(covariate_canonical))
  if (length(unknown_covariate) > 0L) {
    .nsaid_abort(
      "Covariate audit failed: covariate row references unknown study rowId %s.",
      .nsaid_display_value(covariate_row_id[[unknown_covariate[[1L]]]])
    )
  }
  covariate_subjects <- canonical_ids[covariate_canonical]
  if (!is.numeric(covariate_value)) {
    .nsaid_abort(
      "Covariate audit failed: covariateValue must contain numeric values."
    )
  }
  nonfinite_covariate <- which(!is.finite(covariate_value))
  if (length(nonfinite_covariate) > 0L) {
    index <- nonfinite_covariate[[1L]]
    cov_id <- covariate_id[[index]]
    capr_match <- which(capr_map$covariate_id == cov_id)
    value_label <- if (isTRUE(cov_id == age_id)) {
      "age covariate"
    } else if (length(capr_match) > 0L) {
      sprintf(
        "Capr covariate for node '%s'",
        as.character(capr_map$node[[capr_match[[1L]]]])
      )
    } else {
      "covariate"
    }
    .nsaid_abort(
      "Covariate audit failed: non-finite covariateValue %s for %s (covariateId %s) subject %s (rowId %s).",
      .nsaid_display_value(covariate_value[[index]]),
      value_label, .nsaid_display_value(cov_id),
      covariate_subjects[[index]],
      .nsaid_display_value(covariate_row_id[[index]])
    )
  }
  if (!isTRUE(allow_extra_covariates)) {
    bad_covariate_id <- which(!(covariate_id %in% planned_ids))
    if (length(bad_covariate_id) > 0L) {
      index <- bad_covariate_id[[1L]]
      planned_label <- paste(
        vapply(planned_ids, .nsaid_display_value, character(1)),
        collapse = ", "
      )
      .nsaid_abort(
        "Covariate audit failed: unexpected covariateId %s for subject %s (rowId %s); only planned DAG covariate IDs %s are allowed.",
        .nsaid_display_value(covariate_id[[index]]),
        covariate_subjects[[index]],
        .nsaid_display_value(covariate_row_id[[index]]),
        planned_label
      )
    }
  }
  age_rows <- which(covariate_id == age_id)
  age_match <- match(study_row_ids, covariate_row_id[age_rows])
  if (anyNA(age_match)) {
    index <- which(is.na(age_match))[[1L]]
    .nsaid_abort(
      "Covariate audit failed: missing age covariate %s for subject %s (rowId %s).",
      .nsaid_display_value(age_id), canonical_ids[[index]],
      .nsaid_display_value(study_row_ids[[index]])
    )
  }
  age_values <- covariate_value[age_rows[age_match]]
  bad_age <- which(!is.finite(age_values) | age_values <= 0)
  if (length(bad_age) > 0L) {
    index <- bad_age[[1L]]
    .nsaid_abort(
      "Covariate audit failed: age covariate %s must be finite and positive for subject %s (rowId %s); observed %s.",
      .nsaid_display_value(age_id), canonical_ids[[index]],
      .nsaid_display_value(study_row_ids[[index]]),
      .nsaid_display_value(age_values[[index]])
    )
  }
  for (k in seq_len(nrow(capr_map))) {
    capr_node <- capr_map$node[[k]]
    capr_id <- capr_map$covariate_id[[k]]
    capr_rows <- which(covariate_id == capr_id)
    if (length(capr_rows) == 0L) next
    bad_capr <- capr_rows[
      !is.finite(covariate_value[capr_rows]) |
        covariate_value[capr_rows] != 1
    ]
    if (length(bad_capr) > 0L) {
      index <- bad_capr[[1L]]
      .nsaid_abort(
        "Covariate audit failed: binary Capr covariate for node '%s' (covariateId %s) must equal 1 for subject %s (rowId %s); observed %s.",
        as.character(capr_node), .nsaid_display_value(capr_id),
        covariate_subjects[[index]],
        .nsaid_display_value(covariate_row_id[[index]]),
        .nsaid_display_value(covariate_value[[index]])
      )
    }
  }

  canonical_arm_id <- canonical$cohort_definition_id
  ingested_arm_id <- ifelse(as.numeric(ingested$treatment) == 1, 1L, 2L)
  arm_counts <- function(ids, keep = rep(TRUE, length(ids))) {
    as.integer(c(sum(ids == 1L & keep), sum(ids == 2L & keep)))
  }
  arm_summary <- data.frame(
    cohort_definition_id = c(1L, 2L),
    arm = c("celecoxib", "non_selective_nsaid"),
    n_prepared = arm_counts(canonical_arm_id),
    n_ingested = arm_counts(ingested_arm_id),
    n_zero_days_at_risk = arm_counts(canonical_arm_id, zero_days_mask),
    n_excluded_early_bleed = arm_counts(canonical_arm_id, early_bleed_mask),
    n_excluded_short_follow_up = arm_counts(
      canonical_arm_id, short_fu_mask
    ),
    n_at_risk = arm_counts(canonical_arm_id, retained_mask),
    n_events = arm_counts(
      canonical_arm_id, retained_mask & !is.na(event_day_all)
    ),
    n_prior_gi_bleed_at_risk = arm_counts(
      canonical_arm_id, retained_mask & canonical$prior_gi_bleed
    ),
    stringsAsFactors = FALSE
  )
  reconciled <- arm_summary$n_ingested ==
    arm_summary$n_at_risk +
      arm_summary$n_zero_days_at_risk +
      arm_summary$n_excluded_early_bleed +
      arm_summary$n_excluded_short_follow_up
  if (!isTRUE(all(reconciled))) {
    bad_arm <- which(is.na(reconciled) | !reconciled)[[1L]]
    .nsaid_abort(
      "Arm summary exclusion accounting does not reconcile for arm %s: n_ingested=%s, n_at_risk=%s, n_zero_days_at_risk=%s, n_excluded_early_bleed=%s, n_excluded_short_follow_up=%s.",
      .nsaid_display_value(arm_summary$cohort_definition_id[[bad_arm]]),
      .nsaid_display_value(arm_summary$n_ingested[[bad_arm]]),
      .nsaid_display_value(arm_summary$n_at_risk[[bad_arm]]),
      .nsaid_display_value(arm_summary$n_zero_days_at_risk[[bad_arm]]),
      .nsaid_display_value(arm_summary$n_excluded_early_bleed[[bad_arm]]),
      .nsaid_display_value(arm_summary$n_excluded_short_follow_up[[bad_arm]])
    )
  }

  zero_days_at_risk <- canonical[
    zero_days_mask, canonical_columns, drop = FALSE
  ]
  rownames(zero_days_at_risk) <- NULL
  excluded_canonical <- which(!retained_mask)
  exclusion_reason <- rep(NA_character_, length(excluded_canonical))
  if (length(excluded_canonical) > 0L) {
    exclusion_reason[zero_days_mask[excluded_canonical]] <-
      "zero_days_at_risk"
    exclusion_reason[early_bleed_mask[excluded_canonical]] <-
      "bleed_before_risk_start"
    exclusion_reason[short_fu_mask[excluded_canonical]] <-
      "follow_up_ended_before_risk_start"
    if (anyNA(exclusion_reason)) {
      missing_reason_index <- excluded_canonical[
        which(is.na(exclusion_reason))[[1L]]
      ]
      .nsaid_abort(
        "Excluded subject %s (rowId %s) has no mutually exclusive exclusion reason.",
        canonical_ids[[missing_reason_index]],
        .nsaid_display_value(study_row_ids[[missing_reason_index]])
      )
    }
  }
  excluded_before_risk_start <- canonical[
    excluded_canonical, canonical_columns, drop = FALSE
  ]
  excluded_before_risk_start$exclusion_reason <- exclusion_reason
  if (nrow(excluded_before_risk_start) > 0L) {
    excluded_order <- order(excluded_before_risk_start$person_id)
    excluded_before_risk_start <- excluded_before_risk_start[
      excluded_order, , drop = FALSE
    ]
  }
  rownames(excluded_before_risk_start) <- NULL
  list(
    arm_summary = arm_summary,
    zero_days_at_risk = zero_days_at_risk,
    excluded_before_risk_start = excluded_before_risk_start
  )
}

with_nsaid_study_population <- function(
    graph, db_path, run,
    follow_up_mode = c("on_treatment", "itt_365"),
    risk_window_start = 1L,
    extra_covariate_settings = NULL) {
  if (!is.function(run)) {
    .nsaid_abort("run must be a function accepting the study list.")
  }
  mode <- .nsaid_validate_follow_up_mode(follow_up_mode)
  spec <- .nsaid_follow_up_mode_spec(mode)
  risk_start <- .nsaid_validate_risk_window_start(risk_window_start)
  extra_settings <- .nsaid_normalize_extra_covariate_settings(
    extra_covariate_settings
  )
  allow_extra <- length(extra_settings) > 0L
  callback_entered <- FALSE
  missing_table_prefix <- paste0(
    "Required input table(s) are missing (do not exist): "
  )

  run_baseline <- function(baseline) {
    callback_entered <<- TRUE
    connection_details <- baseline$connection_details
    private_directory <- dirname(connection_details$server())
    old_options <- options(errorReportFileLocation = private_directory)
    on.exit(options(old_options), add = TRUE)

    stage_private_database <- function() {
      connection <- DatabaseConnector::connect(
        connectionDetails = connection_details
      )
      on.exit(
        DatabaseConnector::disconnect(connection = connection),
        add = TRUE
      )
      stage_nsaid_study_inputs(connection, follow_up_mode = mode)
    }
    canonical <- stage_private_database()

    covariate_settings <- c(baseline$covariate_settings, extra_settings)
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
    cohort_method_data <- CohortMethod::getDbCohortMethodData(
      connectionDetails = connection_details,
      cdmDatabaseSchema = "dag_study_cdm",
      tempEmulationSchema = NULL,
      targetId = 1L,
      comparatorId = 2L,
      outcomeIds = 3L,
      exposureDatabaseSchema = "results",
      exposureTable = spec$cohort_table_name,
      outcomeDatabaseSchema = "results",
      outcomeTable = "dag_gi_bleed_outcome",
      getDbCohortMethodDataArgs = get_args
    )
    on.exit(
      Andromeda::close(cohort_method_data),
      add = TRUE,
      after = FALSE
    )

    population_args <- CohortMethod::createCreateStudyPopulationArgs(
      removeSubjectsWithPriorOutcome = risk_start > 1L,
      priorOutcomeLookback = 0L,
      riskWindowStart = risk_start,
      startAnchor = "cohort start",
      riskWindowEnd = 0L,
      endAnchor = "cohort end",
      minDaysAtRisk = 1L,
      maxDaysAtRisk = 99999L,
      censorAtNewRiskWindow = FALSE
    )
    population <- CohortMethod::createStudyPopulation(
      cohortMethodData = cohort_method_data,
      outcomeId = 3L,
      createStudyPopulationArgs = population_args
    )
    audit <- audit_nsaid_study_population(
      canonical = canonical,
      cohort_method_data = cohort_method_data,
      population = population,
      covariate_map = baseline$covariate_map,
      risk_window_start = risk_start,
      allow_extra_covariates = allow_extra
    )
    study <- list(
      cohort_method_data = cohort_method_data,
      population = population,
      covariate_map = baseline$covariate_map,
      dag_covariate_settings = baseline$covariate_settings,
      arm_summary = audit$arm_summary,
      zero_days_at_risk = audit$zero_days_at_risk,
      excluded_before_risk_start = audit$excluded_before_risk_start,
      canonical = canonical,
      connection_details = connection_details,
      follow_up_mode = mode,
      risk_window_start = risk_start,
      cohort_table = spec$cohort_table_name,
      cdm_schema = "dag_study_cdm",
      results_schema = "results",
      outcome_table = "dag_gi_bleed_outcome",
      target_id = 1L,
      comparator_id = 2L,
      outcome_id = 3L
    )
    run(study)
  }

  tryCatch(
    with_dag_baseline_covariates(
      graph = graph,
      db_path = db_path,
      cohort_table = spec$cohort_table_name,
      run = run_baseline
    ),
    error = function(error) {
      message <- conditionMessage(error)
      is_stage2_missing <- startsWith(message, missing_table_prefix)
      missing_tables_text <- if (isTRUE(is_stage2_missing)) {
        substring(message, nchar(missing_table_prefix) + 1L)
      } else {
        ""
      }
      missing_cohort <- isTRUE(is_stage2_missing) && grepl(
        "(^|, )results\\.cohort_on_treatment(\\.|, |$)",
        missing_tables_text
      )
      if (!callback_entered && identical(mode, "on_treatment") &&
          isTRUE(missing_cohort)) {
        .nsaid_missing_on_treatment_abort("results.cohort_on_treatment")
      }
      stop(error)
    }
  )
}
