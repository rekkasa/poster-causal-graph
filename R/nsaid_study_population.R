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
    .nsaid_abort("%s contains duplicate key %s.", label, values[[duplicate[[1L]]]])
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

stage_nsaid_study_inputs <- function(con) {
  if (!inherits(con, "DBIConnection") || !isTRUE(DBI::dbIsValid(con))) {
    .nsaid_abort("stage_nsaid_study_inputs() requires an open DuckDB connection.")
  }
  integer_types <- c(
    "TINYINT", "SMALLINT", "INTEGER", "BIGINT", "HUGEINT",
    "UTINYINT", "USMALLINT", "UINTEGER", "UBIGINT", "UHUGEINT"
  )
  input_columns <- data.frame(
    table_name = c(rep("results.nsaid_follow_up", 14L),
                   rep("main.observation_period", 3L)),
    column_name = c(
      "person_id", "cohort_definition_id", "arm", "index_date", "age_years",
      "observation_end_date", "recorded_death_date",
      "available_follow_up_end_date", "recorded_gi_bleed_date",
      "follow_up_status", "prior_peptic_ulcer", "prior_gi_bleed",
      "prior_hypertension", "prior_cad", "person_id",
      "observation_period_start_date", "observation_period_end_date"
    ),
    type = c(
      "integer", "integer", "VARCHAR", "DATE", NA, "DATE", "DATE", "DATE",
      "DATE", "VARCHAR", NA, "BOOLEAN", NA, NA, "integer", "DATE", "DATE"
    ),
    stringsAsFactors = FALSE
  )
  column_info <- DBI::dbGetQuery(con, "
    SELECT lower(t.table_schema) || '.' || lower(t.table_name) AS table_name,
           lower(c.column_name) AS column_name,
           upper(c.data_type) AS data_type
    FROM information_schema.tables AS t
    LEFT JOIN information_schema.columns AS c
      ON lower(c.table_schema) = lower(t.table_schema)
     AND lower(c.table_name) = lower(t.table_name)
    WHERE (lower(t.table_schema) = 'results'
           AND lower(t.table_name) = 'nsaid_follow_up')
       OR (lower(t.table_schema) = 'main'
           AND lower(t.table_name) = 'observation_period')
  ")
  missing_tables <- setdiff(
    unique(input_columns$table_name), unique(column_info$table_name)
  )
  if (length(missing_tables) > 0L) {
    .nsaid_abort(
      "Required input table(s) are missing (do not exist): %s.",
      paste(missing_tables, collapse = ", ")
    )
  }
  for (table_name in unique(input_columns$table_name)) {
    info <- column_info[column_info$table_name == table_name, , drop = FALSE]
    spec <- input_columns[
      input_columns$table_name == table_name, , drop = FALSE
    ]
    missing_columns <- setdiff(spec$column_name, info$column_name)
    if (length(missing_columns) > 0L) {
      .nsaid_abort(
        "Required column(s) missing from %s: %s.",
        table_name, paste(missing_columns, collapse = ", ")
      )
    }
    typed <- spec[!is.na(spec$type), , drop = FALSE]
    for (row_index in seq_len(nrow(typed))) {
      column_name <- typed$column_name[[row_index]]
      expected_type <- typed$type[[row_index]]
      found_type <- info$data_type[info$column_name == column_name]
      type_ok <- if (identical(expected_type, "integer")) {
        found_type %in% integer_types
      } else {
        identical(found_type, expected_type)
      }
      if (length(found_type) != 1L || !isTRUE(type_ok)) {
        .nsaid_abort(
          "%s %s must have %s SQL type; found %s.",
          table_name, column_name,
          if (expected_type == "integer") "an integral" else expected_type,
          if (length(found_type) == 0L) "<missing>" else
            paste(found_type, collapse = ", ")
        )
      }
    }
  }

  date_issues <- DBI::dbGetQuery(con, "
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
               WHEN recorded_death_date IS NOT NULL
                 AND NOT isfinite(recorded_death_date)
                 THEN 'recorded_death_date is missing or nonfinite'
               WHEN recorded_gi_bleed_date IS NOT NULL
                 AND NOT isfinite(recorded_gi_bleed_date)
                 THEN 'recorded_gi_bleed_date is missing or nonfinite'
             END AS issue
      FROM results.nsaid_follow_up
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
                 THEN 'observation_period_end_date precedes observation_period_start_date'
             END AS issue
      FROM main.observation_period AS period
      WHERE EXISTS (
        SELECT 1 FROM results.cohort AS cohort
        WHERE cohort.subject_id = period.person_id
      )
    )
    SELECT table_name, person_id, issue
    FROM (
      SELECT 'results.nsaid_follow_up' AS table_name,
             CAST(person_id AS VARCHAR) AS person_id, issue
      FROM follow_up_invalid WHERE issue IS NOT NULL
      UNION ALL
      SELECT 'main.observation_period' AS table_name,
             CAST(person_id AS VARCHAR) AS person_id, issue
      FROM observation_invalid WHERE issue IS NOT NULL
    ) AS invalid
    ORDER BY table_name, person_id
    LIMIT 1
  ")
  if (nrow(date_issues) > 0L) {
    .nsaid_abort(
      "%s has invalid dates for subject %s: %s.",
      date_issues$table_name[[1L]], date_issues$person_id[[1L]],
      date_issues$issue[[1L]]
    )
  }

  validate_follow_up_rows(con, "results.nsaid_follow_up")

  prepared_mismatch <- DBI::dbGetQuery(con, "
    SELECT CAST(person_id AS VARCHAR) AS person_id, issue
    FROM (
      SELECT COALESCE(cohort.subject_id, follow_up.person_id) AS person_id,
             CASE
               WHEN cohort.subject_id IS NULL THEN 'missing from results.cohort'
               WHEN follow_up.person_id IS NULL
                 THEN 'missing from results.nsaid_follow_up'
               WHEN cohort.cohort_definition_id IS DISTINCT FROM
                    follow_up.cohort_definition_id
                 THEN 'cohort_definition_id mismatch'
               WHEN cohort.cohort_start_date IS DISTINCT FROM follow_up.index_date
                 THEN 'index_date mismatch'
               WHEN cohort.cohort_end_date IS DISTINCT FROM
                    follow_up.available_follow_up_end_date
                 THEN 'available_follow_up_end_date mismatch'
             END AS issue
      FROM results.cohort AS cohort
      FULL OUTER JOIN results.nsaid_follow_up AS follow_up
        ON cohort.subject_id = follow_up.person_id
    ) AS compared
    WHERE issue IS NOT NULL
    ORDER BY person_id
    LIMIT 1
  ")
  if (nrow(prepared_mismatch) > 0L) {
    .nsaid_abort(
      "Prepared-table mismatch between results.cohort and results.nsaid_follow_up for subject %s: %s.",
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

  spell_issue <- DBI::dbGetQuery(con, "
    WITH containing AS (
      SELECT
        follow_up.person_id,
        follow_up.index_date,
        follow_up.observation_end_date,
        COUNT(spell.spell_number) AS n_spells,
        MIN(spell.spell_start_date) AS spell_start_date,
        MAX(spell.spell_end_date) AS spell_end_date
      FROM results.nsaid_follow_up AS follow_up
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
  ")
  if (nrow(spell_issue) > 0L) {
    issue <- spell_issue$issue[[1L]]
    subject <- spell_issue$person_id[[1L]]
    message <- switch(
      issue,
      absent = sprintf(
        "Observation spell validation failed: no merged observation spell contains index date for subject %s.",
        subject
      ),
      multiple = sprintf(
        "Observation spell validation failed: multiple merged observation spells contain index date for subject %s.",
        subject
      ),
      late_start = sprintf(
        "Observation spell validation failed for subject %s: merged spell starts on %s, later than index - 365 days.",
        subject, spell_issue$spell_start_date[[1L]]
      ),
      end_mismatch = sprintf(
        "Observation spell validation failed for subject %s: merged spell ends on %s, not at canonical observation_end_date %s.",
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
  DBI::dbExecute(con, "
    CREATE TABLE dag_study_cdm.observation_period AS
    SELECT follow_up.person_id,
           spell.spell_start_date AS observation_period_start_date,
           spell.spell_end_date AS observation_period_end_date
    FROM results.nsaid_follow_up AS follow_up
    INNER JOIN observation_spells AS spell
      ON spell.person_id = follow_up.person_id
     AND spell.spell_start_date <= follow_up.index_date - 365
     AND spell.spell_end_date >= follow_up.index_date
     AND spell.spell_end_date = follow_up.observation_end_date
  ")
  staged_counts <- DBI::dbGetQuery(con, "
    SELECT (SELECT COUNT(*) FROM dag_study_cdm.observation_period) AS n_periods,
           (SELECT COUNT(*) FROM results.nsaid_follow_up) AS n_prepared
  ")
  if (as.numeric(staged_counts$n_periods[[1L]]) !=
      as.numeric(staged_counts$n_prepared[[1L]])) {
    .nsaid_abort(
      "Staged dag_study_cdm.observation_period must contain exactly one selected spell per prepared subject."
    )
  }

  DBI::dbExecute(con, "
    CREATE TABLE results.dag_gi_bleed_outcome (
      cohort_definition_id BIGINT NOT NULL,
      subject_id BIGINT NOT NULL,
      cohort_start_date DATE NOT NULL,
      cohort_end_date DATE NOT NULL
    )
  ")
  DBI::dbExecute(con, "
    INSERT INTO results.dag_gi_bleed_outcome (
      cohort_definition_id, subject_id, cohort_start_date, cohort_end_date
    )
    SELECT CAST(3 AS BIGINT), person_id, recorded_gi_bleed_date,
           recorded_gi_bleed_date
    FROM results.nsaid_follow_up
    WHERE recorded_gi_bleed_date IS NOT NULL
  ")

  canonical <- DBI::dbGetQuery(con, "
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
    FROM results.nsaid_follow_up AS follow_up
    INNER JOIN dag_study_cdm.observation_period AS observation
      ON observation.person_id = follow_up.person_id
    ORDER BY CAST(follow_up.person_id AS VARCHAR)
  ")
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
  canonical
}

audit_nsaid_study_population <- function(
    canonical, cohort_method_data, population, covariate_map) {
  if (!inherits(cohort_method_data, "CohortMethodData")) {
    .nsaid_abort("cohort_method_data must be a CohortMethodData object.")
  }
  .nsaid_require_columns(
    canonical,
    c("person_id", "cohort_definition_id", "arm", "follow_up_status",
      "prior_gi_bleed", "index_date", "spell_start_date",
      "observation_end_date", "available_follow_up_end_date",
      "recorded_death_date", "recorded_gi_bleed_date"),
    "Canonical snapshot"
  )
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

  .nsaid_require_columns(
    population,
    c("rowId", "treatment", "cohortStartDate", "riskStart", "riskEnd",
      "outcomeCount", "timeAtRisk", "daysToEvent", "survivalTime"),
    "Population"
  )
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
  positive_canonical <- which(
    canonical$available_follow_up_end_date > canonical$index_date
  )
  expected_retained_ids <- study_row_ids[positive_canonical]
  missing_retained <- which(!(expected_retained_ids %in% population_row_id))
  if (length(missing_retained) > 0L) {
    index <- positive_canonical[[missing_retained[[1L]]]]
    .nsaid_abort(
      "Population parity failed: subject %s (rowId %s) has positive follow-up but is missing from the population.",
      canonical_ids[[index]], .nsaid_display_value(study_row_ids[[index]])
    )
  }
  extra_population <- which(!(population_row_id %in% expected_retained_ids))
  if (length(extra_population) > 0L) {
    index <- extra_population[[1L]]
    canonical_index <- population_canonical[[index]]
    reason <- if (
      canonical$available_follow_up_end_date[[canonical_index]] ==
        canonical$index_date[[canonical_index]]
    ) "was retained with zero days at risk" else
      "was retained without positive follow-up"
    .nsaid_abort(
      "Population parity failed: subject %s (rowId %s) %s (available_follow_up_end_date %s, index_date %s).",
      canonical_ids[[canonical_index]],
      .nsaid_display_value(population_row_id[[index]]), reason,
      .nsaid_display_value(
        canonical$available_follow_up_end_date[[canonical_index]]
      ),
      .nsaid_display_value(canonical$index_date[[canonical_index]])
    )
  }
  excluded_canonical <- which(!(study_row_ids %in% population_row_id))
  if (length(excluded_canonical) > 0L) {
    bad_excluded <- excluded_canonical[
      canonical$available_follow_up_end_date[excluded_canonical] !=
        canonical$index_date[excluded_canonical] |
        !is.na(canonical$recorded_gi_bleed_date[excluded_canonical])
    ]
    if (length(bad_excluded) > 0L) {
      index <- bad_excluded[[1L]]
      reason <- if (!is.na(canonical$recorded_gi_bleed_date[[index]])) {
        "has a recorded bleed"
      } else {
        "does not have available_follow_up_end_date equal to index_date"
      }
      .nsaid_abort(
        "Population parity failed: excluded subject %s (rowId %s) %s.",
        canonical_ids[[index]],
        .nsaid_display_value(study_row_ids[[index]]), reason
      )
    }
  }

  retained_canonical <- population_canonical
  retained_subjects <- canonical_ids[retained_canonical]
  risk_days <- as.integer(
    canonical$available_follow_up_end_date[retained_canonical] -
      canonical$index_date[retained_canonical]
  )
  retained_event <- !is.na(
    canonical$recorded_gi_bleed_date[retained_canonical]
  )
  event_day <- as.integer(
    canonical$recorded_gi_bleed_date[retained_canonical] -
      canonical$index_date[retained_canonical]
  )
  event_day[!retained_event] <- NA_integer_
  expected_population <- data.frame(
    rowId = study_row_ids[retained_canonical],
    treatment = expected_treatment[retained_canonical],
    cohortStartDate = canonical$index_date[retained_canonical],
    riskStart = rep(1, length(retained_canonical)),
    riskEnd = risk_days,
    outcomeCount = ifelse(retained_event, 1, 0),
    timeAtRisk = risk_days,
    daysToEvent = event_day,
    survivalTime = ifelse(retained_event, event_day, risk_days)
  )
  .nsaid_compare_records(
    as.data.frame(population)[, names(expected_population), drop = FALSE],
    expected_population, "Population", retained_subjects,
    population_row_id, na_equal = "daysToEvent"
  )

  if (!all(c("covariate_id", "binding_type") %in% names(covariate_map)) ||
      sum(covariate_map$binding_type == "demographics") != 1L ||
      sum(covariate_map$binding_type == "capr") != 1L) {
    .nsaid_abort(
      "covariate_map must contain one demographics row and one Capr row."
    )
  }
  age_id <- as.integer(covariate_map$covariate_id[
    covariate_map$binding_type == "demographics"
  ])
  ulcer_id <- as.integer(covariate_map$covariate_id[
    covariate_map$binding_type == "capr"
  ])
  planned_ids <- c(age_id, ulcer_id)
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
  unknown_covariate <- which(is.na(match(covariate_row_id, study_row_ids)))
  if (length(unknown_covariate) > 0L) {
    .nsaid_abort(
      "Covariate audit failed: covariate row references unknown study rowId %s.",
      .nsaid_display_value(covariate_row_id[[unknown_covariate[[1L]]]])
    )
  }
  covariate_subjects <- canonical_ids[match(covariate_row_id, study_row_ids)]
  bad_covariate_id <- which(!(covariate_id %in% planned_ids))
  if (length(bad_covariate_id) > 0L) {
    index <- bad_covariate_id[[1L]]
    .nsaid_abort(
      "Covariate audit failed: unexpected covariateId %s for subject %s (rowId %s); only planned IDs %s and %s are allowed.",
      .nsaid_display_value(covariate_id[[index]]),
      covariate_subjects[[index]],
      .nsaid_display_value(covariate_row_id[[index]]),
      .nsaid_display_value(age_id), .nsaid_display_value(ulcer_id)
    )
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
  bad_age <- which(!is.finite(covariate_value[age_rows[age_match]]))
  if (length(bad_age) > 0L) {
    index <- bad_age[[1L]]
    .nsaid_abort(
      "Covariate audit failed: age covariate %s is missing or nonfinite for subject %s (rowId %s).",
      .nsaid_display_value(age_id), canonical_ids[[index]],
      .nsaid_display_value(study_row_ids[[index]])
    )
  }
  ulcer_rows <- which(covariate_id == ulcer_id)
  bad_ulcer <- ulcer_rows[
    !is.finite(covariate_value[ulcer_rows]) |
      covariate_value[ulcer_rows] != 1
  ]
  if (length(bad_ulcer) > 0L) {
    index <- bad_ulcer[[1L]]
    .nsaid_abort(
      "Covariate audit failed: ulcer covariate %s must have value 1 for subject %s (rowId %s); observed %s.",
      .nsaid_display_value(ulcer_id), covariate_subjects[[index]],
      .nsaid_display_value(covariate_row_id[[index]]),
      .nsaid_display_value(covariate_value[[index]])
    )
  }

  ingested_arm_id <- ifelse(as.numeric(ingested$treatment) == 1, 1L, 2L)
  retained_arm_id <- canonical$cohort_definition_id[retained_canonical]
  retained_prior_gi_bleed <- canonical$prior_gi_bleed[retained_canonical]
  zero_days_canonical <- which(
    canonical$available_follow_up_end_date == canonical$index_date
  )
  arm_counts <- function(ids, keep = rep(TRUE, length(ids))) {
    as.integer(c(sum(ids == 1L & keep), sum(ids == 2L & keep)))
  }
  arm_summary <- data.frame(
    cohort_definition_id = c(1L, 2L),
    arm = c("celecoxib", "non_selective_nsaid"),
    n_prepared = arm_counts(canonical$cohort_definition_id),
    n_ingested = arm_counts(ingested_arm_id),
    n_zero_days_at_risk = arm_counts(
      canonical$cohort_definition_id,
      seq_len(nrow(canonical)) %in% zero_days_canonical
    ),
    n_at_risk = arm_counts(retained_arm_id),
    n_events = arm_counts(retained_arm_id, retained_event),
    n_prior_gi_bleed_at_risk = arm_counts(
      retained_arm_id, retained_prior_gi_bleed
    ),
    stringsAsFactors = FALSE
  )
  zero_days_at_risk <- canonical[zero_days_canonical, , drop = FALSE]
  rownames(zero_days_at_risk) <- NULL
  list(
    arm_summary = arm_summary,
    zero_days_at_risk = zero_days_at_risk
  )
}

with_nsaid_study_population <- function(graph, db_path, run) {
  if (!is.function(run)) {
    .nsaid_abort("run must be a function accepting the study list.")
  }
  with_dag_baseline_covariates(graph, db_path, function(baseline) {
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
      stage_nsaid_study_inputs(connection)
    }
    canonical <- stage_private_database()

    get_args <- CohortMethod::createGetDbCohortMethodDataArgs(
      removeDuplicateSubjects = "keep all",
      firstExposureOnly = FALSE,
      washoutPeriod = 0L,
      restrictToCommonPeriod = FALSE,
      maxCohortSize = 0L,
      studyStartDate = "",
      studyEndDate = "",
      covariateSettings = baseline$covariate_settings
    )
    cohort_method_data <- CohortMethod::getDbCohortMethodData(
      connectionDetails = connection_details,
      cdmDatabaseSchema = "dag_study_cdm",
      tempEmulationSchema = NULL,
      targetId = 1L,
      comparatorId = 2L,
      outcomeIds = 3L,
      exposureDatabaseSchema = "results",
      exposureTable = "cohort",
      outcomeDatabaseSchema = "results",
      outcomeTable = "dag_gi_bleed_outcome",
      getDbCohortMethodDataArgs = get_args
    )
    on.exit(
      Andromeda::close(cohort_method_data),
      add = TRUE, after = FALSE
    )

    population_args <- CohortMethod::createCreateStudyPopulationArgs(
      removeSubjectsWithPriorOutcome = FALSE,
      riskWindowStart = 1L,
      startAnchor = "cohort start",
      riskWindowEnd = 0L,
      endAnchor = "cohort end",
      minDaysAtRisk = 1L,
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
      covariate_map = baseline$covariate_map
    )
    study <- list(
      cohort_method_data = cohort_method_data,
      population = population,
      covariate_map = baseline$covariate_map,
      arm_summary = audit$arm_summary,
      zero_days_at_risk = audit$zero_days_at_risk
    )
    run(study)
  })
}
