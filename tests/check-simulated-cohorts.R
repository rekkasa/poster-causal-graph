#!/usr/bin/env Rscript
#
# Independent acceptance checks for the recorded-cohort generator.
# Run from the restored project root with:
#   Rscript tests/check-simulated-cohorts.R

source("scripts/generate_simulated_cohorts.R")

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

expect_error <- function(expression, pattern, message) {
  error <- tryCatch(
    {
      force(expression)
      NULL
    },
    error = function(condition) condition
  )
  if (is.null(error)) {
    stop(message, call. = FALSE)
  }
  if (!grepl(pattern, conditionMessage(error))) {
    stop(
      paste0(
        message,
        " Observed error: ",
        conditionMessage(error)
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

expect_error_containing <- function(expression, patterns, message) {
  error <- tryCatch(
    {
      force(expression)
      NULL
    },
    error = function(condition) condition
  )
  if (is.null(error)) {
    stop(message, call. = FALSE)
  }
  error_text <- conditionMessage(error)
  for (pattern in patterns) {
    if (!grepl(pattern, error_text, fixed = TRUE)) {
      stop(
        paste0(
          message,
          " Observed error: ",
          error_text
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

assert_not_raw_identifier_error <- function(error_text, message) {
  raw_error_patterns <- c(
    "missing value where TRUE/FALSE needed",
    "Conversion Error",
    "Could not convert",
    "could not convert",
    "Binder Error",
    "Invalid Input Error",
    "Failed to cast",
    "rapi_execute",
    "Error type:",
    "LINE 1:"
  )
  for (pattern in raw_error_patterns) {
    if (grepl(
      pattern = pattern,
      x = error_text,
      fixed = TRUE
    )) {
      stop(
        paste0(
          message,
          " Observed raw or opaque error: ",
          error_text
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

expect_descriptive_identifier_validation_error <- function(
    expression,
    table_name,
    column_name,
    allowed_values_text,
    message) {
  error <- tryCatch(
    {
      force(expression)
      NULL
    },
    error = function(condition) condition
  )
  if (is.null(error)) {
    stop(message, call. = FALSE)
  }
  error_text <- conditionMessage(error)
  assert_not_raw_identifier_error(
    error_text = error_text,
    message = message
  )
  expected_patterns <- c(
    paste0(
      "Invalid ",
      column_name,
      " identifier value(s) in ",
      table_name,
      " (1 row(s))"
    ),
    paste0(
      column_name,
      " must not be NULL or missing and must match one of: ",
      allowed_values_text
    )
  )
  for (pattern in expected_patterns) {
    if (!grepl(pattern = pattern, x = error_text, fixed = TRUE)) {
      stop(
        paste0(
          message,
          " Error must contain identifier-validation wording '",
          pattern,
          "'; observed: ",
          error_text
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

expect_arm_cohort_disagreement_error <- function(
    expression,
    table_name,
    message) {
  error <- tryCatch(
    {
      force(expression)
      NULL
    },
    error = function(condition) condition
  )
  if (is.null(error)) {
    stop(message, call. = FALSE)
  }
  error_text <- conditionMessage(error)
  assert_not_raw_identifier_error(
    error_text = error_text,
    message = message
  )
  expected_patterns <- c(
    paste0(
      "Arm and cohort identifiers disagree in ",
      table_name,
      " (1 row(s))"
    ),
    "celecoxib requires cohort_definition_id 1",
    "non_selective_nsaid requires cohort_definition_id 2"
  )
  for (pattern in expected_patterns) {
    if (!grepl(pattern = pattern, x = error_text, fixed = TRUE)) {
      stop(
        paste0(
          message,
          " Error must contain disagreement wording '",
          pattern,
          "'; observed: ",
          error_text
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

assert_numeric_equal <- function(actual, expected, message) {
  if (!isTRUE(all.equal(actual, expected, tolerance = 1e-12))) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

assert_dates_equal <- function(actual, expected, message) {
  actual_date <- as.Date(actual)
  expected_date <- as.Date(expected)
  if (!identical(actual_date, expected_date)) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

calendar_start <- as.Date("2018-01-01")
calendar_end <- as.Date("2024-01-01")
frozen_calendar_start <- as.Date("2016-01-01")
frozen_calendar_end <- as.Date("2024-12-31")
base_date <- as.Date("2020-06-01")
long_observation_start <- as.Date("2015-01-01")
long_observation_end <- as.Date("2025-01-01")
default_birth_date <- as.Date("1980-01-01")

date_text <- function(value) {
  format(value, "%Y-%m-%d")
}

new_fixture_connection <- function() {
  con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = ":memory:"
  )
  DBI::dbExecute(
    conn = con,
    statement = "CREATE SCHEMA results"
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.person (
      person_id BIGINT NOT NULL,
      gender_concept_id INTEGER,
      birth_datetime TIMESTAMP
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.observation_period (
      person_id BIGINT NOT NULL,
      observation_period_start_date DATE NOT NULL,
      observation_period_end_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.condition_occurrence (
      person_id BIGINT NOT NULL,
      condition_concept_id INTEGER NOT NULL,
      condition_start_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.drug_exposure (
      person_id BIGINT NOT NULL,
      drug_concept_id INTEGER NOT NULL,
      drug_exposure_start_date DATE NOT NULL,
      drug_exposure_end_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.drug_strength (
      drug_concept_id INTEGER NOT NULL,
      ingredient_concept_id INTEGER NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.concept_ancestor (
      ancestor_concept_id INTEGER NOT NULL,
      descendant_concept_id INTEGER NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.death (
      person_id BIGINT NOT NULL,
      death_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE results.cohort (
      cohort_definition_id BIGINT NOT NULL,
      subject_id BIGINT NOT NULL,
      cohort_start_date DATE NOT NULL,
      cohort_end_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE results.cohort_definition (
      cohort_definition_id BIGINT NOT NULL,
      cohort_definition_name VARCHAR NOT NULL,
      cohort_definition_description VARCHAR,
      definition_type_concept_id INTEGER NOT NULL,
      cohort_definition_syntax VARCHAR,
      subject_concept_id INTEGER NOT NULL,
      cohort_initiation_date DATE
    )
    "
  )
  con
}

add_person <- function(con, person_id, gender_concept_id = 8532L,
                       birth_date = default_birth_date) {
  birth_text <- paste0(date_text(birth_date), " 00:00:00")
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.person (
        person_id,
        gender_concept_id,
        birth_datetime
      )
      VALUES (?, ?, CAST(? AS TIMESTAMP))
    ",
    params = list(
      as.integer(person_id),
      as.integer(gender_concept_id),
      birth_text
    )
  )
  invisible(NULL)
}

add_observation_period <- function(con, person_id, start_date, end_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.observation_period (
        person_id,
        observation_period_start_date,
        observation_period_end_date
      )
      VALUES (?, CAST(? AS DATE), CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      date_text(start_date),
      date_text(end_date)
    )
  )
  invisible(NULL)
}

add_condition <- function(con, person_id, concept_id, condition_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.condition_occurrence (
        person_id,
        condition_concept_id,
        condition_start_date
      )
      VALUES (?, ?, CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      as.integer(concept_id),
      date_text(condition_date)
    )
  )
  invisible(NULL)
}

add_drug <- function(con, person_id, drug_concept_id, start_date,
                     end_date = start_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.drug_exposure (
        person_id,
        drug_concept_id,
        drug_exposure_start_date,
        drug_exposure_end_date
      )
      VALUES (?, ?, CAST(? AS DATE), CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      as.integer(drug_concept_id),
      date_text(start_date),
      date_text(end_date)
    )
  )
  invisible(NULL)
}

add_death <- function(con, person_id, death_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.death (person_id, death_date)
      VALUES (?, CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      date_text(death_date)
    )
  )
  invisible(NULL)
}

add_vocab_anchors <- function(con) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.drug_strength (
        drug_concept_id,
        ingredient_concept_id
      )
      VALUES
        (19029025, 1118084),
        (40162359, 1124300),
        (19019273, 1115008)
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.concept_ancestor (
        ancestor_concept_id,
        descendant_concept_id
      )
      VALUES
        (1118084, 19029025),
        (1177480, 19019072)
    "
  )
  invisible(NULL)
}

add_standard_person <- function(con, person_id, drug_concept_id,
                                index_date = base_date,
                                birth_date = default_birth_date,
                                gender_concept_id = 8532L,
                                observation_start = long_observation_start,
                                observation_end = long_observation_end,
                                oa_date = index_date - 10L,
                                drug_end_date = index_date) {
  add_person(
    con = con,
    person_id = person_id,
    gender_concept_id = gender_concept_id,
    birth_date = birth_date
  )
  add_observation_period(
    con = con,
    person_id = person_id,
    start_date = observation_start,
    end_date = observation_end
  )
  add_condition(
    con = con,
    person_id = person_id,
    concept_id = 80180L,
    condition_date = oa_date
  )
  add_drug(
    con = con,
    person_id = person_id,
    drug_concept_id = drug_concept_id,
    start_date = index_date,
    end_date = drug_end_date
  )
  invisible(NULL)
}

results_table_exists <- function(con, table_name) {
  rows <- DBI::dbGetQuery(
    conn = con,
    statement = "
      SELECT COUNT(*) AS n
      FROM information_schema.tables
      WHERE lower(table_schema) = 'results'
        AND lower(table_name) = lower(?)
    ",
    params = list(table_name)
  )
  as.numeric(rows$n[[1L]]) > 0
}

assert_results_empty_state <- function(
    con,
    present_tables = character(0),
    message) {
  for (table_name in c(
    "nsaid_follow_up",
    "nsaid_on_treatment",
    "cohort_on_treatment"
  )) {
    exists_now <- results_table_exists(
      con = con,
      table_name = table_name
    )
    expected_exists <- table_name %in% present_tables
    assert_true(
      identical(exists_now, expected_exists),
      paste0(
        message,
        " Unexpected table existence for results.",
        table_name,
        "."
      )
    )
  }
  counts <- DBI::dbGetQuery(
    conn = con,
    statement = "
      SELECT
        (SELECT COUNT(*) FROM results.cohort) AS cohort_rows,
        (SELECT COUNT(*) FROM results.cohort_definition) AS definition_rows
    "
  )
  assert_true(
    as.numeric(counts$cohort_rows[[1L]]) == 0 &&
      as.numeric(counts$definition_rows[[1L]]) == 0,
    message
  )
  invisible(TRUE)
}

create_on_treatment_rows_table <- function(
    con,
    table_name = "recorded_on_treatment",
    temporary = TRUE,
    cohort_definition_type = "BIGINT",
    arm_type = "VARCHAR") {
  create_prefix <- if (temporary) {
    "CREATE OR REPLACE TEMP TABLE"
  } else {
    "CREATE OR REPLACE TABLE"
  }
  DBI::dbExecute(
    conn = con,
    statement = paste0(
      create_prefix, " ", table_name, " (
        person_id BIGINT,
        cohort_definition_id ", cohort_definition_type, ",
        arm ", arm_type, ",
        index_date DATE,
        age_years DOUBLE,
        gender_concept_id INTEGER,
        observation_end_date DATE,
        recorded_death_date DATE,
        first_era_end_date DATE,
        available_follow_up_end_date DATE,
        recorded_gi_bleed_date DATE,
        follow_up_status VARCHAR,
        prior_peptic_ulcer BOOLEAN,
        prior_gi_bleed BOOLEAN,
        prior_hypertension BOOLEAN,
        prior_cad BOOLEAN
      )"
    )
  )
  invisible(NULL)
}

create_nullable_cohort_rows_table <- function(
    con,
    table_name,
    cohort_definition_type = "BIGINT") {
  DBI::dbExecute(
    conn = con,
    statement = paste0(
      "CREATE OR REPLACE TABLE ",
      table_name,
      " (
        cohort_definition_id ", cohort_definition_type, ",
        subject_id BIGINT,
        cohort_start_date DATE,
        cohort_end_date DATE
      )"
    )
  )
  invisible(NULL)
}

replace_cohort_rows_with_identifier <- function(
    con,
    table_name,
    subject_id,
    start_date,
    end_date,
    cohort_definition_type = "BIGINT",
    cohort_definition_sql = "NULL") {
  invisible(DBI::dbExecute(
    conn = con,
    statement = paste0("DROP TABLE ", table_name)
  ))
  create_nullable_cohort_rows_table(
    con = con,
    table_name = table_name,
    cohort_definition_type = cohort_definition_type
  )
  DBI::dbExecute(
    conn = con,
    statement = paste0(
      "INSERT INTO ",
      table_name,
      " VALUES (",
      cohort_definition_sql,
      ", ",
      as.integer(subject_id),
      ", CAST('",
      date_text(start_date),
      "' AS DATE), CAST('",
      date_text(end_date),
      "' AS DATE))"
    )
  )
  invisible(NULL)
}

replace_cohort_rows_with_null_identifier <- function(
    con,
    table_name,
    subject_id,
    start_date,
    end_date) {
  replace_cohort_rows_with_identifier(
    con = con,
    table_name = table_name,
    subject_id = subject_id,
    start_date = start_date,
    end_date = end_date,
    cohort_definition_type = "BIGINT",
    cohort_definition_sql = "NULL"
  )
}

replace_on_treatment_with_identifier_row <- function(
    con,
    person_id,
    cohort_definition_type = "BIGINT",
    cohort_definition_sql = "1",
    arm_type = "VARCHAR",
    arm_sql = "'celecoxib'") {
  invisible(DBI::dbExecute(
    conn = con,
    statement = "DROP TABLE results.nsaid_on_treatment"
  ))
  create_on_treatment_rows_table(
    con = con,
    table_name = "results.nsaid_on_treatment",
    temporary = FALSE,
    cohort_definition_type = cohort_definition_type,
    arm_type = arm_type
  )
  DBI::dbExecute(
    conn = con,
    statement = paste0(
      "INSERT INTO results.nsaid_on_treatment (
        person_id,
        cohort_definition_id,
        arm,
        index_date,
        age_years,
        gender_concept_id,
        observation_end_date,
        recorded_death_date,
        first_era_end_date,
        available_follow_up_end_date,
        recorded_gi_bleed_date,
        follow_up_status,
        prior_peptic_ulcer,
        prior_gi_bleed,
        prior_hypertension,
        prior_cad
      )
      VALUES (",
      as.integer(person_id),
      ", ",
      cohort_definition_sql,
      ", ",
      arm_sql,
      ", DATE '2020-06-01', 40.0, 8532, DATE '2025-01-01', NULL, ",
      "DATE '2020-06-01', DATE '2020-06-01', NULL, ",
      "'treatment_ended_without_recorded_event', ",
      "FALSE, FALSE, FALSE, FALSE)"
    )
  )
  invisible(NULL)
}

replace_on_treatment_with_null_identifier_row <- function(
    con,
    person_id,
    null_arm = FALSE,
    null_cohort_definition_id = FALSE) {
  arm_sql <- if (null_arm) "NULL" else "'celecoxib'"
  cohort_id_sql <- if (null_cohort_definition_id) "NULL" else "1"
  replace_on_treatment_with_identifier_row(
    con = con,
    person_id = person_id,
    cohort_definition_type = "BIGINT",
    cohort_definition_sql = cohort_id_sql,
    arm_type = "VARCHAR",
    arm_sql = arm_sql
  )
}

replace_follow_up_with_identifier_row <- function(
    con,
    person_id,
    cohort_definition_type = "BIGINT",
    cohort_definition_sql = "1",
    arm_type = "VARCHAR",
    arm_sql = "'celecoxib'") {
  invisible(DBI::dbExecute(
    conn = con,
    statement = "DROP TABLE results.nsaid_follow_up"
  ))
  DBI::dbExecute(
    conn = con,
    statement = paste0(
      "CREATE OR REPLACE TABLE results.nsaid_follow_up (
        person_id BIGINT,
        cohort_definition_id ", cohort_definition_type, ",
        arm ", arm_type, ",
        index_date DATE,
        age_years DOUBLE,
        gender_concept_id INTEGER,
        observation_end_date DATE,
        recorded_death_date DATE,
        available_follow_up_end_date DATE,
        recorded_gi_bleed_date DATE,
        follow_up_status VARCHAR,
        prior_peptic_ulcer BOOLEAN,
        prior_gi_bleed BOOLEAN,
        prior_hypertension BOOLEAN,
        prior_cad BOOLEAN
      )"
    )
  )
  DBI::dbExecute(
    conn = con,
    statement = paste0(
      "INSERT INTO results.nsaid_follow_up (
        person_id,
        cohort_definition_id,
        arm,
        index_date,
        age_years,
        gender_concept_id,
        observation_end_date,
        recorded_death_date,
        available_follow_up_end_date,
        recorded_gi_bleed_date,
        follow_up_status,
        prior_peptic_ulcer,
        prior_gi_bleed,
        prior_hypertension,
        prior_cad
      )
      VALUES (",
      as.integer(person_id),
      ", ",
      cohort_definition_sql,
      ", ",
      arm_sql,
      ", DATE '2020-06-01', 40.0, 8532, DATE '2025-01-01', NULL, ",
      "DATE '2021-06-01', NULL, ",
      "'completed_without_recorded_event', ",
      "FALSE, FALSE, FALSE, FALSE)"
    )
  )
  invisible(NULL)
}

replace_follow_up_with_null_identifier_row <- function(
    con,
    person_id,
    null_arm = FALSE,
    null_cohort_definition_id = FALSE) {
  arm_sql <- if (null_arm) "NULL" else "'celecoxib'"
  cohort_id_sql <- if (null_cohort_definition_id) "NULL" else "1"
  replace_follow_up_with_identifier_row(
    con = con,
    person_id = person_id,
    cohort_definition_type = "BIGINT",
    cohort_definition_sql = cohort_id_sql,
    arm_type = "VARCHAR",
    arm_sql = arm_sql
  )
}

result_table_columns <- function(con, table_name) {
  DBI::dbGetQuery(
    conn = con,
    statement = "
      SELECT
        column_name,
        data_type,
        is_nullable,
        column_default
      FROM information_schema.columns
      WHERE lower(table_schema) = 'results'
        AND lower(table_name) = lower(?)
      ORDER BY ordinal_position
    ",
    params = list(table_name)
  )
}

snapshot_result_table_definition <- function(con, table_name) {
  assert_true(
    results_table_exists(con = con, table_name = table_name),
    paste0("results.", table_name, " must exist for snapshotting.")
  )
  columns <- result_table_columns(
    con = con,
    table_name = table_name
  )
  constraints <- DBI::dbGetQuery(
    conn = con,
    statement = "
      SELECT
        constraint_index,
        constraint_type,
        constraint_text,
        expression,
        constraint_column_indexes,
        constraint_column_names,
        constraint_name
      FROM duckdb_constraints()
      WHERE lower(schema_name) = 'results'
        AND lower(table_name) = lower(?)
      ORDER BY constraint_index
    ",
    params = list(table_name)
  )
  rows <- DBI::dbGetQuery(
    conn = con,
    statement = paste0(
      "SELECT COUNT(*) AS n FROM results.",
      table_name
    )
  )
  list(
    columns = columns,
    constraints = constraints,
    row_count = as.numeric(rows$n[[1L]])
  )
}

create_preexisting_empty_derived_tables <- function(con) {
  statements <- c(
    "
    CREATE TABLE results.nsaid_follow_up (
      person_id BIGINT NOT NULL,
      sentinel_column VARCHAR DEFAULT 'follow_up_sentinel',
      CONSTRAINT sentinel_nsaid_follow_up_check CHECK (person_id > 0)
    )
    ",
    "
    CREATE TABLE results.nsaid_on_treatment (
      person_id BIGINT NOT NULL,
      sentinel_column VARCHAR DEFAULT 'on_treatment_sentinel',
      CONSTRAINT sentinel_nsaid_on_treatment_check CHECK (person_id > 0)
    )
    ",
    "
    CREATE TABLE results.cohort_on_treatment (
      subject_id BIGINT NOT NULL,
      sentinel_column VARCHAR DEFAULT 'cohort_on_treatment_sentinel',
      CONSTRAINT sentinel_cohort_on_treatment_check CHECK (subject_id > 0)
    )
    "
  )
  for (statement in statements) {
    invisible(DBI::dbExecute(conn = con, statement = statement))
  }
  invisible(NULL)
}

expected_replacement_result_columns <- function(table_name) {
  follow_up_names <- c(
    "person_id",
    "cohort_definition_id",
    "arm",
    "index_date",
    "age_years",
    "gender_concept_id",
    "observation_end_date",
    "recorded_death_date",
    "available_follow_up_end_date",
    "recorded_gi_bleed_date",
    "follow_up_status",
    "prior_peptic_ulcer",
    "prior_gi_bleed",
    "prior_hypertension",
    "prior_cad"
  )
  follow_up_types <- c(
    "BIGINT",
    "BIGINT",
    "VARCHAR",
    "DATE",
    "DOUBLE",
    "INTEGER",
    "DATE",
    "DATE",
    "DATE",
    "DATE",
    "VARCHAR",
    "BOOLEAN",
    "BOOLEAN",
    "BOOLEAN",
    "BOOLEAN"
  )
  follow_up_nullable <- c(
    "NO",
    "NO",
    "NO",
    "NO",
    "NO",
    "YES",
    "NO",
    "YES",
    "NO",
    "YES",
    "NO",
    "NO",
    "NO",
    "NO",
    "NO"
  )
  spec <- if (table_name == "nsaid_follow_up") {
    list(
      names = follow_up_names,
      types = follow_up_types,
      nullable = follow_up_nullable
    )
  } else if (table_name == "nsaid_on_treatment") {
    list(
      names = append(
        x = follow_up_names,
        values = "first_era_end_date",
        after = 8L
      ),
      types = append(
        x = follow_up_types,
        values = "DATE",
        after = 8L
      ),
      nullable = append(
        x = follow_up_nullable,
        values = "NO",
        after = 8L
      )
    )
  } else if (table_name == "cohort_on_treatment") {
    list(
      names = c(
        "cohort_definition_id",
        "subject_id",
        "cohort_start_date",
        "cohort_end_date"
      ),
      types = c("BIGINT", "BIGINT", "DATE", "DATE"),
      nullable = c("NO", "NO", "NO", "NO")
    )
  } else {
    stop_with(
      paste0("Unknown expected replacement table: ", table_name, ".")
    )
  }
  data.frame(
    column_name = spec$names,
    data_type = spec$types,
    is_nullable = spec$nullable,
    column_default = rep(NA_character_, length(spec$names)),
    stringsAsFactors = FALSE
  )
}

assert_replacement_result_tables_ready <- function(
    con,
    expected_person_id) {
  expected_itt <- expected_row(
    person_id = expected_person_id,
    cohort_definition_id = 1L,
    arm = "celecoxib",
    index_date = base_date
  )
  expected_on_treatment <- expected_on_treatment_row(
    person_id = expected_person_id,
    cohort_definition_id = 1L,
    arm = "celecoxib",
    index_date = base_date
  )
  for (table_name in c(
    "nsaid_follow_up",
    "nsaid_on_treatment",
    "cohort_on_treatment"
  )) {
    assert_true(
      results_table_exists(con = con, table_name = table_name),
      paste0(
        "Forced failure precondition: results.",
        table_name,
        " must exist."
      )
    )
    assert_true(
      identical(
        result_table_columns(con = con, table_name = table_name),
        expected_replacement_result_columns(table_name = table_name)
      ),
      paste0(
        "Forced failure precondition: results.",
        table_name,
        " must have the expected replacement schema."
      )
    )
  }
  assert_follow_up_rows_match(
    actual = DBI::dbGetQuery(
      conn = con,
      statement = "
        SELECT *
        FROM results.nsaid_follow_up
        ORDER BY person_id
      "
    ),
    expected = expected_itt,
    label = "results.nsaid_follow_up before forced rollback",
    on_treatment = FALSE
  )
  assert_follow_up_rows_match(
    actual = DBI::dbGetQuery(
      conn = con,
      statement = "
        SELECT *
        FROM results.nsaid_on_treatment
        ORDER BY person_id
      "
    ),
    expected = expected_on_treatment,
    label = "results.nsaid_on_treatment before forced rollback",
    on_treatment = TRUE
  )
  assert_cohort_rows_match(
    actual = DBI::dbGetQuery(
      conn = con,
      statement = "
        SELECT *
        FROM results.cohort_on_treatment
        ORDER BY subject_id
      "
    ),
    expected = expected_on_treatment,
    label = "results.cohort_on_treatment before forced rollback"
  )
  invisible(TRUE)
}

run_build_with_forced_post_persistence_failure <- function(
    con,
    expected_person_id) {
  original_validate_follow_up_rows <- get(
    x = "validate_follow_up_rows",
    envir = globalenv()
  )
  on.exit(
    assign(
      x = "validate_follow_up_rows",
      value = original_validate_follow_up_rows,
      envir = globalenv()
    ),
    add = TRUE
  )
  forced_validate_follow_up_rows <- function(con, table_name) {
    if (identical(table_name, "results.nsaid_follow_up")) {
      assert_replacement_result_tables_ready(
        con = con,
        expected_person_id = expected_person_id
      )
      stop_with("forced post-persistence validation failure")
    }
    original_validate_follow_up_rows(con, table_name)
  }
  assign(
    x = "validate_follow_up_rows",
    value = forced_validate_follow_up_rows,
    envir = globalenv()
  )
  build_recorded_cohorts(
    con = con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  )
}

add_plain_patient <- function(
    con,
    person_id,
    observation_end = long_observation_end,
    birth_date = default_birth_date,
    gender_concept_id = 8532L) {
  add_person(
    con = con,
    person_id = person_id,
    gender_concept_id = gender_concept_id,
    birth_date = birth_date
  )
  add_observation_period(
    con = con,
    person_id = person_id,
    start_date = long_observation_start,
    end_date = observation_end
  )
  add_condition(
    con = con,
    person_id = person_id,
    concept_id = 80180L,
    condition_date = base_date - 10L
  )
  invisible(NULL)
}

build_single_person_cohort_con <- function(person_id) {
  con <- new_fixture_connection()
  add_vocab_anchors(con)
  add_standard_person(
    con = con,
    person_id = person_id,
    drug_concept_id = 1118084L
  )
  build_recorded_cohorts(
    con = con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  )
  con
}

expected_row <- function(
    person_id,
    cohort_definition_id,
    arm,
    index_date,
    birth_date = default_birth_date,
    gender_concept_id = 8532L,
    observation_end_date = long_observation_end,
    recorded_death_date = as.Date(NA),
    available_follow_up_end_date = index_date + 365L,
    recorded_gi_bleed_date = as.Date(NA),
    follow_up_status = "completed_without_recorded_event",
    prior_peptic_ulcer = FALSE,
    prior_gi_bleed = FALSE,
    prior_hypertension = FALSE,
    prior_cad = FALSE) {
  age_years <- as.numeric(
    as.Date(index_date) - as.Date(birth_date)
  ) / 365.25
  data.frame(
    person_id = as.integer(person_id),
    cohort_definition_id = as.integer(cohort_definition_id),
    arm = as.character(arm),
    index_date = as.Date(index_date),
    age_years = as.numeric(age_years),
    gender_concept_id = as.integer(gender_concept_id),
    observation_end_date = as.Date(observation_end_date),
    recorded_death_date = as.Date(recorded_death_date),
    available_follow_up_end_date = as.Date(
      available_follow_up_end_date
    ),
    recorded_gi_bleed_date = as.Date(recorded_gi_bleed_date),
    follow_up_status = as.character(follow_up_status),
    prior_peptic_ulcer = as.logical(prior_peptic_ulcer),
    prior_gi_bleed = as.logical(prior_gi_bleed),
    prior_hypertension = as.logical(prior_hypertension),
    prior_cad = as.logical(prior_cad),
    stringsAsFactors = FALSE
  )
}

expected_on_treatment_row <- function(
    person_id,
    cohort_definition_id,
    arm,
    index_date,
    birth_date = default_birth_date,
    gender_concept_id = 8532L,
    observation_end_date = long_observation_end,
    recorded_death_date = as.Date(NA),
    first_era_end_date = index_date,
    available_follow_up_end_date = first_era_end_date,
    recorded_gi_bleed_date = as.Date(NA),
    follow_up_status = "treatment_ended_without_recorded_event",
    prior_peptic_ulcer = FALSE,
    prior_gi_bleed = FALSE,
    prior_hypertension = FALSE,
    prior_cad = FALSE) {
  age_years <- as.numeric(
    as.Date(index_date) - as.Date(birth_date)
  ) / 365.25
  data.frame(
    person_id = as.integer(person_id),
    cohort_definition_id = as.integer(cohort_definition_id),
    arm = as.character(arm),
    index_date = as.Date(index_date),
    age_years = as.numeric(age_years),
    gender_concept_id = as.integer(gender_concept_id),
    observation_end_date = as.Date(observation_end_date),
    recorded_death_date = as.Date(recorded_death_date),
    first_era_end_date = as.Date(first_era_end_date),
    available_follow_up_end_date = as.Date(
      available_follow_up_end_date
    ),
    recorded_gi_bleed_date = as.Date(recorded_gi_bleed_date),
    follow_up_status = as.character(follow_up_status),
    prior_peptic_ulcer = as.logical(prior_peptic_ulcer),
    prior_gi_bleed = as.logical(prior_gi_bleed),
    prior_hypertension = as.logical(prior_hypertension),
    prior_cad = as.logical(prior_cad),
    stringsAsFactors = FALSE
  )
}

assert_follow_up_rows_match <- function(
    actual,
    expected,
    label,
    on_treatment = FALSE) {
  follow_up_columns <- c(
    "person_id",
    "cohort_definition_id",
    "arm",
    "index_date",
    "age_years",
    "gender_concept_id",
    "observation_end_date",
    "recorded_death_date",
    "available_follow_up_end_date",
    "recorded_gi_bleed_date",
    "follow_up_status",
    "prior_peptic_ulcer",
    "prior_gi_bleed",
    "prior_hypertension",
    "prior_cad"
  )
  expected_columns <- if (on_treatment) {
    append(
      x = follow_up_columns,
      values = "first_era_end_date",
      after = 8L
    )
  } else {
    follow_up_columns
  }

  assert_true(
    identical(names(actual), expected_columns),
    paste0(label, " columns are not in the documented order.")
  )
  assert_true(
    nrow(actual) == nrow(expected),
    paste0(
      "Expected ", nrow(expected), " rows in ", label,
      "; got ", nrow(actual), "."
    )
  )
  assert_true(
    identical(
      as.integer(actual$person_id),
      expected$person_id
    ),
    paste0(label, " person identifiers do not match the expectation.")
  )
  assert_true(
    identical(
      as.integer(actual$cohort_definition_id),
      expected$cohort_definition_id
    ),
    paste0(label, " cohort identifiers do not match the expectation.")
  )
  assert_true(
    identical(as.character(actual$arm), expected$arm),
    paste0(label, " arms do not match the expectation.")
  )
  assert_dates_equal(
    actual$index_date,
    expected$index_date,
    paste0(label, " index dates do not match the expectation.")
  )
  assert_numeric_equal(
    actual$age_years,
    expected$age_years,
    paste0(label, " ages do not match the expectation.")
  )
  assert_true(
    identical(
      as.integer(actual$gender_concept_id),
      expected$gender_concept_id
    ),
    paste0(label, " gender values do not match the expectation.")
  )
  assert_dates_equal(
    actual$observation_end_date,
    expected$observation_end_date,
    paste0(label, " observation end dates do not match.")
  )
  assert_dates_equal(
    actual$recorded_death_date,
    expected$recorded_death_date,
    paste0(label, " recorded death dates do not match.")
  )
  if (on_treatment) {
    assert_dates_equal(
      actual$first_era_end_date,
      expected$first_era_end_date,
      paste0(label, " first era end dates do not match.")
    )
  }
  assert_dates_equal(
    actual$available_follow_up_end_date,
    expected$available_follow_up_end_date,
    paste0(label, " available follow-up end dates do not match.")
  )
  assert_dates_equal(
    actual$recorded_gi_bleed_date,
    expected$recorded_gi_bleed_date,
    paste0(label, " recorded GI bleed dates do not match.")
  )
  assert_true(
    identical(
      as.character(actual$follow_up_status),
      expected$follow_up_status
    ),
    paste0(label, " follow-up statuses do not match.")
  )
  for (flag in c(
    "prior_peptic_ulcer",
    "prior_gi_bleed",
    "prior_hypertension",
    "prior_cad"
  )) {
    assert_true(
      identical(as.logical(actual[[flag]]), expected[[flag]]),
      paste0(label, " baseline history flag mismatch: ", flag, ".")
    )
  }
  invisible(TRUE)
}

assert_cohort_rows_match <- function(actual, expected, label) {
  assert_true(
    identical(
      names(actual),
      c(
        "cohort_definition_id",
        "subject_id",
        "cohort_start_date",
        "cohort_end_date"
      )
    ),
    paste0(label, " columns are not in the documented order.")
  )
  assert_true(
    nrow(actual) == nrow(expected),
    paste0(
      "Expected ", nrow(expected), " rows in ", label,
      "; got ", nrow(actual), "."
    )
  )
  assert_true(
    identical(
      as.integer(actual$cohort_definition_id),
      expected$cohort_definition_id
    ) &&
      identical(
        as.integer(actual$subject_id),
        expected$person_id
      ),
    paste0(label, " identifiers must match the follow-up rows.")
  )
  assert_dates_equal(
    actual$cohort_start_date,
    expected$index_date,
    paste0(label, " start dates must match index dates.")
  )
  assert_dates_equal(
    actual$cohort_end_date,
    expected$available_follow_up_end_date,
    paste0(label, " end dates must match available follow-up end dates.")
  )
  invisible(TRUE)
}

assert_cross_mode_parity <- function(follow_up, on_treatment, label) {
  assert_true(
    nrow(follow_up) == nrow(on_treatment),
    paste0(label, " ITT and on-treatment row counts must agree.")
  )
  parity_columns <- c(
    "person_id",
    "cohort_definition_id",
    "arm",
    "index_date",
    "age_years",
    "gender_concept_id",
    "observation_end_date",
    "recorded_death_date",
    "prior_peptic_ulcer",
    "prior_gi_bleed",
    "prior_hypertension",
    "prior_cad"
  )
  for (column_name in parity_columns) {
    left <- follow_up[[column_name]]
    right <- on_treatment[[column_name]]
    equal <- if (column_name %in% c(
      "person_id",
      "cohort_definition_id",
      "gender_concept_id"
    )) {
      identical(as.integer(left), as.integer(right))
    } else if (column_name == "arm") {
      identical(as.character(left), as.character(right))
    } else if (column_name %in% c(
      "index_date",
      "observation_end_date",
      "recorded_death_date"
    )) {
      identical(as.Date(left), as.Date(right))
    } else if (column_name == "age_years") {
      isTRUE(all.equal(left, right, tolerance = 1e-12))
    } else {
      identical(as.logical(left), as.logical(right))
    }
    assert_true(
      equal,
      paste0(label, " cross-mode mismatch in column: ", column_name, ".")
    )
  }
  invisible(TRUE)
}

build_comprehensive_fixture <- function() {
  con <- new_fixture_connection()
  add_vocab_anchors(con)

  # Direct ingredient, mapped products, duplicate same-arm and dual-arm starts.
  add_standard_person(con, 1L, 1118084L)
  add_standard_person(con, 2L, 1124300L)
  add_standard_person(con, 3L, 19029025L)
  add_standard_person(
    con = con,
    person_id = 4L,
    drug_concept_id = 19019072L,
    gender_concept_id = 8507L
  )
  add_standard_person(con, 5L, 1124300L)
  add_drug(con, 5L, 1124300L, base_date, base_date)
  add_drug(con, 5L, 1115008L, base_date, base_date)
  add_standard_person(con, 6L, 1118084L)
  add_drug(con, 6L, 1124300L, base_date, base_date)

  # First candidate is ineligible (OA on index day); second one is eligible.
  add_standard_person(
    con = con,
    person_id = 7L,
    drug_concept_id = 1118084L,
    index_date = base_date,
    oa_date = base_date
  )
  add_drug(
    con = con,
    person_id = 7L,
    drug_concept_id = 1124300L,
    start_date = base_date + 400L,
    end_date = base_date + 400L
  )

  # Washout boundaries and an exposure restricted to an ineligible candidate.
  add_standard_person(con, 8L, 1124300L)
  add_drug(
    con = con,
    person_id = 8L,
    drug_concept_id = 1118084L,
    start_date = base_date - 400L,
    end_date = base_date - 365L
  )
  add_standard_person(con, 9L, 1124300L)
  add_drug(
    con = con,
    person_id = 9L,
    drug_concept_id = 1118084L,
    start_date = base_date - 400L,
    end_date = base_date - 366L
  )
  add_standard_person(con, 10L, 1124300L)
  add_drug(
    con = con,
    person_id = 10L,
    drug_concept_id = 1118084L,
    start_date = as.Date("2017-12-20"),
    end_date = as.Date("2020-01-01")
  )

  # Exact baseline-history lookback boundaries and prior bleeding coexistence.
  add_standard_person(con, 11L, 1118084L)
  add_condition(con, 11L, 4027663L, base_date - 365L)
  add_condition(con, 11L, 192671L, base_date - 1L)
  add_condition(con, 11L, 320128L, base_date - 365L)
  add_condition(con, 11L, 317576L, base_date - 1L)
  add_standard_person(con, 12L, 1118084L)
  add_condition(con, 12L, 4027663L, base_date - 366L)
  add_condition(con, 12L, 192671L, base_date)
  add_condition(con, 12L, 320128L, base_date - 366L)
  add_condition(con, 12L, 317576L, base_date)

  # Administrative index boundaries and age/OA cutoffs.
  add_standard_person(
    con = con,
    person_id = 13L,
    drug_concept_id = 1118084L,
    index_date = calendar_start
  )
  add_standard_person(
    con = con,
    person_id = 14L,
    drug_concept_id = 1118084L,
    index_date = calendar_end - 365L,
    gender_concept_id = 0L
  )
  add_standard_person(
    con = con,
    person_id = 15L,
    drug_concept_id = 1118084L,
    index_date = calendar_end - 365L + 1L
  )
  add_standard_person(
    con = con,
    person_id = 18L,
    drug_concept_id = 1118084L,
    birth_date = as.Date("2002-06-02")
  )
  add_standard_person(
    con = con,
    person_id = 19L,
    drug_concept_id = 1118084L,
    birth_date = as.Date("2002-06-01")
  )
  add_standard_person(
    con = con,
    person_id = 20L,
    drug_concept_id = 1118084L,
    oa_date = base_date
  )

  # Continuous observation spells: overlap and adjacency versus a one-day gap.
  add_person(con, 16L)
  add_observation_period(
    con, 16L, long_observation_start, as.Date("2019-12-31")
  )
  add_observation_period(
    con, 16L, as.Date("2020-01-01"), as.Date("2020-03-01")
  )
  add_observation_period(
    con, 16L, as.Date("2020-02-15"), as.Date("2020-06-30")
  )
  add_observation_period(
    con, 16L, as.Date("2020-07-01"), long_observation_end
  )
  add_condition(con, 16L, 80180L, base_date - 10L)
  add_drug(con, 16L, 1118084L, base_date, base_date)

  add_person(con, 17L)
  add_observation_period(
    con, 17L, long_observation_start, as.Date("2019-12-31")
  )
  add_observation_period(
    con, 17L, as.Date("2020-01-02"), long_observation_end
  )
  add_condition(con, 17L, 80180L, base_date - 10L)
  add_drug(con, 17L, 1118084L, base_date, base_date)

  # Follow-up endpoint dating, death truncation, and observation loss.
  add_standard_person(con, 21L, 1118084L)
  add_condition(con, 21L, 192671L, base_date)
  add_standard_person(con, 22L, 1124300L)
  add_condition(con, 22L, 192671L, base_date + 1L)
  add_condition(con, 22L, 192671L, base_date + 1L)
  add_condition(con, 22L, 192671L, base_date + 3L)
  add_standard_person(con, 23L, 1118084L)
  add_condition(con, 23L, 192671L, base_date + 365L)
  add_standard_person(con, 24L, 1124300L)
  add_condition(con, 24L, 192671L, base_date + 366L)

  add_standard_person(con, 26L, 1118084L)
  add_death(con, 26L, base_date + 50L)
  add_condition(con, 26L, 192671L, base_date + 50L)
  add_standard_person(con, 27L, 1124300L)
  add_death(con, 27L, base_date)
  add_condition(con, 27L, 192671L, base_date + 10L)
  add_standard_person(
    con = con,
    person_id = 28L,
    drug_concept_id = 1118084L,
    observation_end = base_date + 100L
  )
  add_condition(con, 28L, 192671L, base_date + 101L)
  add_standard_person(
    con = con,
    person_id = 29L,
    drug_concept_id = 1124300L,
    observation_end = base_date + 100L
  )
  add_condition(con, 29L, 192671L, base_date + 100L)
  add_standard_person(con, 30L, 1118084L)
  add_death(con, 30L, base_date + 200L)
  add_standard_person(con, 31L, 1124300L)
  add_death(con, 31L, base_date + 400L)
  add_standard_person(
    con = con,
    person_id = 32L,
    drug_concept_id = 1118084L
  )
  add_drug(
    con = con,
    person_id = 32L,
    drug_concept_id = 1124300L,
    start_date = base_date + 30L,
    end_date = base_date + 30L
  )
  add_drug(
    con = con,
    person_id = 32L,
    drug_concept_id = 1124300L,
    start_date = base_date + 400L,
    end_date = base_date + 400L
  )
  add_condition(
    con = con,
    person_id = 32L,
    concept_id = 192671L,
    condition_date = base_date + 60L
  )

  # Calendar boundary subjects: day before start and calendar_end excluded;
  # calendar_end - 1 included and observation-censored at calendar_end.
  add_standard_person(
    con = con,
    person_id = 33L,
    drug_concept_id = 1118084L,
    index_date = calendar_start - 1L
  )
  add_standard_person(
    con = con,
    person_id = 34L,
    drug_concept_id = 1118084L,
    index_date = calendar_end - 1L,
    observation_end = calendar_end,
    drug_end_date = calendar_end + 30L
  )
  add_standard_person(
    con = con,
    person_id = 35L,
    drug_concept_id = 1118084L,
    index_date = calendar_end
  )

  # Deep prior history versus index-day and post-index baseline conditions.
  add_standard_person(con, 36L, 1118084L)
  add_condition(con, 36L, 192671L, base_date - 800L)
  add_condition(con, 36L, 317576L, base_date - 800L)
  add_standard_person(con, 37L, 1118084L)
  for (concept_id in c(4027663L, 192671L, 320128L, 317576L)) {
    add_condition(con, 37L, concept_id, base_date)
  }
  add_standard_person(con, 38L, 1118084L)
  for (concept_id in c(4027663L, 192671L, 320128L, 317576L)) {
    add_condition(con, 38L, concept_id, base_date + 1L)
  }

  con
}

expected_comprehensive_rows <- function() {
  rows <- list(
    expected_row(1L, 1L, "celecoxib", base_date),
    expected_row(2L, 2L, "non_selective_nsaid", base_date),
    expected_row(3L, 1L, "celecoxib", base_date),
    expected_row(
      person_id = 4L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date,
      gender_concept_id = 8507L
    ),
    expected_row(5L, 2L, "non_selective_nsaid", base_date),
    expected_row(7L, 2L, "non_selective_nsaid", base_date + 400L),
    expected_row(9L, 2L, "non_selective_nsaid", base_date),
    expected_row(11L, 1L, "celecoxib", base_date,
                 prior_peptic_ulcer = TRUE,
                 prior_gi_bleed = TRUE,
                 prior_hypertension = TRUE,
                 prior_cad = TRUE),
    expected_row(12L, 1L, "celecoxib", base_date,
                 prior_peptic_ulcer = TRUE,
                 prior_hypertension = TRUE),
    expected_row(13L, 1L, "celecoxib", calendar_start),
    expected_row(14L, 1L, "celecoxib", calendar_end - 365L,
                 gender_concept_id = 0L),
    expected_row(15L, 1L, "celecoxib", calendar_end - 365L + 1L),
    expected_row(16L, 1L, "celecoxib", base_date),
    expected_row(19L, 1L, "celecoxib", base_date,
                 birth_date = as.Date("2002-06-01")),
    expected_row(21L, 1L, "celecoxib", base_date),
    expected_row(22L, 2L, "non_selective_nsaid", base_date,
                 recorded_gi_bleed_date = base_date + 1L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(23L, 1L, "celecoxib", base_date,
                 recorded_gi_bleed_date = base_date + 365L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(24L, 2L, "non_selective_nsaid", base_date),
    expected_row(26L, 1L, "celecoxib", base_date,
                 recorded_death_date = base_date + 50L,
                 available_follow_up_end_date = base_date + 50L,
                 recorded_gi_bleed_date = base_date + 50L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(27L, 2L, "non_selective_nsaid", base_date,
                 recorded_death_date = base_date,
                 available_follow_up_end_date = base_date,
                 follow_up_status = "recorded_death_without_bleed"),
    expected_row(28L, 1L, "celecoxib", base_date,
                 observation_end_date = base_date + 100L,
                 available_follow_up_end_date = base_date + 100L,
                 follow_up_status =
                   "observation_ended_without_recorded_event"),
    expected_row(29L, 2L, "non_selective_nsaid", base_date,
                 observation_end_date = base_date + 100L,
                 available_follow_up_end_date = base_date + 100L,
                 recorded_gi_bleed_date = base_date + 100L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(30L, 1L, "celecoxib", base_date,
                 recorded_death_date = base_date + 200L,
                 available_follow_up_end_date = base_date + 200L,
                 follow_up_status = "recorded_death_without_bleed"),
    expected_row(31L, 2L, "non_selective_nsaid", base_date,
                 recorded_death_date = base_date + 400L),
    expected_row(32L, 1L, "celecoxib", base_date,
                 recorded_gi_bleed_date = base_date + 60L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(
      person_id = 34L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = calendar_end - 1L,
      observation_end_date = calendar_end,
      available_follow_up_end_date = calendar_end,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_row(
      person_id = 36L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      prior_gi_bleed = TRUE,
      prior_cad = TRUE
    ),
    expected_row(37L, 1L, "celecoxib", base_date),
    expected_row(
      person_id = 38L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_gi_bleed_date = base_date + 1L,
      follow_up_status = "recorded_gi_bleed"
    )
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

expected_comprehensive_on_treatment_rows <- function() {
  rows <- list(
    expected_on_treatment_row(1L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(2L, 2L, "non_selective_nsaid", base_date),
    expected_on_treatment_row(3L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(
      person_id = 4L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date,
      gender_concept_id = 8507L
    ),
    expected_on_treatment_row(5L, 2L, "non_selective_nsaid", base_date),
    expected_on_treatment_row(
      person_id = 7L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date + 400L
    ),
    expected_on_treatment_row(9L, 2L, "non_selective_nsaid", base_date),
    expected_on_treatment_row(
      person_id = 11L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      prior_peptic_ulcer = TRUE,
      prior_gi_bleed = TRUE,
      prior_hypertension = TRUE,
      prior_cad = TRUE
    ),
    expected_on_treatment_row(
      person_id = 12L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      prior_peptic_ulcer = TRUE,
      prior_hypertension = TRUE
    ),
    expected_on_treatment_row(13L, 1L, "celecoxib", calendar_start),
    expected_on_treatment_row(
      person_id = 14L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = calendar_end - 365L,
      gender_concept_id = 0L
    ),
    expected_on_treatment_row(
      person_id = 15L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = calendar_end - 365L + 1L
    ),
    expected_on_treatment_row(16L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(
      person_id = 19L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      birth_date = as.Date("2002-06-01")
    ),
    expected_on_treatment_row(21L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(22L, 2L, "non_selective_nsaid", base_date),
    expected_on_treatment_row(23L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(24L, 2L, "non_selective_nsaid", base_date),
    expected_on_treatment_row(
      person_id = 26L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 50L
    ),
    expected_on_treatment_row(
      person_id = 27L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date,
      recorded_death_date = base_date,
      available_follow_up_end_date = base_date,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_on_treatment_row(
      person_id = 28L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 100L
    ),
    expected_on_treatment_row(
      person_id = 29L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date,
      observation_end_date = base_date + 100L
    ),
    expected_on_treatment_row(
      person_id = 30L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 200L
    ),
    expected_on_treatment_row(
      person_id = 31L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date,
      recorded_death_date = base_date + 400L
    ),
    expected_on_treatment_row(32L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(
      person_id = 34L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = calendar_end - 1L,
      observation_end_date = calendar_end,
      first_era_end_date = calendar_end + 30L,
      available_follow_up_end_date = calendar_end,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_on_treatment_row(
      person_id = 36L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      prior_gi_bleed = TRUE,
      prior_cad = TRUE
    ),
    expected_on_treatment_row(37L, 1L, "celecoxib", base_date),
    expected_on_treatment_row(38L, 1L, "celecoxib", base_date)
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

build_frozen_2024_fixture <- function() {
  con <- new_fixture_connection()
  add_vocab_anchors(con)

  # Eligible 2024-12-30 initiator with observation ending at the frozen
  # calendar_end and exposure extending beyond calendar_end.
  add_standard_person(
    con = con,
    person_id = 1L,
    drug_concept_id = 1118084L,
    index_date = frozen_calendar_end - 1L,
    observation_end = frozen_calendar_end,
    drug_end_date = frozen_calendar_end + 30L
  )

  # Eligible 2024-12-30 initiator whose exposure ends on index_date.
  add_standard_person(
    con = con,
    person_id = 2L,
    drug_concept_id = 1124300L,
    index_date = frozen_calendar_end - 1L,
    observation_end = frozen_calendar_end
  )

  # calendar_end initiator must be excluded by the strict upper bound.
  add_standard_person(
    con = con,
    person_id = 3L,
    drug_concept_id = 1118084L,
    index_date = frozen_calendar_end,
    observation_end = frozen_calendar_end
  )

  con
}

expected_frozen_2024_itt_rows <- function() {
  rows <- list(
    expected_row(
      person_id = 1L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = frozen_calendar_end - 1L,
      observation_end_date = frozen_calendar_end,
      available_follow_up_end_date = frozen_calendar_end,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_row(
      person_id = 2L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = frozen_calendar_end - 1L,
      observation_end_date = frozen_calendar_end,
      available_follow_up_end_date = frozen_calendar_end,
      follow_up_status = "observation_ended_without_recorded_event"
    )
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

expected_frozen_2024_on_treatment_rows <- function() {
  rows <- list(
    expected_on_treatment_row(
      person_id = 1L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = frozen_calendar_end - 1L,
      observation_end_date = frozen_calendar_end,
      first_era_end_date = frozen_calendar_end + 30L,
      available_follow_up_end_date = frozen_calendar_end,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_on_treatment_row(
      person_id = 2L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = frozen_calendar_end - 1L,
      observation_end_date = frozen_calendar_end,
      first_era_end_date = frozen_calendar_end - 1L,
      available_follow_up_end_date = frozen_calendar_end - 1L,
      follow_up_status = "treatment_ended_without_recorded_event"
    )
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

expected_summary_column_names <- function() {
  c(
    "arm",
    "spec_sha256",
    "source_persons",
    "n_eligible",
    "mean_age_years",
    "sd_age_years",
    "n_female",
    "n_known_sex",
    "pct_female",
    "n_prior_peptic_ulcer",
    "n_prior_gi_bleed",
    "n_prior_hypertension",
    "n_prior_cad",
    "n_recorded_gi_bleed",
    "pct_recorded_gi_bleed",
    "n_recorded_death_without_bleed",
    "n_observation_ended_without_recorded_event",
    "n_completed_without_recorded_event",
    "median_available_follow_up_days",
    "n_on_treatment_gi_bleed",
    "pct_on_treatment_gi_bleed",
    "median_on_treatment_follow_up_days"
  )
}

summary_integer_columns <- function() {
  c(
    "source_persons",
    "n_eligible",
    "n_female",
    "n_known_sex",
    "n_prior_peptic_ulcer",
    "n_prior_gi_bleed",
    "n_prior_hypertension",
    "n_prior_cad",
    "n_recorded_gi_bleed",
    "n_recorded_death_without_bleed",
    "n_observation_ended_without_recorded_event",
    "n_completed_without_recorded_event",
    "n_on_treatment_gi_bleed"
  )
}

summary_double_columns <- function() {
  c(
    "mean_age_years",
    "sd_age_years",
    "pct_female",
    "pct_recorded_gi_bleed",
    "median_available_follow_up_days",
    "pct_on_treatment_gi_bleed",
    "median_on_treatment_follow_up_days"
  )
}

build_on_treatment_fixture <- function() {
  con <- new_fixture_connection()
  add_vocab_anchors(con)

  # Follow-up beyond 365 days: Rx [0, 500], GI bleed at +420.
  add_plain_patient(con, 1L)
  add_drug(con, 1L, 1118084L, base_date, base_date + 500L)
  add_condition(con, 1L, 192671L, base_date + 420L)

  # Exact 60-day gap merges: Rx1 [0, 30] + Rx2 [90, 150].
  add_plain_patient(con, 2L)
  add_drug(con, 2L, 1118084L, base_date, base_date + 30L)
  add_drug(con, 2L, 1118084L, base_date + 90L, base_date + 150L)

  # 61-day gap splits: bleed at +100 is only captured by ITT.
  add_plain_patient(con, 3L)
  add_drug(con, 3L, 1118084L, base_date, base_date + 30L)
  add_drug(con, 3L, 1118084L, base_date + 91L, base_date + 150L)
  add_condition(con, 3L, 192671L, base_date + 100L)

  # Overlapping and nested exposures stay in one era via running max end.
  add_plain_patient(con, 4L)
  add_drug(con, 4L, 1118084L, base_date, base_date + 100L)
  add_drug(con, 4L, 1118084L, base_date + 10L, base_date + 30L)
  add_drug(con, 4L, 1118084L, base_date + 160L, base_date + 200L)

  # Multiple same-day starts on index_date.
  add_plain_patient(con, 5L)
  add_drug(con, 5L, 1118084L, base_date, base_date + 10L)
  add_drug(con, 5L, 1118084L, base_date, base_date + 90L)

  # Pooled non-selective NSAID ingredient switch.
  add_plain_patient(con, 6L)
  add_drug(con, 6L, 1124300L, base_date, base_date + 30L)
  add_drug(con, 6L, 1115008L, base_date + 70L, base_date + 120L)

  # Opposite-arm isolation cases.
  add_plain_patient(con, 7L)
  add_drug(con, 7L, 1118084L, base_date, base_date + 30L)
  add_drug(con, 7L, 1124300L, base_date + 40L, base_date + 120L)
  add_plain_patient(con, 8L)
  add_drug(con, 8L, 1118084L, base_date, base_date + 90L)
  add_drug(con, 8L, 1124300L, base_date + 30L, base_date + 30L)

  # Death censoring and ties.
  add_plain_patient(con, 9L)
  add_drug(con, 9L, 1118084L, base_date, base_date + 100L)
  add_death(con, 9L, base_date + 40L)
  add_plain_patient(con, 10L)
  add_drug(con, 10L, 1118084L, base_date, base_date + 100L)
  add_death(con, 10L, base_date + 100L)
  add_plain_patient(con, 11L)
  add_drug(con, 11L, 1118084L, base_date, base_date + 100L)
  add_death(con, 11L, base_date)
  add_condition(con, 11L, 192671L, base_date + 10L)
  add_plain_patient(con, 12L)
  add_drug(con, 12L, 1118084L, base_date, base_date + 100L)
  add_death(con, 12L, base_date + 200L)

  # Observation censoring, bleed window and ties to the treatment era.
  add_plain_patient(con, 13L, observation_end = base_date + 50L)
  add_drug(con, 13L, 1118084L, base_date, base_date + 100L)
  add_condition(con, 13L, 192671L, base_date + 50L)
  add_plain_patient(con, 14L, observation_end = base_date + 50L)
  add_drug(con, 14L, 1118084L, base_date, base_date + 100L)
  add_condition(con, 14L, 192671L, base_date + 51L)
  add_plain_patient(con, 15L, observation_end = base_date + 100L)
  add_drug(con, 15L, 1118084L, base_date, base_date + 100L)

  # Event window boundaries.
  add_plain_patient(con, 16L)
  add_drug(con, 16L, 1118084L, base_date, base_date + 100L)
  add_condition(con, 16L, 192671L, base_date)
  add_plain_patient(con, 17L)
  add_drug(con, 17L, 1118084L, base_date, base_date + 100L)
  add_condition(con, 17L, 192671L, base_date + 100L)
  add_plain_patient(con, 18L)
  add_drug(con, 18L, 1118084L, base_date, base_date + 100L)
  add_condition(con, 18L, 192671L, base_date + 101L)

  con
}

expected_on_treatment_fixture_itt_rows <- function() {
  rows <- list(
    expected_row(1L, 1L, "celecoxib", base_date),
    expected_row(2L, 1L, "celecoxib", base_date),
    expected_row(
      person_id = 3L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_gi_bleed_date = base_date + 100L,
      follow_up_status = "recorded_gi_bleed"
    ),
    expected_row(4L, 1L, "celecoxib", base_date),
    expected_row(5L, 1L, "celecoxib", base_date),
    expected_row(6L, 2L, "non_selective_nsaid", base_date),
    expected_row(7L, 1L, "celecoxib", base_date),
    expected_row(8L, 1L, "celecoxib", base_date),
    expected_row(
      person_id = 9L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 40L,
      available_follow_up_end_date = base_date + 40L,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_row(
      person_id = 10L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_row(
      person_id = 11L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date,
      available_follow_up_end_date = base_date,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_row(
      person_id = 12L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 200L,
      available_follow_up_end_date = base_date + 200L,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_row(
      person_id = 13L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 50L,
      available_follow_up_end_date = base_date + 50L,
      recorded_gi_bleed_date = base_date + 50L,
      follow_up_status = "recorded_gi_bleed"
    ),
    expected_row(
      person_id = 14L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 50L,
      available_follow_up_end_date = base_date + 50L,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_row(
      person_id = 15L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_row(16L, 1L, "celecoxib", base_date),
    expected_row(
      person_id = 17L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_gi_bleed_date = base_date + 100L,
      follow_up_status = "recorded_gi_bleed"
    ),
    expected_row(
      person_id = 18L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_gi_bleed_date = base_date + 101L,
      follow_up_status = "recorded_gi_bleed"
    )
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

expected_on_treatment_fixture_rows <- function() {
  rows <- list(
    expected_on_treatment_row(
      person_id = 1L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 500L,
      available_follow_up_end_date = base_date + 500L,
      recorded_gi_bleed_date = base_date + 420L,
      follow_up_status = "recorded_gi_bleed"
    ),
    expected_on_treatment_row(
      person_id = 2L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 150L,
      available_follow_up_end_date = base_date + 150L
    ),
    expected_on_treatment_row(
      person_id = 3L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 30L,
      available_follow_up_end_date = base_date + 30L
    ),
    expected_on_treatment_row(
      person_id = 4L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 200L,
      available_follow_up_end_date = base_date + 200L
    ),
    expected_on_treatment_row(
      person_id = 5L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 90L,
      available_follow_up_end_date = base_date + 90L
    ),
    expected_on_treatment_row(
      person_id = 6L,
      cohort_definition_id = 2L,
      arm = "non_selective_nsaid",
      index_date = base_date,
      first_era_end_date = base_date + 120L,
      available_follow_up_end_date = base_date + 120L
    ),
    expected_on_treatment_row(
      person_id = 7L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 30L,
      available_follow_up_end_date = base_date + 30L
    ),
    expected_on_treatment_row(
      person_id = 8L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 90L,
      available_follow_up_end_date = base_date + 90L
    ),
    expected_on_treatment_row(
      person_id = 9L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 40L,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 40L,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_on_treatment_row(
      person_id = 10L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 100L,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_on_treatment_row(
      person_id = 11L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date,
      follow_up_status = "recorded_death_without_bleed"
    ),
    expected_on_treatment_row(
      person_id = 12L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      recorded_death_date = base_date + 200L,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L
    ),
    expected_on_treatment_row(
      person_id = 13L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 50L,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 50L,
      recorded_gi_bleed_date = base_date + 50L,
      follow_up_status = "recorded_gi_bleed"
    ),
    expected_on_treatment_row(
      person_id = 14L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 50L,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 50L,
      follow_up_status = "observation_ended_without_recorded_event"
    ),
    expected_on_treatment_row(
      person_id = 15L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      observation_end_date = base_date + 100L,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L
    ),
    expected_on_treatment_row(
      person_id = 16L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L
    ),
    expected_on_treatment_row(
      person_id = 17L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L,
      recorded_gi_bleed_date = base_date + 100L,
      follow_up_status = "recorded_gi_bleed"
    ),
    expected_on_treatment_row(
      person_id = 18L,
      cohort_definition_id = 1L,
      arm = "celecoxib",
      index_date = base_date,
      first_era_end_date = base_date + 100L,
      available_follow_up_end_date = base_date + 100L
    )
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

expected_summary_from_rows <- function(expected, expected_on_treatment,
                                       source_persons, spec_sha256) {
  group_names <- c("celecoxib", "non_selective_nsaid", "overall")
  rows <- lapply(
    group_names,
    function(group_name) {
      group_data <- if (group_name == "overall") {
        expected
      } else {
        expected[expected$arm == group_name, , drop = FALSE]
      }
      n <- nrow(group_data)
      n_female <- sum(
        group_data$gender_concept_id %in% 8532L
      )
      n_known_sex <- sum(
        group_data$gender_concept_id %in% c(8532L, 8507L)
      )
      n_recorded_gi_bleed <- sum(
        group_data$follow_up_status == "recorded_gi_bleed"
      )
      follow_up_days <- as.numeric(
        group_data$available_follow_up_end_date - group_data$index_date
      )
      on_group_data <- if (group_name == "overall") {
        expected_on_treatment
      } else {
        expected_on_treatment[
          expected_on_treatment$arm == group_name,
          ,
          drop = FALSE
        ]
      }
      n_on_treatment_gi_bleed <- sum(
        on_group_data$follow_up_status == "recorded_gi_bleed"
      )
      on_follow_up_days <- as.numeric(
        on_group_data$available_follow_up_end_date -
          on_group_data$index_date
      )
      data.frame(
        arm = group_name,
        spec_sha256 = spec_sha256,
        source_persons = as.integer(source_persons),
        n_eligible = as.integer(n),
        mean_age_years = if (n > 0L) {
          mean(group_data$age_years)
        } else {
          NA_real_
        },
        sd_age_years = if (n >= 2L) {
          stats::sd(group_data$age_years)
        } else {
          NA_real_
        },
        n_female = as.integer(n_female),
        n_known_sex = as.integer(n_known_sex),
        pct_female = if (n_known_sex > 0L) {
          100 * n_female / n_known_sex
        } else {
          NA_real_
        },
        n_prior_peptic_ulcer = as.integer(
          sum(group_data$prior_peptic_ulcer)
        ),
        n_prior_gi_bleed = as.integer(
          sum(group_data$prior_gi_bleed)
        ),
        n_prior_hypertension = as.integer(
          sum(group_data$prior_hypertension)
        ),
        n_prior_cad = as.integer(
          sum(group_data$prior_cad)
        ),
        n_recorded_gi_bleed = as.integer(n_recorded_gi_bleed),
        pct_recorded_gi_bleed = if (n > 0L) {
          100 * n_recorded_gi_bleed / n
        } else {
          NA_real_
        },
        n_recorded_death_without_bleed = as.integer(sum(
          group_data$follow_up_status == "recorded_death_without_bleed"
        )),
        n_observation_ended_without_recorded_event = as.integer(sum(
          group_data$follow_up_status ==
            "observation_ended_without_recorded_event"
        )),
        n_completed_without_recorded_event = as.integer(sum(
          group_data$follow_up_status == "completed_without_recorded_event"
        )),
        median_available_follow_up_days = if (n > 0L) {
          stats::median(follow_up_days)
        } else {
          NA_real_
        },
        n_on_treatment_gi_bleed = as.integer(n_on_treatment_gi_bleed),
        pct_on_treatment_gi_bleed = if (n > 0L) {
          100 * n_on_treatment_gi_bleed / n
        } else {
          NA_real_
        },
        median_on_treatment_follow_up_days = if (n > 0L) {
          stats::median(on_follow_up_days)
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    }
  )
  dplyr::bind_rows(rows)
}

# ---------------------------------------------------------------------------
# Sourcing the script exposes functions without running generation
# ---------------------------------------------------------------------------
assert_true(
  is.function(run_simulation) &&
    is.function(build_recorded_cohorts) &&
    is.function(validate_follow_up_rows) &&
    is.function(validate_on_treatment_rows) &&
    is.function(summarise_recorded_cohorts),
  "Sourcing the script must expose the simulation entry points."
)

# ---------------------------------------------------------------------------
# Hand-checked cohort fixture covering mapping, eligibility and endpoints
# ---------------------------------------------------------------------------
con <- build_comprehensive_fixture()
on.exit(
  {
    if (DBI::dbIsValid(con)) {
      DBI::dbDisconnect(con, shutdown = TRUE)
    }
  },
  add = TRUE
)

build_result <- build_recorded_cohorts(
  con = con,
  calendar_start = calendar_start,
  calendar_end = calendar_end
)
assert_true(
  is.null(build_result),
  "build_recorded_cohorts() must return invisibly NULL."
)
expected <- expected_comprehensive_rows()
expected_on_treatment <- expected_comprehensive_on_treatment_rows()
actual <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.nsaid_follow_up
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = actual,
  expected = expected,
  label = "results.nsaid_follow_up",
  on_treatment = FALSE
)

on_treatment_actual <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.nsaid_on_treatment
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = on_treatment_actual,
  expected = expected_on_treatment,
  label = "results.nsaid_on_treatment",
  on_treatment = TRUE
)
assert_cross_mode_parity(
  follow_up = actual,
  on_treatment = on_treatment_actual,
  label = "comprehensive fixture"
)

cohort_actual <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.cohort
    ORDER BY subject_id
  "
)
assert_cohort_rows_match(
  actual = cohort_actual,
  expected = expected,
  label = "results.cohort"
)

cohort_on_treatment_actual <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.cohort_on_treatment
    ORDER BY subject_id
  "
)
assert_cohort_rows_match(
  actual = cohort_on_treatment_actual,
  expected = expected_on_treatment,
  label = "results.cohort_on_treatment"
)

definitions <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.cohort_definition
    ORDER BY cohort_definition_id
  "
)
assert_true(
  nrow(definitions) == 2L &&
    identical(
      as.integer(definitions$cohort_definition_id),
      c(1L, 2L)
    ) &&
    identical(
      as.character(definitions$cohort_definition_name),
      c("Celecoxib initiators", "Non-selective NSAID initiators")
    ),
  "The two recorded cohort definitions must be present."
)
assert_true(
  all(grepl(
    "scripts/generate_simulated_cohorts.R",
    definitions$cohort_definition_description,
    fixed = TRUE
  )) &&
    all(definitions$definition_type_concept_id == 0L) &&
    all(is.na(definitions$cohort_definition_syntax)) &&
    all(definitions$subject_concept_id == 0L) &&
    all(is.na(definitions$cohort_initiation_date)),
  "Cohort definition metadata fields must match the protocol."
)

# ---------------------------------------------------------------------------
# Pooled summary against the comprehensive fixture
# ---------------------------------------------------------------------------
comprehensive_source_persons <- as.integer(
  DBI::dbGetQuery(
    conn = con,
    statement = "SELECT COUNT(*) AS n FROM main.person"
  )$n[[1L]]
)
assert_true(
  comprehensive_source_persons == 37L,
  paste0(
    "Comprehensive fixture must contain 37 source persons; got ",
    comprehensive_source_persons,
    "."
  )
)
summary_actual <- summarise_recorded_cohorts(
  con = con,
  source_persons = comprehensive_source_persons,
  spec_sha256 = "comprehensive-spec-sha"
)
summary_expected <- expected_summary_from_rows(
  expected = expected,
  expected_on_treatment = expected_on_treatment,
  source_persons = comprehensive_source_persons,
  spec_sha256 = "comprehensive-spec-sha"
)
assert_true(
  identical(names(summary_expected), expected_summary_column_names()),
  "Expected summary helper must produce the 22 documented columns."
)
assert_true(
  identical(names(summary_actual), names(summary_expected)),
  "Summary columns are not in the documented order."
)
assert_true(
  identical(as.character(summary_actual$arm), summary_expected$arm),
  "Summary rows are not in celecoxib, non_selective_nsaid, overall order."
)
assert_true(
  identical(summary_actual$spec_sha256, summary_expected$spec_sha256) &&
    identical(
      summary_actual$source_persons,
      summary_expected$source_persons
    ),
  "Summary labels and source counts must repeat on each row."
)
integer_columns <- summary_integer_columns()
for (column_name in integer_columns) {
  assert_true(
    is.integer(summary_actual[[column_name]]),
    paste0("Summary count must be integer: ", column_name, ".")
  )
  assert_true(
    identical(
      summary_actual[[column_name]],
      summary_expected[[column_name]]
    ),
    paste0("Summary count column mismatch: ", column_name, ".")
  )
}
continuous_columns <- summary_double_columns()
for (column_name in continuous_columns) {
  assert_true(
    is.double(summary_actual[[column_name]]),
    paste0("Summary statistic must be double: ", column_name, ".")
  )
  assert_numeric_equal(
    summary_actual[[column_name]],
    summary_expected[[column_name]],
    paste0("Summary continuous column mismatch: ", column_name, ".")
  )
}

# ---------------------------------------------------------------------------
# Empty arm, nonempty zero-event arm, and CSV blank/zero encoding
# ---------------------------------------------------------------------------
zero_event_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(zero_event_con)) {
      DBI::dbDisconnect(zero_event_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(zero_event_con)
add_standard_person(
  con = zero_event_con,
  person_id = 101L,
  drug_concept_id = 1118084L,
  birth_date = as.Date("1990-01-01")
)
build_recorded_cohorts(
  con = zero_event_con,
  calendar_start = calendar_start,
  calendar_end = calendar_end
)
small_summary <- summarise_recorded_cohorts(
  con = zero_event_con,
  source_persons = 3,
  spec_sha256 = "exact-spec-sha"
)
small_age <- as.numeric(
  base_date - as.Date("1990-01-01")
) / 365.25
small_expected <- data.frame(
  arm = c("celecoxib", "non_selective_nsaid", "overall"),
  spec_sha256 = rep("exact-spec-sha", 3L),
  source_persons = rep(3L, 3L),
  n_eligible = c(1L, 0L, 1L),
  mean_age_years = c(small_age, NA_real_, small_age),
  sd_age_years = c(NA_real_, NA_real_, NA_real_),
  n_female = c(1L, 0L, 1L),
  n_known_sex = c(1L, 0L, 1L),
  pct_female = c(100, NA_real_, 100),
  n_prior_peptic_ulcer = c(0L, 0L, 0L),
  n_prior_gi_bleed = c(0L, 0L, 0L),
  n_prior_hypertension = c(0L, 0L, 0L),
  n_prior_cad = c(0L, 0L, 0L),
  n_recorded_gi_bleed = c(0L, 0L, 0L),
  pct_recorded_gi_bleed = c(0, NA_real_, 0),
  n_recorded_death_without_bleed = c(0L, 0L, 0L),
  n_observation_ended_without_recorded_event = c(0L, 0L, 0L),
  n_completed_without_recorded_event = c(1L, 0L, 1L),
  median_available_follow_up_days = c(365, NA_real_, 365),
  n_on_treatment_gi_bleed = c(0L, 0L, 0L),
  pct_on_treatment_gi_bleed = c(0, NA_real_, 0),
  median_on_treatment_follow_up_days = c(0, NA_real_, 0),
  stringsAsFactors = FALSE
)
assert_true(
  identical(names(small_expected), expected_summary_column_names()),
  "Exact summary helper must use the 22 documented columns."
)
assert_true(
  identical(names(small_summary), names(small_expected)),
  "Exact summary column order mismatch."
)
assert_true(
  identical(small_summary$arm, small_expected$arm),
  "Exact summary arm order mismatch."
)
for (column_name in integer_columns) {
  assert_true(
    is.integer(small_summary[[column_name]]),
    paste0("Summary count must be integer: ", column_name, ".")
  )
  assert_true(
    identical(
      small_summary[[column_name]],
      small_expected[[column_name]]
    ),
    paste0("Exact summary count mismatch: ", column_name, ".")
  )
}
for (column_name in continuous_columns) {
  assert_true(
    is.double(small_summary[[column_name]]),
    paste0("Summary statistic must be double: ", column_name, ".")
  )
  assert_numeric_equal(
    small_summary[[column_name]],
    small_expected[[column_name]],
    paste0("Exact summary statistic mismatch: ", column_name, ".")
  )
}
assert_true(
  identical(
    small_summary$spec_sha256,
    small_expected$spec_sha256
  ) &&
    identical(
      small_summary$source_persons,
      small_expected$source_persons
    ),
  "Summary metadata must repeat on every row."
)

csv_path <- tempfile(fileext = ".csv")
on.exit(
  unlink(csv_path, force = TRUE),
  add = TRUE
)
readr::write_csv(
  x = small_summary,
  file = csv_path,
  na = ""
)
raw_csv <- readLines(csv_path, warn = FALSE)
assert_true(
  !any(grepl("NA", raw_csv, fixed = TRUE)),
  "Undefined summary cells must be blank, not literal NA."
)
csv_values <- readr::read_csv(
  file = csv_path,
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE
)
empty_arm_row <- csv_values[
  csv_values$arm == "non_selective_nsaid",
  ,
  drop = FALSE
]
assert_true(
  empty_arm_row$n_eligible == "0" &&
    empty_arm_row$n_completed_without_recorded_event == "0" &&
    empty_arm_row$n_on_treatment_gi_bleed == "0" &&
    is.na(empty_arm_row$mean_age_years) &&
    is.na(empty_arm_row$pct_recorded_gi_bleed) &&
    is.na(empty_arm_row$pct_on_treatment_gi_bleed) &&
    is.na(empty_arm_row$median_on_treatment_follow_up_days) &&
    is.na(empty_arm_row$pct_female),
  "Empty groups must keep zero counts and blank undefined statistics."
)
celecoxib_row <- csv_values[
  csv_values$arm == "celecoxib",
  ,
  drop = FALSE
]
assert_true(
  celecoxib_row$pct_recorded_gi_bleed == "0" &&
    !is.na(celecoxib_row$pct_recorded_gi_bleed) &&
    celecoxib_row$n_on_treatment_gi_bleed == "0" &&
    celecoxib_row$pct_on_treatment_gi_bleed == "0" &&
    !is.na(celecoxib_row$pct_on_treatment_gi_bleed) &&
    celecoxib_row$median_on_treatment_follow_up_days == "0",
  "A nonempty zero-event group must report zero event percentage."
)

# ---------------------------------------------------------------------------
# Failed build and invalid summary behavior leave no partial results
# ---------------------------------------------------------------------------
invisible(DBI::dbExecute(
  conn = zero_event_con,
  statement = "
    UPDATE results.nsaid_follow_up
    SET follow_up_status = 'unknown_status'
  "
))
expect_error(
  summarise_recorded_cohorts(
    con = zero_event_con,
    source_persons = 3,
    spec_sha256 = "exact-spec-sha"
  ),
  "do not sum",
  "Unknown status counts must fail the summary denominator check."
)

failure_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(failure_con)) {
      DBI::dbDisconnect(failure_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(failure_con)
add_standard_person(failure_con, 201L, 1118084L)
add_observation_period(
  con = failure_con,
  person_id = 201L,
  start_date = as.Date("2024-01-01"),
  end_date = as.Date("2020-01-01")
)
expect_error(
  build_recorded_cohorts(
    con = failure_con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  ),
  "missing or reversed dates",
  "Malformed observation periods must fail the cohort build."
)
assert_results_empty_state(
  con = failure_con,
  present_tables = character(0),
  message = paste0(
    "A failed cohort build must leave results empty and create none ",
    "of the derived result tables."
  )
)

missing_vocab_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(missing_vocab_con)) {
      DBI::dbDisconnect(missing_vocab_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_standard_person(missing_vocab_con, 202L, 1118084L)
expect_error(
  build_recorded_cohorts(
    con = missing_vocab_con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  ),
  "19029025",
  "Missing bundled product mappings must fail the cohort build."
)

missing_table_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(missing_table_con)) {
      DBI::dbDisconnect(missing_table_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
expect_error(
  summarise_recorded_cohorts(
    con = missing_table_con,
    source_persons = 1,
    spec_sha256 = "missing-table-sha"
  ),
  "missing",
  "Summarising absent follow-up table must fail."
)

# ---------------------------------------------------------------------------
# Dedicated on-treatment persistence-gap and censoring fixture
# ---------------------------------------------------------------------------
on_treatment_fixture_con <- build_on_treatment_fixture()
on.exit(
  {
    if (DBI::dbIsValid(on_treatment_fixture_con)) {
      DBI::dbDisconnect(on_treatment_fixture_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
on_treatment_build_result <- build_recorded_cohorts(
  con = on_treatment_fixture_con,
  calendar_start = calendar_start,
  calendar_end = calendar_end
)
assert_true(
  is.null(on_treatment_build_result),
  paste0(
    "build_recorded_cohorts() must return invisibly NULL on the ",
    "on-treatment fixture."
  )
)
dedicated_itt_expected <- expected_on_treatment_fixture_itt_rows()
dedicated_on_expected <- expected_on_treatment_fixture_rows()
dedicated_itt_actual <- DBI::dbGetQuery(
  conn = on_treatment_fixture_con,
  statement = "
    SELECT *
    FROM results.nsaid_follow_up
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = dedicated_itt_actual,
  expected = dedicated_itt_expected,
  label = "results.nsaid_follow_up (on-treatment fixture)",
  on_treatment = FALSE
)
dedicated_on_actual <- DBI::dbGetQuery(
  conn = on_treatment_fixture_con,
  statement = "
    SELECT *
    FROM results.nsaid_on_treatment
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = dedicated_on_actual,
  expected = dedicated_on_expected,
  label = "results.nsaid_on_treatment (on-treatment fixture)",
  on_treatment = TRUE
)
assert_cross_mode_parity(
  follow_up = dedicated_itt_actual,
  on_treatment = dedicated_on_actual,
  label = "on-treatment fixture"
)
dedicated_cohort_actual <- DBI::dbGetQuery(
  conn = on_treatment_fixture_con,
  statement = "
    SELECT *
    FROM results.cohort
    ORDER BY subject_id
  "
)
assert_cohort_rows_match(
  actual = dedicated_cohort_actual,
  expected = dedicated_itt_expected,
  label = "results.cohort (on-treatment fixture)"
)
dedicated_cohort_on_actual <- DBI::dbGetQuery(
  conn = on_treatment_fixture_con,
  statement = "
    SELECT *
    FROM results.cohort_on_treatment
    ORDER BY subject_id
  "
)
assert_cohort_rows_match(
  actual = dedicated_cohort_on_actual,
  expected = dedicated_on_expected,
  label = "results.cohort_on_treatment (on-treatment fixture)"
)

dedicated_summary <- summarise_recorded_cohorts(
  con = on_treatment_fixture_con,
  source_persons = 18,
  spec_sha256 = "on-treatment-spec-sha"
)
dedicated_summary_expected <- expected_summary_from_rows(
  expected = dedicated_itt_expected,
  expected_on_treatment = dedicated_on_expected,
  source_persons = 18,
  spec_sha256 = "on-treatment-spec-sha"
)
assert_true(
  identical(
    names(dedicated_summary),
    expected_summary_column_names()
  ) &&
    identical(
      names(dedicated_summary),
      names(dedicated_summary_expected)
    ),
  "On-treatment fixture summary columns are out of order."
)
assert_true(
  identical(
    as.character(dedicated_summary$arm),
    dedicated_summary_expected$arm
  ),
  "On-treatment fixture summary arm order mismatch."
)
assert_true(
  identical(
    dedicated_summary$spec_sha256,
    dedicated_summary_expected$spec_sha256
  ) &&
    identical(
      dedicated_summary$source_persons,
      dedicated_summary_expected$source_persons
    ),
  "On-treatment fixture summary metadata must repeat on every row."
)
for (column_name in summary_integer_columns()) {
  assert_true(
    is.integer(dedicated_summary[[column_name]]),
    paste0("Summary count must be integer: ", column_name, ".")
  )
  assert_true(
    identical(
      dedicated_summary[[column_name]],
      dedicated_summary_expected[[column_name]]
    ),
    paste0(
      "On-treatment fixture count mismatch: ",
      column_name,
      "."
    )
  )
}
for (column_name in summary_double_columns()) {
  assert_true(
    is.double(dedicated_summary[[column_name]]),
    paste0("Summary statistic must be double: ", column_name, ".")
  )
  assert_numeric_equal(
    dedicated_summary[[column_name]],
    dedicated_summary_expected[[column_name]],
    paste0(
      "On-treatment fixture statistic mismatch: ",
      column_name,
      "."
    )
  )
}
assert_true(
  identical(
    dedicated_summary$n_eligible,
    c(17L, 1L, 18L)
  ) &&
    identical(
      dedicated_summary$n_on_treatment_gi_bleed,
      c(3L, 0L, 3L)
    ),
  "On-treatment fixture arm counts or bleed counts are incorrect."
)
assert_numeric_equal(
  dedicated_summary$pct_on_treatment_gi_bleed,
  c(100 * 3 / 17, 0, 100 * 3 / 18),
  "On-treatment fixture bleed percentages are incorrect."
)
assert_numeric_equal(
  dedicated_summary$median_on_treatment_follow_up_days,
  c(100, 120, 100),
  "On-treatment fixture median follow-up days are incorrect."
)

# Custom persistence gap of zero days: touching exposures merge; 1-day gap
# splits.
zero_gap_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(zero_gap_con)) {
      DBI::dbDisconnect(zero_gap_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(zero_gap_con)
add_plain_patient(zero_gap_con, 1L)
add_drug(zero_gap_con, 1L, 1118084L, base_date, base_date + 30L)
add_drug(zero_gap_con, 1L, 1118084L, base_date + 30L, base_date + 60L)
add_plain_patient(zero_gap_con, 2L)
add_drug(zero_gap_con, 2L, 1118084L, base_date, base_date + 30L)
add_drug(zero_gap_con, 2L, 1118084L, base_date + 31L, base_date + 60L)
zero_gap_result <- build_recorded_cohorts(
  con = zero_gap_con,
  calendar_start = calendar_start,
  calendar_end = calendar_end,
  persistence_gap_days = 0L
)
assert_true(
  is.null(zero_gap_result),
  paste0(
    "build_recorded_cohorts() must return invisibly NULL with ",
    "persistence_gap_days = 0L."
  )
)
zero_gap_itt_expected <- dplyr::bind_rows(
  expected_row(1L, 1L, "celecoxib", base_date),
  expected_row(2L, 1L, "celecoxib", base_date)
)
zero_gap_on_expected <- dplyr::bind_rows(
  expected_on_treatment_row(
    person_id = 1L,
    cohort_definition_id = 1L,
    arm = "celecoxib",
    index_date = base_date,
    first_era_end_date = base_date + 60L,
    available_follow_up_end_date = base_date + 60L
  ),
  expected_on_treatment_row(
    person_id = 2L,
    cohort_definition_id = 1L,
    arm = "celecoxib",
    index_date = base_date,
    first_era_end_date = base_date + 30L,
    available_follow_up_end_date = base_date + 30L
  )
)
zero_gap_itt_actual <- DBI::dbGetQuery(
  conn = zero_gap_con,
  statement = "
    SELECT *
    FROM results.nsaid_follow_up
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = zero_gap_itt_actual,
  expected = zero_gap_itt_expected,
  label = "results.nsaid_follow_up (zero-gap fixture)",
  on_treatment = FALSE
)
zero_gap_on_actual <- DBI::dbGetQuery(
  conn = zero_gap_con,
  statement = "
    SELECT *
    FROM results.nsaid_on_treatment
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = zero_gap_on_actual,
  expected = zero_gap_on_expected,
  label = "results.nsaid_on_treatment (zero-gap fixture)",
  on_treatment = TRUE
)

# ---------------------------------------------------------------------------
# Frozen 2024 calendar-end fixture (calendar_end = 2024-12-31)
# ---------------------------------------------------------------------------
frozen_2024_con <- build_frozen_2024_fixture()
on.exit(
  {
    if (DBI::dbIsValid(frozen_2024_con)) {
      DBI::dbDisconnect(frozen_2024_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
frozen_2024_build_result <- build_recorded_cohorts(
  con = frozen_2024_con,
  calendar_start = frozen_calendar_start,
  calendar_end = frozen_calendar_end
)
assert_true(
  is.null(frozen_2024_build_result),
  paste0(
    "build_recorded_cohorts() must return invisibly NULL on the frozen ",
    "2024 calendar-end fixture."
  )
)
frozen_2024_expected_itt <- expected_frozen_2024_itt_rows()
frozen_2024_expected_on_treatment <-
  expected_frozen_2024_on_treatment_rows()
frozen_2024_itt_actual <- DBI::dbGetQuery(
  conn = frozen_2024_con,
  statement = "
    SELECT *
    FROM results.nsaid_follow_up
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = frozen_2024_itt_actual,
  expected = frozen_2024_expected_itt,
  label = "results.nsaid_follow_up (frozen 2024 fixture)",
  on_treatment = FALSE
)
frozen_2024_on_treatment_actual <- DBI::dbGetQuery(
  conn = frozen_2024_con,
  statement = "
    SELECT *
    FROM results.nsaid_on_treatment
    ORDER BY person_id
  "
)
assert_follow_up_rows_match(
  actual = frozen_2024_on_treatment_actual,
  expected = frozen_2024_expected_on_treatment,
  label = "results.nsaid_on_treatment (frozen 2024 fixture)",
  on_treatment = TRUE
)
assert_cross_mode_parity(
  follow_up = frozen_2024_itt_actual,
  on_treatment = frozen_2024_on_treatment_actual,
  label = "frozen 2024 fixture"
)
assert_true(
  !3L %in% as.integer(frozen_2024_itt_actual$person_id) &&
    !3L %in% as.integer(frozen_2024_on_treatment_actual$person_id),
  paste0(
    "A person initiating on calendar_end = 2024-12-31 must be excluded ",
    "from both follow-up modes."
  )
)
assert_true(
  identical(
    as.numeric(
      frozen_2024_itt_actual$available_follow_up_end_date -
        frozen_2024_itt_actual$index_date
    ),
    c(1, 1)
  ) &&
    identical(
      as.numeric(
        frozen_2024_on_treatment_actual$available_follow_up_end_date -
          frozen_2024_on_treatment_actual$index_date
      ),
      c(1, 0)
    ),
  paste0(
    "Frozen 2024 initiators must follow the expected ITT and ",
    "on-treatment censoring windows."
  )
)
frozen_2024_cohort_actual <- DBI::dbGetQuery(
  conn = frozen_2024_con,
  statement = "
    SELECT *
    FROM results.cohort
    ORDER BY subject_id
  "
)
assert_cohort_rows_match(
  actual = frozen_2024_cohort_actual,
  expected = frozen_2024_expected_itt,
  label = "results.cohort (frozen 2024 fixture)"
)
frozen_2024_cohort_on_actual <- DBI::dbGetQuery(
  conn = frozen_2024_con,
  statement = "
    SELECT *
    FROM results.cohort_on_treatment
    ORDER BY subject_id
  "
)
assert_cohort_rows_match(
  actual = frozen_2024_cohort_on_actual,
  expected = frozen_2024_expected_on_treatment,
  label = "results.cohort_on_treatment (frozen 2024 fixture)"
)

# ---------------------------------------------------------------------------
# On-treatment summary integrity rejections
# ---------------------------------------------------------------------------
unknown_on_treatment_con <- build_single_person_cohort_con(102L)
on.exit(
  {
    if (DBI::dbIsValid(unknown_on_treatment_con)) {
      DBI::dbDisconnect(unknown_on_treatment_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
invisible(DBI::dbExecute(
  conn = unknown_on_treatment_con,
  statement = "
    UPDATE results.nsaid_on_treatment
    SET follow_up_status = 'unknown_status'
  "
))
expect_error(
  summarise_recorded_cohorts(
    con = unknown_on_treatment_con,
    source_persons = 3,
    spec_sha256 = "exact-spec-sha"
  ),
  "sum",
  "Unknown on-treatment status counts must fail the summary check."
)

missing_on_treatment_con <- build_single_person_cohort_con(103L)
on.exit(
  {
    if (DBI::dbIsValid(missing_on_treatment_con)) {
      DBI::dbDisconnect(missing_on_treatment_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
invisible(DBI::dbExecute(
  conn = missing_on_treatment_con,
  statement = "DROP TABLE results.nsaid_on_treatment"
))
expect_error(
  summarise_recorded_cohorts(
    con = missing_on_treatment_con,
    source_persons = 3,
    spec_sha256 = "exact-spec-sha"
  ),
  "nsaid_on_treatment",
  "Summarising without results.nsaid_on_treatment must fail."
)

missing_cohort_on_treatment_con <- build_single_person_cohort_con(104L)
on.exit(
  {
    if (DBI::dbIsValid(missing_cohort_on_treatment_con)) {
      DBI::dbDisconnect(
        missing_cohort_on_treatment_con,
        shutdown = TRUE
      )
    }
  },
  add = TRUE
)
invisible(DBI::dbExecute(
  conn = missing_cohort_on_treatment_con,
  statement = "DROP TABLE results.cohort_on_treatment"
))
expect_error(
  summarise_recorded_cohorts(
    con = missing_cohort_on_treatment_con,
    source_persons = 3,
    spec_sha256 = "exact-spec-sha"
  ),
  "cohort_on_treatment",
  "Summarising without results.cohort_on_treatment must fail."
)

mismatched_arm_con <- build_single_person_cohort_con(105L)
on.exit(
  {
    if (DBI::dbIsValid(mismatched_arm_con)) {
      DBI::dbDisconnect(mismatched_arm_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
invisible(DBI::dbExecute(
  conn = mismatched_arm_con,
  statement = "
    UPDATE results.nsaid_on_treatment
    SET cohort_definition_id = 2,
        arm = 'non_selective_nsaid'
  "
))
expect_error(
  summarise_recorded_cohorts(
    con = mismatched_arm_con,
    source_persons = 3,
    spec_sha256 = "exact-spec-sha"
  ),
  "match|agree|differ",
  "Mismatched ITT and on-treatment arm counts must fail summarisation."
)

# ---------------------------------------------------------------------------
# Nullable arm and cohort identifiers in external summary tables
# ---------------------------------------------------------------------------
check_nullable_identifier_summary_error <- function(
    case_name,
    table_name,
    column_name,
    allowed_values_text,
    corrupt_results) {
  summary_con <- build_single_person_cohort_con(106L)
  on.exit(
    {
      if (DBI::dbIsValid(summary_con)) {
        DBI::dbDisconnect(summary_con, shutdown = TRUE)
      }
    },
    add = TRUE
  )
  corrupt_results(summary_con)
  expect_descriptive_identifier_validation_error(
    expression = summarise_recorded_cohorts(
      con = summary_con,
      source_persons = 1,
      spec_sha256 = "nullable-identifier-sha"
    ),
    table_name = table_name,
    column_name = column_name,
    allowed_values_text = allowed_values_text,
    message = paste0(
      "Nullable identifiers in ",
      case_name,
      " must fail with identifier-validation wording."
    )
  )
  invisible(NULL)
}

check_nullable_identifier_summary_error(
  case_name = "results.nsaid_follow_up arm",
  table_name = "results.nsaid_follow_up",
  column_name = "arm",
  allowed_values_text = "celecoxib, non_selective_nsaid",
  corrupt_results = function(con) {
    replace_follow_up_with_null_identifier_row(
      con = con,
      person_id = 106L,
      null_arm = TRUE
    )
  }
)

check_nullable_identifier_summary_error(
  case_name = "results.nsaid_follow_up cohort_definition_id",
  table_name = "results.nsaid_follow_up",
  column_name = "cohort_definition_id",
  allowed_values_text = "1, 2",
  corrupt_results = function(con) {
    replace_follow_up_with_null_identifier_row(
      con = con,
      person_id = 106L,
      null_cohort_definition_id = TRUE
    )
  }
)

check_nullable_identifier_summary_error(
  case_name = "results.cohort cohort_definition_id",
  table_name = "results.cohort",
  column_name = "cohort_definition_id",
  allowed_values_text = "1, 2",
  corrupt_results = function(con) {
    replace_cohort_rows_with_null_identifier(
      con = con,
      table_name = "results.cohort",
      subject_id = 106L,
      start_date = base_date,
      end_date = base_date + 365L
    )
  }
)

check_nullable_identifier_summary_error(
  case_name = "results.nsaid_on_treatment arm",
  table_name = "results.nsaid_on_treatment",
  column_name = "arm",
  allowed_values_text = "celecoxib, non_selective_nsaid",
  corrupt_results = function(con) {
    replace_on_treatment_with_null_identifier_row(
      con = con,
      person_id = 106L,
      null_arm = TRUE
    )
  }
)

check_nullable_identifier_summary_error(
  case_name = "results.nsaid_on_treatment cohort_definition_id",
  table_name = "results.nsaid_on_treatment",
  column_name = "cohort_definition_id",
  allowed_values_text = "1, 2",
  corrupt_results = function(con) {
    replace_on_treatment_with_null_identifier_row(
      con = con,
      person_id = 106L,
      null_cohort_definition_id = TRUE
    )
  }
)

check_nullable_identifier_summary_error(
  case_name = "results.cohort_on_treatment cohort_definition_id",
  table_name = "results.cohort_on_treatment",
  column_name = "cohort_definition_id",
  allowed_values_text = "1, 2",
  corrupt_results = function(con) {
    replace_cohort_rows_with_null_identifier(
      con = con,
      table_name = "results.cohort_on_treatment",
      subject_id = 106L,
      start_date = base_date,
      end_date = base_date
    )
  }
)

# ---------------------------------------------------------------------------
# Incorrectly typed identifier columns in external summary tables
# ---------------------------------------------------------------------------
check_identifier_validation_summary_error <- function(
    case_name,
    table_name,
    column_name,
    allowed_values_text,
    corrupt_results) {
  summary_con <- build_single_person_cohort_con(106L)
  on.exit(
    {
      if (DBI::dbIsValid(summary_con)) {
        DBI::dbDisconnect(summary_con, shutdown = TRUE)
      }
    },
    add = TRUE
  )
  corrupt_results(summary_con)
  expect_descriptive_identifier_validation_error(
    expression = summarise_recorded_cohorts(
      con = summary_con,
      source_persons = 1,
      spec_sha256 = "typed-identifier-sha"
    ),
    table_name = table_name,
    column_name = column_name,
    allowed_values_text = allowed_values_text,
    message = paste0(
      "Invalid ",
      column_name,
      " in ",
      table_name,
      " must fail with identifier-validation wording: ",
      case_name,
      "."
    )
  )
  invisible(NULL)
}

replace_cohort_identifier_row <- function(
    con,
    table_name,
    cohort_definition_type,
    identifier_sql) {
  if (table_name == "results.nsaid_follow_up") {
    replace_follow_up_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = cohort_definition_type,
      cohort_definition_sql = identifier_sql,
      arm_type = "VARCHAR",
      arm_sql = "'celecoxib'"
    )
  } else if (table_name == "results.cohort") {
    replace_cohort_rows_with_identifier(
      con = con,
      table_name = table_name,
      subject_id = 106L,
      start_date = base_date,
      end_date = base_date + 365L,
      cohort_definition_type = cohort_definition_type,
      cohort_definition_sql = identifier_sql
    )
  } else if (table_name == "results.nsaid_on_treatment") {
    replace_on_treatment_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = cohort_definition_type,
      cohort_definition_sql = identifier_sql,
      arm_type = "VARCHAR",
      arm_sql = "'celecoxib'"
    )
  } else if (table_name == "results.cohort_on_treatment") {
    replace_cohort_rows_with_identifier(
      con = con,
      table_name = table_name,
      subject_id = 106L,
      start_date = base_date,
      end_date = base_date,
      cohort_definition_type = cohort_definition_type,
      cohort_definition_sql = identifier_sql
    )
  } else {
    stop_with(paste0("Unknown cohort summary table: ", table_name, "."))
  }
  invisible(NULL)
}

for (table_name in c(
  "results.nsaid_follow_up",
  "results.cohort",
  "results.nsaid_on_treatment",
  "results.cohort_on_treatment"
)) {
  for (identifier_value in c("not-an-id", "01")) {
    check_identifier_validation_summary_error(
      case_name = paste0(
        "VARCHAR cohort_definition_id '",
        identifier_value,
        "'"
      ),
      table_name = table_name,
      column_name = "cohort_definition_id",
      allowed_values_text = "1, 2",
      corrupt_results = function(con) {
        replace_cohort_identifier_row(
          con = con,
          table_name = table_name,
          cohort_definition_type = "VARCHAR",
          identifier_sql = paste0("'", identifier_value, "'")
        )
      }
    )
  }
}

for (table_name in c(
  "results.nsaid_follow_up",
  "results.cohort",
  "results.nsaid_on_treatment",
  "results.cohort_on_treatment"
)) {
  check_identifier_validation_summary_error(
    case_name = "BIGINT cohort_definition_id 3",
    table_name = table_name,
    column_name = "cohort_definition_id",
    allowed_values_text = "1, 2",
    corrupt_results = function(con) {
      replace_cohort_identifier_row(
        con = con,
        table_name = table_name,
        cohort_definition_type = "BIGINT",
        identifier_sql = "3"
      )
    }
  )
}

check_identifier_validation_summary_error(
  case_name = "unknown VARCHAR arm",
  table_name = "results.nsaid_follow_up",
  column_name = "arm",
  allowed_values_text = "celecoxib, non_selective_nsaid",
  corrupt_results = function(con) {
    replace_follow_up_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "1",
      arm_type = "VARCHAR",
      arm_sql = "'unknown_arm'"
    )
  }
)

check_identifier_validation_summary_error(
  case_name = "unknown VARCHAR arm",
  table_name = "results.nsaid_on_treatment",
  column_name = "arm",
  allowed_values_text = "celecoxib, non_selective_nsaid",
  corrupt_results = function(con) {
    replace_on_treatment_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "1",
      arm_type = "VARCHAR",
      arm_sql = "'unknown_arm'"
    )
  }
)

check_identifier_validation_summary_error(
  case_name = "numeric arm column",
  table_name = "results.nsaid_follow_up",
  column_name = "arm",
  allowed_values_text = "celecoxib, non_selective_nsaid",
  corrupt_results = function(con) {
    replace_follow_up_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "1",
      arm_type = "INTEGER",
      arm_sql = "1"
    )
  }
)

check_identifier_validation_summary_error(
  case_name = "numeric arm column",
  table_name = "results.nsaid_on_treatment",
  column_name = "arm",
  allowed_values_text = "celecoxib, non_selective_nsaid",
  corrupt_results = function(con) {
    replace_on_treatment_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "1",
      arm_type = "INTEGER",
      arm_sql = "1"
    )
  }
)

# ---------------------------------------------------------------------------
# Arm-ID disagreement in external follow-up tables
# ---------------------------------------------------------------------------
check_arm_cohort_mismatch_summary_error <- function(
    case_name,
    table_name,
    corrupt_results) {
  summary_con <- build_single_person_cohort_con(106L)
  on.exit(
    {
      if (DBI::dbIsValid(summary_con)) {
        DBI::dbDisconnect(summary_con, shutdown = TRUE)
      }
    },
    add = TRUE
  )
  corrupt_results(summary_con)
  expect_arm_cohort_disagreement_error(
    expression = summarise_recorded_cohorts(
      con = summary_con,
      source_persons = 1,
      spec_sha256 = "arm-cohort-mismatch-sha"
    ),
    table_name = table_name,
    message = paste0(
      "Arm/cohort disagreement in ",
      case_name,
      " must fail with disagreement wording."
    )
  )
  invisible(NULL)
}

check_arm_cohort_mismatch_summary_error(
  case_name = "results.nsaid_follow_up celecoxib with cohort 2",
  table_name = "results.nsaid_follow_up",
  corrupt_results = function(con) {
    replace_follow_up_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "2",
      arm_type = "VARCHAR",
      arm_sql = "'celecoxib'"
    )
  }
)

check_arm_cohort_mismatch_summary_error(
  case_name = paste0(
    "results.nsaid_follow_up non_selective_nsaid with cohort 1"
  ),
  table_name = "results.nsaid_follow_up",
  corrupt_results = function(con) {
    replace_follow_up_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "1",
      arm_type = "VARCHAR",
      arm_sql = "'non_selective_nsaid'"
    )
  }
)

check_arm_cohort_mismatch_summary_error(
  case_name = "results.nsaid_on_treatment celecoxib with cohort 2",
  table_name = "results.nsaid_on_treatment",
  corrupt_results = function(con) {
    replace_on_treatment_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "2",
      arm_type = "VARCHAR",
      arm_sql = "'celecoxib'"
    )
  }
)

check_arm_cohort_mismatch_summary_error(
  case_name = paste0(
    "results.nsaid_on_treatment non_selective_nsaid with cohort 1"
  ),
  table_name = "results.nsaid_on_treatment",
  corrupt_results = function(con) {
    replace_on_treatment_with_identifier_row(
      con = con,
      person_id = 106L,
      cohort_definition_type = "BIGINT",
      cohort_definition_sql = "1",
      arm_type = "VARCHAR",
      arm_sql = "'non_selective_nsaid'"
    )
  }
)

# ---------------------------------------------------------------------------
# Direct validator, invalid gap, overwrite and rollback safety checks
# ---------------------------------------------------------------------------
direct_validator_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(direct_validator_con)) {
      DBI::dbDisconnect(direct_validator_con, shutdown = TRUE)
    }
  },
  add = TRUE
)

reset_valid_on_treatment_row <- function(con) {
  create_on_treatment_rows_table(
    con = con,
    table_name = "recorded_on_treatment",
    temporary = TRUE
  )
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO recorded_on_treatment (
        person_id,
        cohort_definition_id,
        arm,
        index_date,
        age_years,
        gender_concept_id,
        observation_end_date,
        recorded_death_date,
        first_era_end_date,
        available_follow_up_end_date,
        recorded_gi_bleed_date,
        follow_up_status,
        prior_peptic_ulcer,
        prior_gi_bleed,
        prior_hypertension,
        prior_cad
      )
      VALUES (
        1,
        1,
        'celecoxib',
        DATE '2020-06-01',
        40.0,
        8532,
        DATE '2021-06-01',
        NULL,
        DATE '2020-08-01',
        DATE '2020-08-01',
        NULL,
        'treatment_ended_without_recorded_event',
        FALSE,
        FALSE,
        FALSE,
        FALSE
      )
    "
  )
  invisible(NULL)
}

reset_valid_on_treatment_row(direct_validator_con)
assert_true(
  isTRUE(validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  )),
  "A valid on-treatment row must pass validate_on_treatment_rows()."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET first_era_end_date = NULL
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "required fields are non-null",
    "1 row"
  ),
  message = "A null first_era_end_date must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET first_era_end_date = DATE '2020-05-31',
        available_follow_up_end_date = DATE '2020-05-31'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "on-treatment follow-up interval is valid",
    "1 row"
  ),
  message = "A first era ending before index must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET available_follow_up_end_date = DATE '2020-08-02'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "on-treatment follow-up interval is valid",
    "1 row"
  ),
  message = paste0(
    "Available follow-up after the first era end must fail ",
    "validation."
  )
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET recorded_gi_bleed_date = DATE '2020-06-01',
        follow_up_status = 'recorded_gi_bleed'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "recorded bleed lies in days 1 to follow-up end",
    "1 row"
  ),
  message = "A GI bleed on index_date must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET recorded_gi_bleed_date = DATE '2020-08-02',
        follow_up_status = 'recorded_gi_bleed'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "recorded bleed lies in days 1 to follow-up end",
    "1 row"
  ),
  message = paste0(
    "A GI bleed after available_follow_up_end_date must fail ",
    "validation."
  )
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET follow_up_status = 'unknown_status'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "follow-up status is recognized",
    "1 row"
  ),
  message = "An unrecognized on-treatment status must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET follow_up_status = 'observation_ended_without_recorded_event'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "status follows the ordered classification",
    "1 row"
  ),
  message = "A mismatched ordered status classification must fail."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    INSERT INTO recorded_on_treatment
    SELECT *
    FROM recorded_on_treatment
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "one row per person",
    "1 row"
  ),
  message = "Duplicate on-treatment rows must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET arm = 'non_selective_nsaid'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "arm and cohort identifier agree",
    "1 row"
  ),
  message = "Mismatched arm and cohort identifiers must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET recorded_death_date = DATE '2020-05-31',
        available_follow_up_end_date = DATE '2020-06-01'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "recorded death does not precede index",
    "1 row"
  ),
  message = "A recorded death before index_date must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET available_follow_up_end_date = DATE '2020-07-31'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "available end follows the date rule",
    "1 row"
  ),
  message = "A non-minimal available follow-up end must fail validation."
)

reset_valid_on_treatment_row(direct_validator_con)
invisible(DBI::dbExecute(
  conn = direct_validator_con,
  statement = "
    UPDATE recorded_on_treatment
    SET recorded_gi_bleed_date = DATE '2020-07-01'
  "
))
expect_error_containing(
  validate_on_treatment_rows(
    con = direct_validator_con,
    table_name = "recorded_on_treatment"
  ),
  patterns = c(
    "recorded_on_treatment",
    "event status agrees with event date",
    "1 row"
  ),
  message = "A bleed date without bleed status must fail validation."
)

invalid_gap_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(invalid_gap_con)) {
      DBI::dbDisconnect(invalid_gap_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(invalid_gap_con)
add_standard_person(
  con = invalid_gap_con,
  person_id = 301L,
  drug_concept_id = 1118084L
)
invalid_gaps <- list(-1, 1.5, NA, Inf, "60", c(30, 60))
for (bad_gap in invalid_gaps) {
  expect_error(
    build_recorded_cohorts(
      con = invalid_gap_con,
      calendar_start = calendar_start,
      calendar_end = calendar_end,
      persistence_gap_days = bad_gap
    ),
    "persistence_gap_days",
    paste0(
      "Invalid persistence_gap_days must fail: ",
      paste(bad_gap, collapse = ","),
      "."
    )
  )
  assert_results_empty_state(
    con = invalid_gap_con,
    present_tables = character(0),
    message = paste0(
      "Invalid persistence_gap_days must fail before any write: ",
      paste(bad_gap, collapse = ","),
      "."
    )
  )
}

sentinel_row <- paste0(
  "(",
  "999, 1, 'celecoxib', DATE '2020-06-01', 40.0, 8532, ",
  "DATE '2021-06-01', NULL, DATE '2020-08-01', ",
  "DATE '2020-08-01', NULL, ",
  "'treatment_ended_without_recorded_event', ",
  "FALSE, FALSE, FALSE, FALSE)"
)
check_preexisting_result_guard <- function(
    preexisting_table,
    sentinel_row) {
  guard_con <- new_fixture_connection()
  on.exit(
    {
      if (DBI::dbIsValid(guard_con)) {
        DBI::dbDisconnect(guard_con, shutdown = TRUE)
      }
    },
    add = TRUE
  )
  add_vocab_anchors(guard_con)
  add_standard_person(
    con = guard_con,
    person_id = 401L,
    drug_concept_id = 1118084L
  )
  if (preexisting_table == "nsaid_on_treatment") {
    create_on_treatment_rows_table(
      con = guard_con,
      table_name = paste0("results.", preexisting_table),
      temporary = FALSE
    )
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = paste0(
        "INSERT INTO results.",
        preexisting_table,
        " VALUES ",
        sentinel_row
      )
    ))
  } else {
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = "
        CREATE TABLE results.cohort_on_treatment (
          cohort_definition_id BIGINT,
          subject_id BIGINT,
          cohort_start_date DATE,
          cohort_end_date DATE
        )
      "
    ))
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = "
        INSERT INTO results.cohort_on_treatment
        VALUES (1, 999, DATE '2020-06-01', DATE '2021-06-01')
      "
    ))
  }
  sentinel_before <- DBI::dbGetQuery(
    conn = guard_con,
    statement = paste0(
      "SELECT * FROM results.",
      preexisting_table
    )
  )
  expect_error(
    build_recorded_cohorts(
      con = guard_con,
      calendar_start = calendar_start,
      calendar_end = calendar_end
    ),
    preexisting_table,
    paste0(
      "Existing nonempty results.",
      preexisting_table,
      " must prevent overwriting."
    )
  )
  sentinel_after <- DBI::dbGetQuery(
    conn = guard_con,
    statement = paste0(
      "SELECT * FROM results.",
      preexisting_table
    )
  )
  assert_true(
    identical(sentinel_before, sentinel_after),
    paste0(
      "Existing rows in results.",
      preexisting_table,
      " must remain unmodified."
    )
  )
  assert_results_empty_state(
    con = guard_con,
    present_tables = preexisting_table,
    message = paste0(
      "A refused overwrite must leave results.cohort and ",
      "results.cohort_definition empty and create no other ",
      "derived tables."
    )
  )
  invisible(NULL)
}
check_preexisting_result_guard(
  preexisting_table = "nsaid_on_treatment",
  sentinel_row = sentinel_row
)
check_preexisting_result_guard(
  preexisting_table = "cohort_on_treatment",
  sentinel_row = sentinel_row
)

check_legacy_nonempty_overwrite_guard <- function(target_table) {
  guard_con <- new_fixture_connection()
  on.exit(
    {
      if (DBI::dbIsValid(guard_con)) {
        DBI::dbDisconnect(guard_con, shutdown = TRUE)
      }
    },
    add = TRUE
  )
  add_vocab_anchors(guard_con)
  add_standard_person(
    con = guard_con,
    person_id = 601L,
    drug_concept_id = 1118084L
  )
  if (target_table == "nsaid_follow_up") {
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = "
        CREATE TABLE results.nsaid_follow_up (
          person_id BIGINT NOT NULL,
          sentinel_tag VARCHAR NOT NULL,
          CONSTRAINT sentinel_legacy_follow_up_check
            CHECK (person_id > 0)
        )
      "
    ))
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = "
        INSERT INTO results.nsaid_follow_up (person_id, sentinel_tag)
        VALUES (999, 'legacy_follow_up')
      "
    ))
  } else if (target_table == "cohort") {
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = "
        INSERT INTO results.cohort (
          cohort_definition_id,
          subject_id,
          cohort_start_date,
          cohort_end_date
        )
        VALUES (1, 999, DATE '2020-06-01', DATE '2021-06-01')
      "
    ))
  } else if (target_table == "cohort_definition") {
    invisible(DBI::dbExecute(
      conn = guard_con,
      statement = "
        INSERT INTO results.cohort_definition (
          cohort_definition_id,
          cohort_definition_name,
          cohort_definition_description,
          definition_type_concept_id,
          cohort_definition_syntax,
          subject_concept_id,
          cohort_initiation_date
        )
        VALUES (
          1,
          'Legacy sentinel definition',
          'Legacy sentinel definition description',
          0,
          NULL,
          0,
          NULL
        )
      "
    ))
  } else {
    stop_with(
      paste0("Unknown legacy overwrite guard target: ", target_table, ".")
    )
  }
  snapshot_before <- snapshot_result_table_definition(
    con = guard_con,
    table_name = target_table
  )
  rows_before <- DBI::dbGetQuery(
    conn = guard_con,
    statement = paste0(
      "SELECT * FROM results.",
      target_table
    )
  )
  expect_error_containing(
    build_recorded_cohorts(
      con = guard_con,
      calendar_start = calendar_start,
      calendar_end = calendar_end
    ),
    patterns = c(
      paste0("results.", target_table),
      "refusing to overwrite"
    ),
    message = paste0(
      "Existing nonempty results.",
      target_table,
      " must prevent overwriting."
    )
  )
  assert_true(
    results_table_exists(con = guard_con, table_name = target_table),
    paste0(
      "Existing nonempty results.",
      target_table,
      " must remain present."
    )
  )
  snapshot_after <- snapshot_result_table_definition(
    con = guard_con,
    table_name = target_table
  )
  rows_after <- DBI::dbGetQuery(
    conn = guard_con,
    statement = paste0(
      "SELECT * FROM results.",
      target_table
    )
  )
  assert_true(
    identical(snapshot_before, snapshot_after) &&
      identical(rows_before, rows_after),
    paste0(
      "Existing rows and schema in results.",
      target_table,
      " must remain unmodified."
    )
  )
  for (derived_table in c(
    "nsaid_follow_up",
    "nsaid_on_treatment",
    "cohort_on_treatment"
  )) {
    if (identical(derived_table, target_table)) {
      next
    }
    assert_true(
      !results_table_exists(
        con = guard_con,
        table_name = derived_table
      ),
      paste0(
        "A refused overwrite must not create results.",
        derived_table,
        "."
      )
    )
  }
  if (target_table != "cohort") {
    cohort_count <- DBI::dbGetQuery(
      conn = guard_con,
      statement = "SELECT COUNT(*) AS n FROM results.cohort"
    )$n[[1L]]
    assert_true(
      as.numeric(cohort_count) == 0,
      paste0(
        "A refused overwrite target ",
        target_table,
        " must leave results.cohort empty."
      )
    )
  }
  if (target_table != "cohort_definition") {
    definition_count <- DBI::dbGetQuery(
      conn = guard_con,
      statement = paste0(
        "SELECT COUNT(*) AS n FROM results.cohort_definition"
      )
    )$n[[1L]]
    assert_true(
      as.numeric(definition_count) == 0,
      paste0(
        "A refused overwrite target ",
        target_table,
        " must leave results.cohort_definition empty."
      )
    )
  }
  invisible(NULL)
}
check_legacy_nonempty_overwrite_guard("nsaid_follow_up")
check_legacy_nonempty_overwrite_guard("cohort")
check_legacy_nonempty_overwrite_guard("cohort_definition")

mixed_guard_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(mixed_guard_con)) {
      DBI::dbDisconnect(mixed_guard_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(mixed_guard_con)
add_standard_person(
  con = mixed_guard_con,
  person_id = 602L,
  drug_concept_id = 1118084L
)
create_preexisting_empty_derived_tables(mixed_guard_con)
invisible(DBI::dbExecute(
  conn = mixed_guard_con,
  statement = "
    INSERT INTO results.cohort_on_treatment (subject_id)
    VALUES (999)
  "
))
mixed_derived_tables <- c(
  "nsaid_follow_up",
  "nsaid_on_treatment",
  "cohort_on_treatment"
)
mixed_snapshots_before <- lapply(
  mixed_derived_tables,
  function(table_name) {
    snapshot_result_table_definition(
      con = mixed_guard_con,
      table_name = table_name
    )
  }
)
names(mixed_snapshots_before) <- mixed_derived_tables
mixed_rows_before <- lapply(
  mixed_derived_tables,
  function(table_name) {
    DBI::dbGetQuery(
      conn = mixed_guard_con,
      statement = paste0(
        "SELECT * FROM results.",
        table_name
      )
    )
  }
)
names(mixed_rows_before) <- mixed_derived_tables
expect_error_containing(
  build_recorded_cohorts(
    con = mixed_guard_con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  ),
  patterns = c(
    "results.cohort_on_treatment",
    "refusing to overwrite"
  ),
  message = paste0(
    "Mixed pre-existing empty and nonempty result tables must prevent ",
    "overwriting."
  )
)
for (table_name in mixed_derived_tables) {
  assert_true(
    results_table_exists(
      con = mixed_guard_con,
      table_name = table_name
    ),
    paste0(
      "Mixed guard must leave pre-existing results.",
      table_name,
      " present."
    )
  )
  mixed_snapshot_after <- snapshot_result_table_definition(
    con = mixed_guard_con,
    table_name = table_name
  )
  mixed_rows_after <- DBI::dbGetQuery(
    conn = mixed_guard_con,
    statement = paste0(
      "SELECT * FROM results.",
      table_name
    )
  )
  assert_true(
    identical(
      mixed_snapshots_before[[table_name]],
      mixed_snapshot_after
    ) &&
      identical(
        mixed_rows_before[[table_name]],
        mixed_rows_after
      ),
    paste0(
      "Mixed guard must leave pre-existing results.",
      table_name,
      " schema, constraints, and rows unchanged."
    )
  )
}
assert_results_empty_state(
  con = mixed_guard_con,
  present_tables = mixed_derived_tables,
  message = paste0(
    "Mixed pre-existing guard must leave results.cohort and ",
    "results.cohort_definition empty."
  )
)

rollback_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(rollback_con)) {
      DBI::dbDisconnect(rollback_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
invisible(DBI::dbExecute(
  conn = rollback_con,
  statement = "DROP TABLE results.cohort"
))
invisible(DBI::dbExecute(
  conn = rollback_con,
  statement = "
    CREATE TABLE results.cohort (
      cohort_definition_id BIGINT NOT NULL
        CHECK (cohort_definition_id < 0),
      subject_id BIGINT NOT NULL,
      cohort_start_date DATE NOT NULL,
      cohort_end_date DATE NOT NULL
    )
  "
))
add_vocab_anchors(rollback_con)
add_standard_person(
  con = rollback_con,
  person_id = 203L,
  drug_concept_id = 1118084L
)
expect_error(
  build_recorded_cohorts(
    con = rollback_con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  ),
  "constraint|Constraint|CHECK|check",
  "A mid-build database failure must abort the cohort build."
)
assert_results_empty_state(
  con = rollback_con,
  present_tables = character(0),
  message = paste0(
    "A mid-build failure must roll back results.cohort_definition and ",
    "remove all derived result tables."
  )
)

# Pre-existing empty result tables must be restored by transaction rollback
# without post-rollback cleanup deleting them or their custom schema.
preserve_preexisting_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(preserve_preexisting_con)) {
      DBI::dbDisconnect(preserve_preexisting_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(preserve_preexisting_con)
add_standard_person(
  con = preserve_preexisting_con,
  person_id = 501L,
  drug_concept_id = 1118084L
)
create_preexisting_empty_derived_tables(preserve_preexisting_con)
preexisting_derived_tables <- c(
  "nsaid_follow_up",
  "nsaid_on_treatment",
  "cohort_on_treatment"
)
preexisting_snapshots_before <- lapply(
  preexisting_derived_tables,
  function(table_name) {
    snapshot_result_table_definition(
      con = preserve_preexisting_con,
      table_name = table_name
    )
  }
)
names(preexisting_snapshots_before) <- preexisting_derived_tables
for (table_name in preexisting_derived_tables) {
  assert_true(
    nrow(preexisting_snapshots_before[[table_name]]$constraints) > 0L &&
      preexisting_snapshots_before[[table_name]]$row_count == 0,
    paste0(
      "Pre-existing empty results.",
      table_name,
      " must have its custom schema and constraints before the build."
    )
  )
}
expect_error(
  run_build_with_forced_post_persistence_failure(
    con = preserve_preexisting_con,
    expected_person_id = 501L
  ),
  "forced post-persistence validation failure",
  "A forced post-persistence failure must abort the cohort build."
)
for (table_name in preexisting_derived_tables) {
  assert_true(
    results_table_exists(
      con = preserve_preexisting_con,
      table_name = table_name
    ),
    paste0(
      "Pre-existing empty results.",
      table_name,
      " must survive rollback unchanged."
    )
  )
  preexisting_snapshot_after <- snapshot_result_table_definition(
    con = preserve_preexisting_con,
    table_name = table_name
  )
  assert_true(
    identical(
      preexisting_snapshots_before[[table_name]],
      preexisting_snapshot_after
    ),
    paste0(
      "Pre-existing empty results.",
      table_name,
      " schema, constraints, and zero rows must be restored after ",
      "rollback."
    )
  )
}
assert_results_empty_state(
  con = preserve_preexisting_con,
  present_tables = preexisting_derived_tables,
  message = paste0(
    "A forced post-persistence failure must leave results.cohort and ",
    "results.cohort_definition empty while preserving pre-existing ",
    "derived tables."
  )
)

# When the result tables did not pre-exist, the same failure must remove all
# newly created derived tables.
created_cleanup_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(created_cleanup_con)) {
      DBI::dbDisconnect(created_cleanup_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(created_cleanup_con)
add_standard_person(
  con = created_cleanup_con,
  person_id = 502L,
  drug_concept_id = 1118084L
)
expect_error(
  run_build_with_forced_post_persistence_failure(
    con = created_cleanup_con,
    expected_person_id = 502L
  ),
  "forced post-persistence validation failure",
  paste0(
    "A forced post-persistence failure must abort a clean cohort build."
  )
)
assert_results_empty_state(
  con = created_cleanup_con,
  present_tables = character(0),
  message = paste0(
    "When result tables did not pre-exist, rollback must remove all ",
    "newly created derived tables and leave results.cohort and ",
    "results.cohort_definition empty."
  )
)

# ---------------------------------------------------------------------------
# YAML simulation configuration
# ---------------------------------------------------------------------------
default_config <- read_simulation_config()
assert_true(
  identical(
    default_config,
    list(population_size = 10000L)
  ),
  "Default simulation configuration must set 10,000 people."
)

config_path <- tempfile(fileext = ".yaml")
on.exit(
  unlink(config_path, force = TRUE),
  add = TRUE
)
write_config <- function(lines) {
  writeLines(
    text = lines,
    con = config_path,
    useBytes = TRUE
  )
  invisible(config_path)
}

write_config("population_size: 37")
assert_true(
  identical(
    read_simulation_config(config_path = config_path),
    list(population_size = 37L)
  ),
  "Valid population_size must be read as an integer."
)

write_config("# comment only")
expect_error(
  read_simulation_config(config_path = config_path),
  "empty",
  "An empty YAML configuration must fail."
)

write_config("10000")
expect_error(
  read_simulation_config(config_path = config_path),
  "mapping",
  "A scalar YAML document must fail."
)

write_config("- 10000")
expect_error(
  read_simulation_config(config_path = config_path),
  "mapping",
  "A sequence YAML document must fail."
)

write_config(c("population_size: 10", "population_size: 20"))
expect_error(
  read_simulation_config(config_path = config_path),
  "Duplicate map key",
  "Duplicate YAML configuration keys must fail."
)

write_config(c("population_size: 10", "population_szie: 20"))
expect_error(
  read_simulation_config(config_path = config_path),
  "unknown key",
  "Unknown YAML configuration keys must fail."
)

write_config("{}")
expect_error(
  read_simulation_config(config_path = config_path),
  "missing required key",
  "An empty mapping must fail for missing population_size."
)

write_config("population_size: [100]")
expect_error(
  read_simulation_config(config_path = config_path),
  "population_size",
  "A YAML sequence population_size must fail."
)

write_config("population_size: {value: 100}")
expect_error(
  read_simulation_config(config_path = config_path),
  "population_size",
  "A YAML mapping population_size must fail."
)

invalid_values <- c(
  "population_size: 0",
  "population_size: -1",
  "population_size: 1.5",
  "population_size: \"10000\"",
  "population_size: true",
  "population_size: null",
  paste0("population_size: ", .Machine$integer.max + 1)
)
for (line in invalid_values) {
  write_config(line)
  expect_error(
    read_simulation_config(config_path = config_path),
    "population_size",
    paste0("Invalid configuration value must fail: ", line)
  )
}

write_config("population_size: 10\nunknown: 1")
expect_error(
  read_simulation_config(config_path = config_path),
  "unknown key",
  "A configuration with an extra key must fail."
)

missing_config <- tempfile(fileext = ".yaml")
expect_error(
  read_simulation_config(config_path = missing_config),
  "does not exist",
  "A missing configuration file must fail."
)

# ---------------------------------------------------------------------------
# Effective simulator specification and hashing
# ---------------------------------------------------------------------------
sim_config_dir <- tempfile(pattern = "sim-config-")
dir.create(path = sim_config_dir)
on.exit(
  unlink(sim_config_dir, recursive = TRUE, force = TRUE),
  add = TRUE
)

base_spec_path <- "graph/omopsim-spec.json"
base_bytes <- readBin(
  con = base_spec_path,
  what = "raw",
  n = file.info(base_spec_path)$size
)
file_sha256 <- function(path) {
  bytes <- readBin(
    con = path,
    what = "raw",
    n = file.info(path)$size
  )
  paste0(openssl::sha256(bytes))
}

default_effective_path <- file.path(
  sim_config_dir,
  "default-effective.json"
)
default_effective_hash <- write_effective_simulator_spec(
  base_spec_path = base_spec_path,
  population_size = 10000L,
  output_path = default_effective_path
)
default_effective_bytes <- readBin(
  con = default_effective_path,
  what = "raw",
  n = file.info(default_effective_path)$size
)
assert_true(
  identical(default_effective_bytes, base_bytes),
  "The default effective specification must be byte-identical to the base."
)
assert_true(
  identical(default_effective_hash, file_sha256(default_effective_path)),
  "The default effective hash must match the written file bytes."
)
assert_true(
  identical(default_effective_hash, file_sha256(base_spec_path)),
  "The default effective hash must preserve the base specification hash."
)

small_effective_path <- file.path(
  sim_config_dir,
  "small-effective.json"
)
small_effective_hash <- write_effective_simulator_spec(
  base_spec_path = base_spec_path,
  population_size = 37L,
  output_path = small_effective_path
)
small_effective <- jsonlite::fromJSON(
  txt = small_effective_path,
  simplifyVector = FALSE
)
base_spec <- jsonlite::fromJSON(
  txt = base_spec_path,
  simplifyVector = FALSE
)
assert_true(
  identical(as.integer(small_effective$population$n), 37L),
  "The effective specification must contain the configured population size."
)
assert_true(
  identical(small_effective_hash, file_sha256(small_effective_path)),
  "The effective specification hash must match the written file bytes."
)
base_without_size <- base_spec
base_without_size$population$n <- NULL
effective_without_size <- small_effective
effective_without_size$population$n <- NULL
assert_true(
  identical(base_without_size, effective_without_size),
  "Only population.n may differ in the effective specification."
)
assert_true(
  identical(
    readBin(
      con = base_spec_path,
      what = "raw",
      n = file.info(base_spec_path)$size
    ),
    base_bytes
  ),
  "Creating an effective specification must not modify the base file."
)

spaced_base_path <- file.path(sim_config_dir, "spaced-base.json")
spaced_output_path <- file.path(sim_config_dir, "spaced-effective.json")
spaced_lines <- c(
  "{",
  "  \"population\": {",
  "    \"n\": 1e4,",
  "    \"calendar_start\": \"2016-01-01\"",
  "  },",
  "  \"seed\": 42",
  "}",
  ""
)
writeLines(
  text = spaced_lines,
  con = spaced_base_path,
  useBytes = TRUE
)
invisible(
  write_effective_simulator_spec(
    base_spec_path = spaced_base_path,
    population_size = 12L,
    output_path = spaced_output_path
  )
)
spaced_effective_lines <- readLines(spaced_output_path, warn = FALSE)
assert_true(
  identical(
    spaced_effective_lines,
    sub(
      pattern = '"n": 1e4',
      replacement = '"n": 12',
      x = spaced_lines,
      fixed = TRUE
    )
  ),
  "Effective JSON editing must preserve surrounding formatting and bytes."
)

malformed_spec_path <- file.path(sim_config_dir, "malformed.json")
writeLines("{not json", malformed_spec_path, useBytes = TRUE)
expect_error(
  write_effective_simulator_spec(
    base_spec_path = malformed_spec_path,
    population_size = 10L,
    output_path = file.path(sim_config_dir, "malformed-out.json")
  ),
  "Could not parse base simulator specification",
  "Malformed base JSON must fail."
)

missing_n_spec_path <- file.path(sim_config_dir, "missing-n.json")
writeLines("{\"population\":{}}", missing_n_spec_path, useBytes = TRUE)
expect_error(
  write_effective_simulator_spec(
    base_spec_path = missing_n_spec_path,
    population_size = 10L,
    output_path = file.path(sim_config_dir, "missing-n-out.json")
  ),
  "population.n",
  "A base specification without population.n must fail."
)

non_numeric_spec_path <- file.path(sim_config_dir, "non-numeric-n.json")
writeLines(
  "{\"population\":{\"n\":\"10\"}}",
  non_numeric_spec_path,
  useBytes = TRUE
)
expect_error(
  write_effective_simulator_spec(
    base_spec_path = non_numeric_spec_path,
    population_size = 10L,
    output_path = file.path(sim_config_dir, "non-numeric-n-out.json")
  ),
  "population.n",
  "A non-numeric base population.n must fail."
)

duplicate_n_spec_path <- file.path(sim_config_dir, "duplicate-n.json")
writeLines(
  "{\"population\":{\"n\":10,\"n\":20}}",
  duplicate_n_spec_path,
  useBytes = TRUE
)
expect_error(
  write_effective_simulator_spec(
    base_spec_path = duplicate_n_spec_path,
    population_size = 10L,
    output_path = file.path(sim_config_dir, "duplicate-n-out.json")
  ),
  "duplicate object key",
  "Duplicate JSON keys must fail rather than editing an ambiguous value."
)

# ---------------------------------------------------------------------------
# CLI parsing and pre-run safety
# ---------------------------------------------------------------------------
default_args <- parse_simulation_args(character(0))
assert_true(
  identical(
    default_args,
    list(
      out_dir = "simulation-output/gp-pilot",
      config_path = "config/simulation.yaml"
    )
  ),
  "Zero CLI arguments must use the pilot output and default config."
)
one_arg <- parse_simulation_args("simulation-output/custom")
assert_true(
  identical(
    one_arg,
    list(
      out_dir = "simulation-output/custom",
      config_path = "config/simulation.yaml"
    )
  ),
  "One CLI argument must preserve its output-directory meaning."
)
two_args <- parse_simulation_args(
  c("simulation-output/custom", "config/alternate.yaml")
)
assert_true(
  identical(
    two_args,
    list(
      out_dir = "simulation-output/custom",
      config_path = "config/alternate.yaml"
    )
  ),
  "Two CLI arguments must select output directory and config."
)
expect_error(
  parse_simulation_args(c("a", "b", "c")),
  "Usage:",
  "More than two CLI arguments must fail."
)

invalid_config_path <- file.path(sim_config_dir, "invalid-run.yaml")
writeLines("population_size: 0", invalid_config_path, useBytes = TRUE)
invalid_out_dir <- file.path(sim_config_dir, "invalid-run-out")
expect_error(
  run_simulation(
    out_dir = invalid_out_dir,
    config_path = invalid_config_path
  ),
  "population_size",
  "An invalid run configuration must fail before creating output."
)
assert_true(
  !file.exists(invalid_out_dir) &&
    !file.exists(file.path(sim_config_dir, ".invalid-run-out.lock")) &&
    length(list.files(
      path = sim_config_dir,
      pattern = "^\\..*\\.staging\\.",
      all.files = TRUE
    )) == 0L,
  "An invalid configuration must leave no output, lock, or staging path."
)

# ---------------------------------------------------------------------------
# Optional small end-to-end simulation with the pinned simulator
# ---------------------------------------------------------------------------
if (requireNamespace(package = "omopsimR", quietly = TRUE)) {
  integration_dir <- tempfile(pattern = "sim-integration-")
  dir.create(path = integration_dir)
  on.exit(
    unlink(integration_dir, recursive = TRUE, force = TRUE),
    add = TRUE
  )
  integration_config <- file.path(integration_dir, "simulation.yaml")
  writeLines("population_size: 12", integration_config, useBytes = TRUE)
  integration_out <- file.path(integration_dir, "run")
  integration_result <- run_simulation(
    out_dir = integration_out,
    config_path = integration_config
  )
  integration_summary <- readr::read_csv(
    file = integration_result$summary_path,
    show_col_types = FALSE
  )
  assert_true(
    all(integration_summary$source_persons == 12L),
    "Integration run summary must report the configured source size."
  )
  assert_true(
    identical(
      names(integration_summary),
      expected_summary_column_names()
    ),
    "Integration cohort_summary.csv must contain the 22 expected columns."
  )
  assert_true(
    identical(
      as.character(integration_summary$arm),
      c("celecoxib", "non_selective_nsaid", "overall")
    ),
    paste0(
      "Integration cohort_summary.csv must contain the three ordered ",
      "arm groups."
    )
  )
  assert_true(
    identical(
      integration_result$effective_spec_sha256,
      file_sha256(integration_result$effective_spec_path)
    ),
    "Integration output must hash the effective simulator specification."
  )
  assert_true(
    identical(
      unique(integration_summary$spec_sha256),
      integration_result$effective_spec_sha256
    ),
    "Integration summary must repeat the effective specification hash."
  )
  effective_run_spec <- jsonlite::fromJSON(
    txt = integration_result$effective_spec_path,
    simplifyVector = FALSE
  )
  assert_true(
    identical(as.integer(effective_run_spec$population$n), 12L),
    "Integration effective specification must contain the configured size."
  )
  integration_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = integration_result$db_path,
    read_only = TRUE
  )
  on.exit(
    if (DBI::dbIsValid(integration_con)) {
      DBI::dbDisconnect(integration_con, shutdown = TRUE)
    },
    add = TRUE
  )
  person_count <- DBI::dbGetQuery(
    conn = integration_con,
    statement = "SELECT COUNT(*) AS n FROM main.person"
  )
  assert_true(
    as.numeric(person_count$n[[1L]]) == 12,
    "Integration database must contain the configured population size."
  )
  assert_true(
    results_table_exists(
      con = integration_con,
      table_name = "nsaid_follow_up"
    ) &&
      results_table_exists(
        con = integration_con,
        table_name = "nsaid_on_treatment"
      ) &&
      results_table_exists(
        con = integration_con,
        table_name = "cohort_on_treatment"
      ),
    paste0(
      "Integration database must contain both ITT and on-treatment ",
      "recorded cohort tables."
    )
  )
  integration_oracle <- DBI::dbGetQuery(
    conn = integration_con,
    statement = "
      SELECT COUNT(*) AS n
      FROM information_schema.schemata
      WHERE lower(schema_name) = 'oracle'
    "
  )
  assert_true(
    as.numeric(integration_oracle$n[[1L]]) == 0,
    "Integration database must not contain the oracle schema."
  )
  integration_on_treatment_parity <- DBI::dbGetQuery(
    conn = integration_con,
    statement = "
      SELECT COUNT(*) AS n
      FROM results.nsaid_follow_up AS follow_up
      FULL OUTER JOIN results.nsaid_on_treatment AS on_treatment
        ON follow_up.person_id = on_treatment.person_id
      WHERE follow_up.person_id IS NULL
         OR on_treatment.person_id IS NULL
         OR follow_up.cohort_definition_id IS DISTINCT FROM
           on_treatment.cohort_definition_id
         OR follow_up.arm IS DISTINCT FROM on_treatment.arm
         OR follow_up.index_date IS DISTINCT FROM on_treatment.index_date
         OR follow_up.age_years IS DISTINCT FROM on_treatment.age_years
         OR follow_up.gender_concept_id IS DISTINCT FROM
           on_treatment.gender_concept_id
         OR follow_up.observation_end_date IS DISTINCT FROM
           on_treatment.observation_end_date
         OR follow_up.recorded_death_date IS DISTINCT FROM
           on_treatment.recorded_death_date
         OR follow_up.prior_peptic_ulcer IS DISTINCT FROM
           on_treatment.prior_peptic_ulcer
         OR follow_up.prior_gi_bleed IS DISTINCT FROM
           on_treatment.prior_gi_bleed
         OR follow_up.prior_hypertension IS DISTINCT FROM
           on_treatment.prior_hypertension
         OR follow_up.prior_cad IS DISTINCT FROM on_treatment.prior_cad
    "
  )
  assert_true(
    as.numeric(integration_on_treatment_parity$n[[1L]]) == 0,
    paste0(
      "Integration results.nsaid_on_treatment must match ",
      "results.nsaid_follow_up on subject, arm, index date, ",
      "demographics, and baseline flags."
    )
  )
  integration_cohort_parity <- DBI::dbGetQuery(
    conn = integration_con,
    statement = "
      SELECT COUNT(*) AS n
      FROM results.nsaid_follow_up AS follow_up
      FULL OUTER JOIN results.cohort AS cohort
        ON follow_up.person_id = cohort.subject_id
      WHERE follow_up.person_id IS NULL
         OR cohort.subject_id IS NULL
         OR follow_up.cohort_definition_id IS DISTINCT FROM
           cohort.cohort_definition_id
         OR follow_up.index_date IS DISTINCT FROM
           cohort.cohort_start_date
         OR follow_up.available_follow_up_end_date IS DISTINCT FROM
           cohort.cohort_end_date
    "
  )
  assert_true(
    as.numeric(integration_cohort_parity$n[[1L]]) == 0,
    paste0(
      "Integration results.cohort must match results.nsaid_follow_up ",
      "on subject, arm, index date, and ITT end date."
    )
  )
  integration_cohort_on_treatment_parity <- DBI::dbGetQuery(
    conn = integration_con,
    statement = "
      SELECT COUNT(*) AS n
      FROM results.nsaid_on_treatment AS on_treatment
      FULL OUTER JOIN results.cohort_on_treatment AS cohort
        ON on_treatment.person_id = cohort.subject_id
      WHERE on_treatment.person_id IS NULL
         OR cohort.subject_id IS NULL
         OR on_treatment.cohort_definition_id IS DISTINCT FROM
           cohort.cohort_definition_id
         OR on_treatment.index_date IS DISTINCT FROM
           cohort.cohort_start_date
         OR on_treatment.available_follow_up_end_date IS DISTINCT FROM
           cohort.cohort_end_date
    "
  )
  assert_true(
    as.numeric(integration_cohort_on_treatment_parity$n[[1L]]) == 0,
    paste0(
      "Integration results.cohort_on_treatment must match ",
      "results.nsaid_on_treatment on subject, arm, index date, and ",
      "on-treatment end date."
    )
  )
  assert_true(
    !file.exists(file.path(integration_dir, ".run.lock")),
    "Integration run must remove its lock after publication."
  )
  integration_staging_entries <- list.files(
    path = integration_dir,
    pattern = "^\\.run\\.staging\\.",
    all.files = TRUE
  )
  assert_true(
    length(integration_staging_entries) == 0L,
    "Integration run must not leave staging directories behind."
  )
} else {
  message(
    "Skipping end-to-end simulation check: omopsimR is not installed."
  )
}

cat("Simulated-cohort checks passed.\n")
