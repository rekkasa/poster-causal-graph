#!/usr/bin/env Rscript
#
# Acceptance checks for the CohortMethod study population handoff.
# Run from the restored project root with:
#   Rscript tests/check-nsaid-study-population.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")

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

fixture_subjects <- function() {
  subjects <- data.frame(
    person_id = c(
      "101", "102", "103", "104", "105", "106", "107", "108", "109",
      "110", "111", "112", "113", "9007199254740995", "9007199254740997"
    ),
    cohort_definition_id = c(
      1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 1L, 2L
    ),
    index_date = as.Date(c(
      "2020-02-29", "2021-06-15", "2022-03-10", "2023-04-20",
      "2019-07-04", "2024-01-15", "2018-11-30", "2017-08-22",
      "2016-05-05", "2020-01-10", "2021-02-01", "2021-08-10",
      "2020-07-01", "2021-01-10", "2022-05-05"
    )),
    year_of_birth = c(
      1980L, 1975L, 1990L, 1985L, 1970L, 1995L, 1960L, 1965L,
      1978L, 1968L, 1955L, 1962L, 1983L, 1950L, 1980L
    ),
    obs_end_offset = c(
      500L, 1L, 500L, 500L, 500L, 500L, 500L, 500L, 0L, 100L,
      400L, 400L, 400L, 400L, 400L
    ),
    death_offset = c(
      NA, NA, NA, NA, NA, 50L, 1L, 0L, NA, NA, NA, NA, NA, NA, NA
    ),
    bleed_offset = c(
      NA, 1L, 365L, NA, NA, NA, 1L, NA, NA, NA, 250L, 250L, NA, 20L, NA
    ),
    spell_style = c(
      rep("single", 10L), "overlap", "adjacent", "duplicate_nested",
      "single", "single"
    ),
    stringsAsFactors = FALSE
  )
  subjects$death_offset <- as.integer(subjects$death_offset)
  subjects$bleed_offset <- as.integer(subjects$bleed_offset)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects$raw_gi_offsets <- list(
    -10L, 1L, 365L, 366L, 0L, integer(0), 1L, integer(0), integer(0),
    c(-50L, 10L), 250L, 250L, -20L, 20L, integer(0)
  )
  subjects$raw_ulcer_offsets <- list(
    -100L, -365L, integer(0), integer(0), integer(0), -1L, integer(0),
    integer(0), integer(0), -50L, integer(0), integer(0), integer(0),
    -10L, integer(0)
  )
  subjects
}

fixture_derived <- function(subjects) {
  derived <- subjects
  derived$observation_end_date <- derived$index_date +
    derived$obs_end_offset
  derived$recorded_death_date <- derived$index_date + derived$death_offset
  derived$recorded_gi_bleed_date <- derived$index_date +
    derived$bleed_offset
  death_cap <- ifelse(is.na(derived$death_offset), 365L, derived$death_offset)
  derived$available_end_offset <- as.integer(
    pmin(365L, derived$obs_end_offset, death_cap)
  )
  derived$available_follow_up_end_date <- derived$index_date +
    derived$available_end_offset
  derived$follow_up_status <- ifelse(
    !is.na(derived$bleed_offset),
    "recorded_gi_bleed",
    ifelse(
      !is.na(derived$death_offset) & derived$death_offset <= 365L &
        derived$death_offset <= derived$obs_end_offset,
      "recorded_death_without_bleed",
      ifelse(
        derived$obs_end_offset < 365L,
        "observation_ended_without_recorded_event",
        "completed_without_recorded_event"
      )
    )
  )
  in_window <- function(offsets) {
    vapply(offsets, function(values) any(values >= -365L & values <= -1L),
      logical(1))
  }
  derived$prior_gi_bleed <- in_window(derived$raw_gi_offsets)
  derived$prior_peptic_ulcer <- in_window(derived$raw_ulcer_offsets)
  derived$age_years <- as.numeric(
    derived$index_date - as.Date(paste0(derived$year_of_birth, "-01-01"))
  ) / 365.25
  spell_starts <- c(
    single = -400L, overlap = -500L, adjacent = -420L,
    duplicate_nested = -450L
  )
  derived$spell_start_date <- derived$index_date +
    as.integer(spell_starts[derived$spell_style])
  derived$gender_concept_id <- 8507L
  derived$prior_hypertension <- FALSE
  derived$prior_cad <- FALSE
  derived
}

fixture_observation_periods <- function(derived) {
  rows <- list()
  add <- function(person_id, start_date, end_date) {
    rows[[length(rows) + 1L]] <<- data.frame(
      person_id = person_id,
      observation_period_start_date = as.Date(start_date),
      observation_period_end_date = as.Date(end_date),
      stringsAsFactors = FALSE
    )
  }
  for (index in seq_len(nrow(derived))) {
    person_id <- derived$person_id[[index]]
    index_date <- derived$index_date[[index]]
    style <- derived$spell_style[[index]]
    if (style == "single") {
      add(person_id, index_date - 400L, derived$observation_end_date[[index]])
    } else if (style == "overlap") {
      add(person_id, index_date - 500L, index_date + 200L)
      add(person_id, index_date - 100L, index_date + 400L)
    } else if (style == "adjacent") {
      add(person_id, index_date - 420L, index_date + 100L)
      add(person_id, index_date + 101L, index_date + 400L)
    } else if (style == "duplicate_nested") {
      add(person_id, index_date - 450L, index_date + 400L)
      add(person_id, index_date - 450L, index_date + 400L)
      add(person_id, index_date - 50L, index_date + 150L)
      add(person_id, index_date - 300L, index_date + 300L)
    } else {
      stop("Unknown fixture spell style: ", style, call. = FALSE)
    }
  }
  periods <- do.call(rbind, rows)
  periods$observation_period_id <- seq_len(nrow(periods))
  periods[, c(
    "observation_period_id", "person_id",
    "observation_period_start_date", "observation_period_end_date"
  )]
}

fixture_conditions <- function(derived) {
  rows <- list()
  add <- function(person_id, concept_id, condition_date) {
    rows[[length(rows) + 1L]] <<- data.frame(
      person_id = person_id,
      condition_concept_id = as.integer(concept_id),
      condition_start_date = as.Date(condition_date),
      stringsAsFactors = FALSE
    )
  }
  for (index in seq_len(nrow(derived))) {
    person_id <- derived$person_id[[index]]
    index_date <- derived$index_date[[index]]
    for (offset in derived$raw_gi_offsets[[index]]) {
      add(person_id, 192671L, index_date + offset)
    }
    for (offset in derived$raw_ulcer_offsets[[index]]) {
      add(person_id, 4027663L, index_date + offset)
    }
  }
  conditions <- do.call(rbind, rows)
  conditions$condition_occurrence_id <- seq_len(nrow(conditions))
  conditions[, c(
    "condition_occurrence_id", "person_id", "condition_concept_id",
    "condition_start_date"
  )]
}

create_fixture_db <- function(db_path, subjects = fixture_subjects()) {
  assert_true(
    !file.exists(db_path),
    paste0("Fixture database already exists: ", db_path, ".")
  )
  derived <- fixture_derived(subjects)
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE), dbdir = db_path
  )
  frame <- function(...) data.frame(..., stringsAsFactors = FALSE)
  append_table <- function(schema, table, data) {
    DBI::dbAppendTable(
      connection, DBI::Id(schema = schema, table = table), data
    )
  }
  tryCatch(
    {
      DBI::dbExecute(connection, "CREATE SCHEMA results")
      create_table <- function(name, columns) {
        DBI::dbExecute(connection, sprintf(
          "CREATE TABLE %s (%s)", name, paste(columns, collapse = ", ")
        ))
      }
      create_table("main.person", c(
        "person_id BIGINT", "year_of_birth INTEGER"
      ))
      create_table("main.condition_occurrence", c(
        "condition_occurrence_id BIGINT", "person_id BIGINT",
        "condition_concept_id INTEGER", "condition_type_concept_id INTEGER",
        "condition_status_concept_id INTEGER", "stop_reason VARCHAR",
        "provider_id BIGINT", "visit_occurrence_id BIGINT",
        "condition_start_date DATE", "condition_start_datetime TIMESTAMP",
        "condition_end_date DATE", "condition_end_datetime TIMESTAMP",
        "condition_source_value VARCHAR", "condition_source_concept_id INTEGER",
        "condition_status_source_value VARCHAR"
      ))
      create_table("main.observation_period", c(
        "observation_period_id BIGINT", "person_id BIGINT",
        "observation_period_start_date DATE", "observation_period_end_date DATE"
      ))
      create_table("main.concept", c(
        "concept_id INTEGER", "concept_name VARCHAR", "domain_id VARCHAR",
        "vocabulary_id VARCHAR", "concept_class_id VARCHAR",
        "standard_concept VARCHAR", "concept_code VARCHAR",
        "valid_start_date DATE", "valid_end_date DATE", "invalid_reason VARCHAR"
      ))
      create_table("results.cohort", c(
        "cohort_definition_id BIGINT", "subject_id BIGINT",
        "cohort_start_date DATE", "cohort_end_date DATE"
      ))
      create_table("results.nsaid_follow_up", c(
        "person_id BIGINT", "cohort_definition_id BIGINT", "arm VARCHAR",
        "index_date DATE", "age_years DOUBLE", "gender_concept_id INTEGER",
        "observation_end_date DATE", "recorded_death_date DATE",
        "available_follow_up_end_date DATE", "recorded_gi_bleed_date DATE",
        "follow_up_status VARCHAR", "prior_peptic_ulcer BOOLEAN",
        "prior_gi_bleed BOOLEAN", "prior_hypertension BOOLEAN",
        "prior_cad BOOLEAN"
      ))
      append_table("main", "concept", frame(
        concept_id = c(80180L, 4027663L, 192671L),
        concept_name = c("OA", "Ulcer", "GI bleed"),
        domain_id = "Condition", vocabulary_id = "SNOMED",
        concept_class_id = "Clinical Finding", standard_concept = "S",
        concept_code = c("80180", "4027663", "192671"),
        valid_start_date = as.Date("1970-01-01"),
        valid_end_date = as.Date("2099-12-31"),
        invalid_reason = NA_character_
      ))
      append_table("main", "person", frame(
        person_id = derived$person_id,
        year_of_birth = derived$year_of_birth
      ))
      append_table(
        "main", "observation_period",
        fixture_observation_periods(derived)
      )
      append_table(
        "main", "condition_occurrence",
        fixture_conditions(derived)
      )
      append_table("results", "cohort", frame(
        cohort_definition_id = derived$cohort_definition_id,
        subject_id = derived$person_id,
        cohort_start_date = derived$index_date,
        cohort_end_date = derived$available_follow_up_end_date
      ))
      append_table("results", "nsaid_follow_up", frame(
        person_id = derived$person_id,
        cohort_definition_id = derived$cohort_definition_id,
        arm = derived$arm,
        index_date = derived$index_date,
        age_years = derived$age_years,
        gender_concept_id = derived$gender_concept_id,
        observation_end_date = derived$observation_end_date,
        recorded_death_date = derived$recorded_death_date,
        available_follow_up_end_date = derived$available_follow_up_end_date,
        recorded_gi_bleed_date = derived$recorded_gi_bleed_date,
        follow_up_status = derived$follow_up_status,
        prior_peptic_ulcer = derived$prior_peptic_ulcer,
        prior_gi_bleed = derived$prior_gi_bleed,
        prior_hypertension = derived$prior_hypertension,
        prior_cad = derived$prior_cad
      ))
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(db_path, ".wal")),
    paste0("Closed fixture database must not have a WAL: ", db_path, ".")
  )
  derived
}

copy_fixture_db <- function(template_db, path, statements = character(0)) {
  copied <- file.copy(template_db, path, overwrite = TRUE, copy.mode = FALSE)
  assert_true(
    isTRUE(copied) && file.exists(path),
    paste0("Could not copy fixture database to ", path, ".")
  )
  Sys.chmod(path, mode = "0644")
  if (length(statements) > 0L) {
    connection <- DBI::dbConnect(
      drv = duckdb::duckdb(shared_home = FALSE), dbdir = path
    )
    tryCatch(
      {
        for (statement in statements) DBI::dbExecute(connection, statement)
      },
      finally = DBI::dbDisconnect(connection, shutdown = TRUE)
    )
  }
  assert_true(
    !file.exists(paste0(path, ".wal")),
    paste0("Closed fixture database must not have a WAL: ", path, ".")
  )
  path
}

read_source_snapshot <- function(db_path) {
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = db_path,
    read_only = TRUE
  )
  tryCatch(
    {
      schemas <- DBI::dbGetQuery(
        connection,
        paste(
          "SELECT lower(schema_name) AS name",
          "FROM information_schema.schemata ORDER BY name"
        )
      )$name
      tables <- DBI::dbGetQuery(
        connection,
        paste(
          "SELECT lower(table_schema) || '.' || lower(table_name) AS name",
          "FROM information_schema.tables ORDER BY name"
        )
      )$name
      list(schemas = schemas, tables = tables)
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
}

list_task005_scratch <- function() {
  sort(list.files(
    tempdir(),
    pattern = "^dag-baseline-covariates-",
    full.names = TRUE
  ))
}

expected_canonical <- function(derived) {
  canonical <- data.frame(
    person_id = as.character(derived$person_id),
    cohort_definition_id = as.integer(derived$cohort_definition_id),
    arm = as.character(derived$arm),
    follow_up_status = as.character(derived$follow_up_status),
    prior_gi_bleed = as.logical(derived$prior_gi_bleed),
    index_date = as.Date(derived$index_date),
    spell_start_date = as.Date(derived$spell_start_date),
    observation_end_date = as.Date(derived$observation_end_date),
    available_follow_up_end_date =
      as.Date(derived$available_follow_up_end_date),
    recorded_death_date = as.Date(derived$recorded_death_date),
    recorded_gi_bleed_date = as.Date(derived$recorded_gi_bleed_date),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  canonical <- canonical[order(canonical$person_id), , drop = FALSE]
  rownames(canonical) <- NULL
  canonical
}

expected_arm_summary <- function(canonical) {
  zero_days <- canonical$available_follow_up_end_date ==
    canonical$index_date
  events <- !is.na(canonical$recorded_gi_bleed_date)
  rows <- lapply(c(1L, 2L), function(arm_id) {
    in_arm <- canonical$cohort_definition_id == arm_id
    retained <- in_arm & !zero_days
    data.frame(
      cohort_definition_id = arm_id,
      arm = c("celecoxib", "non_selective_nsaid")[[arm_id]],
      n_prepared = as.integer(sum(in_arm)),
      n_ingested = as.integer(sum(in_arm)),
      n_zero_days_at_risk = as.integer(sum(in_arm & zero_days)),
      n_at_risk = as.integer(sum(retained)),
      n_events = as.integer(sum(retained & events)),
      n_prior_gi_bleed_at_risk = as.integer(sum(
        retained & canonical$prior_gi_bleed
      )),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

column_type_ok <- function(observed, expected) {
  if (inherits(expected, "Date")) return(inherits(observed, "Date"))
  if (is.character(expected)) return(is.character(observed))
  if (is.logical(expected)) return(is.logical(observed))
  TRUE
}

column_bad <- function(observed, expected, tolerance = 1e-8) {
  if (is.character(expected) || is.logical(expected)) {
    same <- !is.na(observed) & !is.na(expected) & observed == expected
  } else {
    a <- as.numeric(observed)
    e <- as.numeric(expected)
    same <- !is.na(a) & !is.na(e) &
      abs(a - e) <= tolerance * pmax(1, abs(e))
  }
  !((is.na(observed) & is.na(expected)) | same)
}

column_equal <- function(observed, expected) {
  length(observed) == length(expected) &&
    column_type_ok(observed, expected) &&
    !any(column_bad(observed, expected))
}

format_scalar <- function(value) {
  if (is.na(value)) return("NA")
  if (inherits(value, "Date")) return(format(value, "%Y-%m-%d"))
  as.character(value)
}

column_detail <- function(observed, expected) {
  if (length(observed) != length(expected)) {
    return(sprintf(
      "length mismatch (expected %d, observed %d)",
      length(expected), length(observed)
    ))
  }
  if (!column_type_ok(observed, expected)) {
    return(sprintf(
      "type mismatch (expected %s, observed %s)",
      paste(class(expected), collapse = "/"),
      paste(class(observed), collapse = "/")
    ))
  }
  index <- which(column_bad(observed, expected))[[1L]]
  sprintf("row %d mismatch (expected %s, observed %s)", index,
    format_scalar(expected[index]), format_scalar(observed[index]))
}

assert_table_equal <- function(
    actual, expected, label, key = NULL, ordered = FALSE,
    exact_columns = FALSE, integer_columns = character(0)) {
  fail <- function(...) stop(paste0(label, ": ", ...), call. = FALSE)
  if (!is.data.frame(actual)) fail("expected a data frame.")
  missing_columns <- setdiff(names(expected), names(actual))
  if (length(missing_columns) > 0L) {
    fail("missing column(s) ", paste(missing_columns, collapse = ", "), ".")
  }
  if (exact_columns && !setequal(names(actual), names(expected))) {
    fail("columns must be exactly ", paste(names(expected), collapse = ", "), ".")
  }
  aligned <- actual
  if (!is.null(key)) {
    key_values <- if (length(key) == 1L) {
      function(data) data[[key]]
    } else {
      function(data) do.call(
        paste,
        c(lapply(key, function(column) as.character(data[[column]])), sep = "|")
      )
    }
    actual_key <- key_values(actual)
    expected_key <- key_values(expected)
    if (anyNA(actual_key) || anyNA(expected_key)) {
      fail("key ", paste(key, collapse = ", "), " must be nonmissing.")
    }
    duplicate <- anyDuplicated(actual_key)
    if (duplicate > 0L) {
      fail("duplicate key ", format_scalar(actual_key[[duplicate]]), ".")
    }
    if (ordered) {
      if (length(actual_key) != length(expected_key)) {
        fail("expected ", length(expected_key), " rows, observed ",
          length(actual_key), ".")
      }
      if (any(actual_key != expected_key)) {
        index <- which(actual_key != expected_key)[[1L]]
        fail("key order mismatch at row ", index, " (expected ",
          format_scalar(expected_key[index]), ", observed ",
          format_scalar(actual_key[index]), ").")
      }
    } else {
      matches <- match(expected_key, actual_key)
      if (anyNA(matches)) {
        absent <- which(is.na(matches))[[1L]]
        fail("missing expected key ", format_scalar(expected_key[absent]), ".")
      }
      if (length(actual_key) != length(expected_key)) {
        extra <- setdiff(actual_key, expected_key)
        fail("unexpected extra key ", format_scalar(extra[[1L]]), ".")
      }
      aligned <- actual[matches, , drop = FALSE]
    }
  } else if (nrow(actual) != nrow(expected)) {
    fail("expected ", nrow(expected), " rows, observed ", nrow(actual), ".")
  }
  for (column in names(expected)) {
    if (column_equal(aligned[[column]], expected[[column]])) next
    key_detail <- ""
    if (!is.null(key) &&
        length(aligned[[column]]) == length(expected[[column]]) &&
        column_type_ok(aligned[[column]], expected[[column]])) {
      index <- which(column_bad(aligned[[column]], expected[[column]]))[[1L]]
      keys <- vapply(key, function(name) paste0(
        name, "=", format_scalar(aligned[[name]][index])
      ), character(1))
      key_detail <- paste0("for ", paste(keys, collapse = ", "), " ")
    }
    fail(column, " ", key_detail,
      column_detail(aligned[[column]], expected[[column]]), ".")
  }
  for (column in integer_columns) {
    if (!is.integer(aligned[[column]])) fail(column, " must have integer type.")
  }
  invisible(aligned)
}

make_study_callback <- function(expected_map, capture) {
  force(expected_map)
  function(study) {
    fields <- c(
      "cohort_method_data", "population", "covariate_map",
      "arm_summary", "zero_days_at_risk"
    )
    assert_true(
      is.list(study) && identical(sort(names(study)), sort(fields)),
      "Callback study payload must contain the five planned fields."
    )
    cmd <- study$cohort_method_data
    assert_true(
      inherits(cmd, "CohortMethodData") &&
        all(vapply(
          study[c("population", "covariate_map", "arm_summary",
            "zero_days_at_risk")],
          is.data.frame, logical(1)
        )),
      "Callback values must have planned CohortMethod and data-frame types."
    )
    assert_true(
      identical(study$covariate_map, expected_map),
      "Callback covariate_map must equal the Task 005 resolved map."
    )
    assert_true(
      isTRUE(Andromeda::isValidAndromeda(cmd)),
      "CohortMethodData must be live while the callback runs."
    )
    assert_true(
      !is.null(attr(study$population, "metaData")),
      "Callback population must retain CohortMethod metadata."
    )
    capture$cohort_method_data <- cmd
    capture$backing_path <- tryCatch(
      cmd@driver@dbdir, error = function(error) NA_character_
    )
    collect <- function(name) as.data.frame(dplyr::collect(cmd[[name]]))
    list(
      cohorts = collect("cohorts"),
      outcomes = collect("outcomes"),
      covariates = collect("covariates"),
      population = study$population,
      covariate_map = study$covariate_map,
      arm_summary = study$arm_summary,
      zero_days_at_risk = study$zero_days_at_risk
    )
  }
}

assert_study_result <- function(actual, canonical, derived, expected_map, label) {
  derived_match <- derived[
    match(canonical$person_id, derived$person_id), , drop = FALSE
  ]
  cohorts <- actual$cohorts
  assert_table_equal(
    cohorts,
    data.frame(
      personId = canonical$person_id,
      treatment = as.numeric(
        ifelse(canonical$cohort_definition_id == 1L, 1, 0)
      ),
      cohortStartDate = canonical$index_date,
      daysFromObsStart = as.numeric(
        canonical$index_date - canonical$spell_start_date
      ),
      daysToCohortEnd = as.numeric(
        canonical$available_follow_up_end_date - canonical$index_date
      ),
      daysToObsEnd = as.numeric(
        canonical$observation_end_date - canonical$index_date
      ),
      stringsAsFactors = FALSE
    ),
    paste0(label, " cohorts"), key = "personId"
  )
  assert_true(
    !anyNA(cohorts$rowId) && !anyDuplicated(cohorts$rowId),
    paste0(label, ": cohorts rowId must be unique and nonmissing.")
  )
  row_by_person <- stats::setNames(cohorts$rowId, cohorts$personId)
  events <- canonical[!is.na(canonical$recorded_gi_bleed_date), , drop = FALSE]
  assert_table_equal(
    actual$outcomes,
    data.frame(
      rowId = unname(row_by_person[events$person_id]),
      outcomeId = rep(3, nrow(events)),
      daysToEvent = as.numeric(
        events$recorded_gi_bleed_date - events$index_date
      ),
      stringsAsFactors = FALSE
    ),
    paste0(label, " outcomes"), key = "rowId", exact_columns = TRUE
  )
  age_id <- as.integer(
    expected_map$covariate_id[expected_map$binding_type == "demographics"]
  )
  ulcer_id <- as.integer(
    expected_map$covariate_id[expected_map$binding_type == "capr"]
  )
  ulcer_positive <- vapply(
    derived_match$raw_ulcer_offsets,
    function(offsets) any(offsets >= -365L & offsets <= -1L),
    logical(1)
  )
  expected_covariates <- rbind(
    data.frame(
      rowId = unname(row_by_person[canonical$person_id]),
      covariateId = rep(age_id, nrow(canonical)),
      covariateValue = as.numeric(
        as.integer(format(canonical$index_date, "%Y")) -
          derived_match$year_of_birth
      ),
      stringsAsFactors = FALSE
    ),
    data.frame(
      rowId = unname(row_by_person[canonical$person_id[ulcer_positive]]),
      covariateId = rep(ulcer_id, sum(ulcer_positive)),
      covariateValue = rep(1, sum(ulcer_positive)),
      stringsAsFactors = FALSE
    )
  )
  assert_table_equal(
    actual$covariates, expected_covariates,
    paste0(label, " covariates"), key = c("rowId", "covariateId")
  )
  population <- actual$population
  assert_true(
    !("personId" %in% names(population)) &&
      !is.null(attr(population, "metaData")),
    paste0(label, ": population must retain metadata and omit personId.")
  )
  retained <- canonical[
    canonical$available_follow_up_end_date > canonical$index_date, ,
    drop = FALSE
  ]
  risk_time <- as.numeric(
    retained$available_follow_up_end_date - retained$index_date
  )
  event_flag <- !is.na(retained$recorded_gi_bleed_date)
  event_day <- as.numeric(
    retained$recorded_gi_bleed_date - retained$index_date
  )
  assert_table_equal(
    population,
    data.frame(
      rowId = unname(row_by_person[retained$person_id]),
      treatment = as.numeric(
        ifelse(retained$cohort_definition_id == 1L, 1, 0)
      ),
      cohortStartDate = retained$index_date,
      riskStart = rep(1, nrow(retained)),
      riskEnd = risk_time,
      outcomeCount = as.integer(event_flag),
      timeAtRisk = risk_time,
      daysToEvent = event_day,
      survivalTime = as.numeric(ifelse(event_flag, event_day, risk_time)),
      stringsAsFactors = FALSE
    ),
    paste0(label, " population"), key = "rowId"
  )
  assert_table_equal(
    actual$arm_summary, expected_arm_summary(canonical),
    paste0(label, " arm_summary"), key = "cohort_definition_id",
    ordered = TRUE, exact_columns = TRUE,
    integer_columns = c(
      "cohort_definition_id", "n_prepared", "n_ingested",
      "n_zero_days_at_risk", "n_at_risk", "n_events",
      "n_prior_gi_bleed_at_risk"
    )
  )
  zero_days <- canonical[
    canonical$available_follow_up_end_date == canonical$index_date, ,
    drop = FALSE
  ]
  assert_table_equal(
    actual$zero_days_at_risk, zero_days,
    paste0(label, " zero_days_at_risk"), key = "person_id",
    ordered = TRUE, exact_columns = TRUE
  )
  invisible(TRUE)
}

assert_source_unchanged <- function(
    db_path, hash_before, snapshot_before, label) {
  assert_true(
    identical(source_md5(db_path), hash_before) &&
      identical(read_source_snapshot(db_path), snapshot_before) &&
      !file.exists(paste0(db_path, ".wal")),
    paste0(
      label,
      ": source bytes, tables and no-WAL state must remain unchanged."
    )
  )
  assert_true(
    !("dag_study_cdm" %in% snapshot_before$schemas) &&
      !any(grepl(
        "^dag_study_cdm\\.|^results\\.dag_gi_bleed_outcome$",
        snapshot_before$tables
      )),
    paste0(label, ": source must not contain staged schema or endpoint table.")
  )
  invisible(TRUE)
}

assert_callback_closed <- function(capture, label) {
  assert_true(
    !is.null(capture$cohort_method_data) &&
      isFALSE(Andromeda::isValidAndromeda(capture$cohort_method_data)),
    paste0(label, ": live CohortMethodData must be closed after callback.")
  )
  if (
    is.character(capture$backing_path) &&
      length(capture$backing_path) == 1L &&
      !is.na(capture$backing_path) &&
      nzchar(capture$backing_path)
  ) {
    assert_true(
      !file.exists(capture$backing_path),
      paste0(label, ": Andromeda backing file must be removed.")
    )
  }
  invisible(TRUE)
}

run_nsaid_study_population_checks <- function() {
  required_packages <- c(
    "CausalGraph", "Capr", "CirceR", "CohortGenerator", "DatabaseConnector",
    "FeatureExtraction", "CohortMethod", "Andromeda", "DBI", "duckdb",
    "dplyr", "openssl", "fs"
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
  old_options <- options(errorReportFileLocation = tempdir())
  on.exit(options(old_options), add = TRUE)
  scratch_root <- tempfile("nsaid-study-population-")
  dir.create(scratch_root)
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)

  graph <- build_review_causal_graph()
  expected_map <- resolve_dag_baseline_covariates(graph)$covariate_map
  derived <- fixture_derived(fixture_subjects())
  has_raw_gi <- function(offset) {
    any(vapply(derived$raw_gi_offsets, function(v) offset %in% v, logical(1)))
  }
  bigints <- derived[
    derived$person_id %in% c("9007199254740995", "9007199254740997"),
    ,
    drop = FALSE
  ]
  assert_true(
    all(c(1L, 2L) %in% derived$cohort_definition_id) &&
      all(c(1L, 365L) %in% derived$bleed_offset) &&
      any(derived$death_offset == derived$bleed_offset &
        derived$bleed_offset == 1L, na.rm = TRUE) &&
      any(derived$death_offset == 0L, na.rm = TRUE) &&
      any(derived$obs_end_offset == 0L & is.na(derived$death_offset)) &&
      all(c("overlap", "adjacent", "duplicate_nested") %in%
        derived$spell_style) &&
      has_raw_gi(0L) && has_raw_gi(366L) && has_raw_gi(10L) &&
      all(vapply(
        c(1L, 2L),
        function(arm_id) any(
          derived$prior_gi_bleed & derived$cohort_definition_id == arm_id
        ),
        logical(1)
      )) &&
      nrow(bigints) == 2L &&
      any(is.na(bigints$recorded_gi_bleed_date)) &&
      any(!is.na(bigints$recorded_gi_bleed_date)) &&
      identical(
        as.numeric(bigints$person_id[[1L]]),
        as.numeric(bigints$person_id[[2L]])
      ),
    "Fixture coverage missing from boundary, spell-style or BIGINT cases."
  )

  template_db <- file.path(scratch_root, "template.duckdb")
  create_fixture_db(template_db, fixture_subjects())
  fixture_copy <- function(name, statements = character(0), read_only = TRUE) {
    path <- copy_fixture_db(
      template_db,
      file.path(scratch_root, paste0(name, ".duckdb")),
      statements
    )
    if (read_only) Sys.chmod(path, mode = "0444")
    path
  }

  run_study <- function(db_path, callback, label) {
    scratch_before <- list_task005_scratch()
    option_before <- getOption("errorReportFileLocation")
    result <- with_nsaid_study_population(graph, db_path, callback)
    assert_true(
      identical(list_task005_scratch(), scratch_before),
      paste0(label, ": Task 005 scratch directories must not leak.")
    )
    assert_true(
      identical(getOption("errorReportFileLocation"), option_before),
      paste0(label, ": errorReportFileLocation must be restored.")
    )
    result
  }
  expect_study_error <- function(
      db_path, callback, pattern, message, mentions, label) {
    scratch_before <- list_task005_scratch()
    option_before <- getOption("errorReportFileLocation")
    expect_error_matching(
      with_nsaid_study_population(graph, db_path, callback),
      pattern, message, mentions
    )
    assert_true(
      identical(list_task005_scratch(), scratch_before) &&
        identical(getOption("errorReportFileLocation"), option_before),
      paste0(label, ": scratch must be clean and SQL options restored.")
    )
    invisible(TRUE)
  }

  # Base handoff with a read-only source.
  base_db <- fixture_copy("base-read-only")
  base_hash <- source_md5(base_db)
  base_snapshot <- read_source_snapshot(base_db)
  base_capture <- new.env(parent = emptyenv())
  base_result <- run_study(
    base_db,
    make_study_callback(expected_map, base_capture),
    "Base study population"
  )
  assert_study_result(
    base_result, expected_canonical(derived), derived, expected_map,
    "Base study population"
  )
  assert_callback_closed(base_capture, "Base study population")
  assert_source_unchanged(
    base_db, base_hash, base_snapshot, "Base study population"
  )

  # Edge scenarios in one table: zero events, single arm/event, no risk rows.
  zero_derived <- derived
  zero_derived$bleed_offset <- rep(NA_integer_, nrow(zero_derived))
  zero_derived$recorded_gi_bleed_date <-
    zero_derived$index_date + NA_integer_
  zero_derived$follow_up_status <- ifelse(
    !is.na(zero_derived$death_offset) &
      zero_derived$death_offset <= 365L &
      zero_derived$death_offset <= zero_derived$obs_end_offset,
    "recorded_death_without_bleed",
    ifelse(
      zero_derived$obs_end_offset < 365L,
      "observation_ended_without_recorded_event",
      "completed_without_recorded_event"
    )
  )
  single_derived <- derived[derived$person_id == "103", , drop = FALSE]
  rownames(single_derived) <- NULL
  no_risk_derived <- derived[
    derived$person_id %in% c("108", "109"), ,
    drop = FALSE
  ]
  rownames(no_risk_derived) <- NULL
  edge_scenarios <- list(
    list(
      name = "zero-events", derived = zero_derived, label = "Zero events",
      statements = paste(
        "UPDATE results.nsaid_follow_up SET recorded_gi_bleed_date = NULL,",
        "follow_up_status = CASE",
        "WHEN recorded_death_date IS NOT NULL",
        "AND recorded_death_date <= index_date + 365",
        "AND recorded_death_date <= observation_end_date",
        "THEN 'recorded_death_without_bleed'",
        "WHEN observation_end_date < index_date + 365",
        "THEN 'observation_ended_without_recorded_event'",
        "ELSE 'completed_without_recorded_event' END"
      )
    ),
    list(
      name = "single-arm-single-event", derived = single_derived,
      label = "Single arm and event",
      statements = c(
        "DELETE FROM results.cohort WHERE subject_id <> 103",
        "DELETE FROM results.nsaid_follow_up WHERE person_id <> 103"
      )
    ),
    list(
      name = "no-positive-risk", derived = no_risk_derived,
      label = "No positive-risk rows",
      statements = c(
        "DELETE FROM results.cohort WHERE subject_id NOT IN (108, 109)",
        "DELETE FROM results.nsaid_follow_up WHERE person_id NOT IN (108, 109)"
      )
    )
  )
  for (scenario in edge_scenarios) {
    capture <- new.env(parent = emptyenv())
    result <- run_study(
      fixture_copy(scenario$name, scenario$statements),
      make_study_callback(expected_map, capture), scenario$label
    )
    assert_study_result(
      result, expected_canonical(scenario$derived), scenario$derived,
      expected_map, scenario$label
    )
    assert_callback_closed(capture, scenario$label)
  }

  # Invalid runs must be rejected before the callback.
  expect_error_matching(
    with_nsaid_study_population(graph, base_db, "not a function"),
    "run|function",
    "A non-function callback must be rejected before staging."
  )

  sql_case <- function(name, statements, pattern, mentions = character(0)) {
    list(name = name, statements = statements, pattern = pattern,
      mentions = mentions)
  }
  invalid_cases <- list(
    sql_case("missing-follow-up-table",
      "DROP TABLE results.nsaid_follow_up", "nsaid_follow_up", "nsaid_follow_up"),
    sql_case("missing-observation-period-table",
      "DROP TABLE main.observation_period",
      "observation_period|phenotype|generate|ulcer"),
    sql_case("missing-follow-up-column",
      "ALTER TABLE results.nsaid_follow_up DROP COLUMN recorded_gi_bleed_date",
      "recorded_gi_bleed_date|missing|column", "recorded_gi_bleed_date"),
    sql_case("wrong-follow-up-date-type", c(
      "ALTER TABLE results.nsaid_follow_up RENAME TO nsaid_follow_up_old",
      paste("CREATE TABLE results.nsaid_follow_up AS",
        "SELECT person_id, cohort_definition_id, arm,",
        "CAST(index_date AS VARCHAR) AS index_date, age_years,",
        "gender_concept_id, observation_end_date, recorded_death_date,",
        "available_follow_up_end_date, recorded_gi_bleed_date,",
        "follow_up_status, prior_peptic_ulcer, prior_gi_bleed,",
        "prior_hypertension, prior_cad FROM results.nsaid_follow_up_old"),
      "DROP TABLE results.nsaid_follow_up_old"),
      "index_date|DATE|schema|type", "index_date"),
    sql_case("null-canonical-index-date", paste(
      "UPDATE results.nsaid_follow_up SET index_date = NULL",
      "WHERE person_id = 101"),
      "index_date|missing|NULL|invalid|date", "101"),
    sql_case("nonfinite-canonical-date", paste(
      "UPDATE results.nsaid_follow_up",
      "SET observation_end_date = DATE 'infinity'",
      "WHERE person_id = 101"),
      "observation_end_date|finite|invalid|date", "101"),
    sql_case("reversed-observation-dates", paste(
      "UPDATE main.observation_period SET observation_period_end_date =",
      "observation_period_start_date - 1 WHERE person_id = 101"),
      "observation_period|date|revers|order|valid", "observation_period"),
    sql_case("missing-canonical-row",
      "DELETE FROM results.nsaid_follow_up WHERE person_id = 101",
      "parity|missing|mismatch|disagree|canonical|follow", "101"),
    sql_case("duplicate-canonical-row", paste(
      "INSERT INTO results.nsaid_follow_up SELECT * FROM",
      "results.nsaid_follow_up WHERE person_id = 101"),
      "duplicate|one row per person", "nsaid_follow_up"),
    sql_case("wrong-prepared-arm", paste(
      "UPDATE results.cohort SET cohort_definition_id = 2",
      "WHERE subject_id = 101"),
      "arm|cohort_definition_id|mismatch|disagree|parity", "101"),
    sql_case("wrong-prepared-end-date", paste(
      "UPDATE results.cohort SET cohort_end_date = cohort_end_date + 1",
      "WHERE subject_id = 103"),
      "end|date|mismatch|disagree|parity", "103"),
    sql_case("event-on-index-day", paste(
      "UPDATE results.nsaid_follow_up SET recorded_gi_bleed_date = index_date,",
      "follow_up_status = 'recorded_gi_bleed' WHERE person_id = 101"),
      "bleed|window|days|follow-up", "nsaid_follow_up"),
    sql_case("event-after-window", paste(
      "UPDATE results.nsaid_follow_up",
      "SET recorded_gi_bleed_date = available_follow_up_end_date + 1,",
      "follow_up_status = 'recorded_gi_bleed' WHERE person_id = 103"),
      "bleed|window|days|follow-up", "nsaid_follow_up"),
    sql_case("gap-not-bridged", c(
      "DELETE FROM main.observation_period WHERE person_id = 111",
      paste("INSERT INTO main.observation_period SELECT 9001, person_id,",
        "index_date - 500, index_date + 200",
        "FROM results.nsaid_follow_up WHERE person_id = 111"),
      paste("INSERT INTO main.observation_period SELECT 9002, person_id,",
        "index_date + 202, index_date + 400",
        "FROM results.nsaid_follow_up WHERE person_id = 111")),
      "spell|observation_period|gap|covering|end", "111"),
    sql_case("observation-end-outside-spell", c(
      "DELETE FROM main.observation_period WHERE person_id = 112",
      paste("INSERT INTO main.observation_period SELECT 9003, person_id,",
        "index_date - 420, index_date + 100",
        "FROM results.nsaid_follow_up WHERE person_id = 112"),
      paste("INSERT INTO main.observation_period SELECT 9004, person_id,",
        "index_date + 101, index_date + 300",
        "FROM results.nsaid_follow_up WHERE person_id = 112")),
      "spell|observation_period|end|covering", "112"),
    sql_case("staged-schema-collision", "CREATE SCHEMA DAG_STUDY_CDM",
      "dag_study_cdm|collision|exist|already", "dag_study_cdm"),
    sql_case("endpoint-table-collision",
      "CREATE VIEW results.DAG_GI_BLEED_OUTCOME AS SELECT 1 AS x",
      "dag_gi_bleed_outcome|collision|exist|already", "dag_gi_bleed_outcome")
  )
  for (case in invalid_cases) {
    case_db <- fixture_copy(case$name, case$statements)
    called <- new.env(parent = emptyenv())
    called$flag <- FALSE
    callback <- function(study) {
      called$flag <- TRUE
      stop("invalid-case callback must not run", call. = FALSE)
    }
    expect_study_error(
      case_db, callback, case$pattern,
      paste0("Invalid case '", case$name, "' must fail closed."),
      case$mentions, case$name
    )
    assert_true(
      !called$flag,
      paste0(case$name, ": callback must not run for invalid input.")
    )
  }

  direct_db <- fixture_copy(
    "direct-missing-observation-period",
    "DROP TABLE main.observation_period",
    read_only = FALSE
  )
  direct_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = direct_db
  )
  direct_stage_error <- tryCatch(
    capture_error(stage_nsaid_study_inputs(direct_con)),
    finally = DBI::dbDisconnect(direct_con, shutdown = TRUE)
  )
  assert_true(
    !is.null(direct_stage_error) &&
      grepl(
        "observation_period",
        conditionMessage(direct_stage_error),
        ignore.case = TRUE
      ),
    "Staging must name the missing main.observation_period table."
  )

  # Intentional callback failure must close data and preserve source/scratch.
  failure_db <- fixture_copy("callback-failure")
  failure_hash <- source_md5(failure_db)
  failure_snapshot <- read_source_snapshot(failure_db)
  failure_capture <- new.env(parent = emptyenv())
  failure_error <- capture_error(
    run_study(
      failure_db,
      function(study) {
        failure_capture$cohort_method_data <- study$cohort_method_data
        failure_capture$backing_path <- tryCatch(
          study$cohort_method_data@driver@dbdir,
          error = function(error) NA_character_
        )
        assert_true(
          isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)),
          "Failing callback must receive a live CohortMethodData handle."
        )
        stop("intentional study callback failure")
      },
      "Callback failure"
    )
  )
  assert_true(
    !is.null(failure_error) &&
      grepl(
        "intentional study callback failure",
        conditionMessage(failure_error),
        fixed = TRUE
      ),
    "Callback errors must propagate after cleanup."
  )
  assert_callback_closed(failure_capture, "Callback failure")
  assert_source_unchanged(
    failure_db, failure_hash, failure_snapshot, "Callback failure"
  )

  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_nsaid_study_population_checks()
  cat("NSAID study population checks passed.\n")
}
