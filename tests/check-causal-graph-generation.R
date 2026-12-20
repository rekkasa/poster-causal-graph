#!/usr/bin/env Rscript
#
# Independent acceptance checks for the CausalGraph cohort-generation review.
# Run from the restored project root with:
#   Rscript tests/check-causal-graph-generation.R

source("scripts/review-causal-graph-generation.R")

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

# ---------------------------------------------------------------------------
# CLI argument parsing
# ---------------------------------------------------------------------------
default_args <- parse_review_args(character(0))
assert_true(
  identical(
    default_args,
    list(
      db_path = "simulation-output/gp-50000-20261217/omopsim.duckdb",
      out_csv = NULL
    )
  ),
  "Zero CLI arguments must select the default database and output."
)

one_arg <- parse_review_args("custom.duckdb")
assert_true(
  identical(
    one_arg,
    list(db_path = "custom.duckdb", out_csv = NULL)
  ),
  "One CLI argument must select only the database path."
)

two_args <- parse_review_args(c("custom.duckdb", "diagnostics.csv"))
assert_true(
  identical(
    two_args,
    list(db_path = "custom.duckdb", out_csv = "diagnostics.csv")
  ),
  "Two CLI arguments must select the database and output paths."
)

expect_error(
  parse_review_args(c("a", "b", "c")),
  "Usage:",
  "More than two CLI arguments must fail with usage."
)
expect_error(
  parse_review_args(""),
  "Usage:",
  "A blank database argument must fail."
)
expect_error(
  parse_review_args(c("db.duckdb", "   ")),
  "Usage:",
  "A whitespace-only output argument must fail."
)
expect_error(
  parse_review_args(NA_character_),
  "Usage:",
  "An NA CLI argument must fail."
)

expect_error(
  validate_sql_identifier(c("results", "main"), "identifier"),
  "SQL identifier",
  "Multiple SQL identifier values must be rejected."
)
expect_error(
  validate_sql_identifier(NA_character_, "identifier"),
  "SQL identifier",
  "An NA SQL identifier must be rejected."
)

# ---------------------------------------------------------------------------
# SQL identifier validation
# ---------------------------------------------------------------------------
valid_identifiers <- c("main", "results", "cg_review_cohort", "_x1", "A_B_9")
for (identifier in valid_identifiers) {
  assert_true(
    identical(
      validate_sql_identifier(identifier, "identifier"),
      identifier
    ),
    paste0("Valid SQL identifier should be accepted: ", identifier)
  )
}

invalid_identifiers <- c(
  "",
  " ",
  "main.results",
  "results;DROP TABLE person",
  "my table",
  "1abc",
  "table-name",
  "table'name"
)
for (identifier in invalid_identifiers) {
  expect_error(
    validate_sql_identifier(identifier, "identifier"),
    "SQL identifier",
    paste0("Invalid SQL identifier should be rejected: ", identifier)
  )
}

# ---------------------------------------------------------------------------
# Diagnostics aggregation against an in-memory DuckDB fixture
# ---------------------------------------------------------------------------
check_diagnostics <- function(con) {
  invisible(DBI::dbExecute(
    con,
    "CREATE SCHEMA results"
  ))
  invisible(DBI::dbExecute(
    con,
    "
    CREATE TABLE results.cg_review_cohort (
      cohort_definition_id INTEGER NOT NULL,
      subject_id BIGINT NOT NULL
    )
    "
  ))
  invisible(DBI::dbExecute(
    con,
    "
    INSERT INTO results.cg_review_cohort VALUES
      (1, 101), (1, 101), (1, 102), (2, 201), (2, 202)
    "
  ))
  generation_result <- data.frame(
    node = c(
      "Recorded prior GI bleeding",
      "Recorded prior peptic ulcer disease",
      "NSAID initiation choice"
    ),
    cohortId = c(3L, 1L, 2L),
    binding_type = rep("capr", 3L),
    row_count = c(0L, 3L, 2L),
    alias = c(
      "giBleedStarts",
      "ulcerStarts",
      "celecoxibStarts"
    ),
    stringsAsFactors = FALSE
  )

diagnostics <- summarise_generated_cohorts(
  con = con,
  generation_result = generation_result,
  results_schema = "results",
  cohort_table = "cg_review_cohort"
  )
assert_true(
  identical(
    names(diagnostics),
    c(
      "cohort_id",
      "node",
      "alias",
      "binding_type",
      "n_distinct_patients",
      "n_episodes"
    )
  ),
  "Diagnostics must contain the expected columns in order."
)
assert_true(
  identical(diagnostics$cohort_id, c(1L, 2L, 3L)),
  "Diagnostics must be ordered by cohort_id."
)
assert_true(
  identical(diagnostics$n_distinct_patients, c(2L, 2L, 0L)),
  "Distinct-patient counts must include multi-episode and empty cohorts."
)
assert_true(
  identical(diagnostics$n_episodes, c(3L, 2L, 0L)),
  "Episode counts must include multi-episode and empty cohorts."
)
assert_true(
  diagnostics$n_episodes[[1L]] >
    diagnostics$n_distinct_patients[[1L]],
  "Repeated subjects must yield more episodes than distinct patients."
)
assert_true(
  diagnostics$n_episodes[[2L]] ==
    diagnostics$n_distinct_patients[[2L]],
  "Single-episode cohorts must have equal episode and distinct counts."
)
assert_true(
  identical(
    diagnostics$node,
    c(
      "Recorded prior peptic ulcer disease",
      "NSAID initiation choice",
      "Recorded prior GI bleeding"
    )
  ),
  "Diagnostics must retain each cohort's node."
)
assert_true(
  identical(
    diagnostics$alias,
    c("ulcerStarts", "celecoxibStarts", "giBleedStarts")
  ),
  "Diagnostics must retain each cohort's alias."
)
assert_true(
  identical(diagnostics$binding_type, rep("capr", 3L)),
  "Diagnostics must retain each cohort's binding type."
)

empty_generation_result <- generation_result[0L, , drop = FALSE]
empty_diagnostics <- summarise_generated_cohorts(
  con = con,
  generation_result = empty_generation_result,
  results_schema = "results",
  cohort_table = "cg_review_cohort"
)
assert_true(
  nrow(empty_diagnostics) == 0L,
  "An empty generation result must return a zero-row diagnostics table."
)
assert_true(
  identical(
    vapply(empty_diagnostics, typeof, character(1)),
    c(
      cohort_id = "integer",
      node = "character",
      alias = "character",
      binding_type = "character",
      n_distinct_patients = "integer",
      n_episodes = "integer"
    )
  ),
  "A zero-row diagnostics table must preserve the output column types."
)
zero_diagnostics <- summarise_generated_cohorts(
  con = con,
  generation_result = empty_generation_result,
  results_schema = "results",
  cohort_table = "never_created"
)
assert_true(
  nrow(zero_diagnostics) == 0L && ncol(zero_diagnostics) == 6L,
  "A zero-row result with a nonexistent cohort table must succeed."
)

mismatched_result <- generation_result
mismatched_result$row_count[
  mismatched_result$cohortId == 1L
] <- 999L
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = mismatched_result,
    results_schema = "results",
    cohort_table = "cg_review_cohort"
  ),
  "mismatch",
  "A row_count mismatch against the SQL table must fail."
)

duplicate_result <- rbind(
  generation_result,
  generation_result[1L, , drop = FALSE]
)
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = duplicate_result,
    results_schema = "results",
    cohort_table = "cg_review_cohort"
  ),
  "duplicate cohortId",
  "Duplicate cohortId values in generation_result must fail."
)

missing_column_result <- generation_result[, c(
  "cohortId",
  "node",
  "binding_type",
  "row_count"
), drop = FALSE]
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = missing_column_result,
    results_schema = "results",
    cohort_table = "cg_review_cohort"
  ),
  "columns",
  "A generation_result missing required columns must fail."
)

bad_cohort_ids <- list(
  fractional = list(values = c(1, 1.2, 2), expected = "cohortId"),
  character = list(values = c("1", "x", "2"), expected = "cohortId"),
  infinite = list(values = c(1, Inf, 2), expected = "cohortId"),
  nonpositive = list(values = c(1, 0, 2), expected = "cohortId"),
  missing = list(values = c(1, NA, 2), expected = "cohortId"),
  logical = list(values = c(TRUE, FALSE, TRUE), expected = "cohortId"),
  duplicate_after_coercion = list(
    values = c(1, 1.2, 2),
    expected = "cohortId"
  )
)
for (case in names(bad_cohort_ids)) {
  bad_result <- generation_result
  bad_result$cohortId <- bad_cohort_ids[[case]]$values
  expect_error(
    summarise_generated_cohorts(
      con = con,
      generation_result = bad_result,
      results_schema = "results",
      cohort_table = "cg_review_cohort"
    ),
    bad_cohort_ids[[case]]$expected,
    paste0("Invalid cohortId must fail: ", case)
  )
}

for (bad_count in list(-1, Inf, 1.5, NA_real_)) {
  bad_result <- generation_result
  bad_result$row_count <- c(0, 3, bad_count)
  expect_error(
    summarise_generated_cohorts(
      con = con,
      generation_result = bad_result,
      results_schema = "results",
      cohort_table = "cg_review_cohort"
    ),
    "row_count",
    paste0("Invalid row_count must fail: ", bad_count)
  )
}
logical_count_result <- generation_result
logical_count_result$row_count <- c(TRUE, FALSE, TRUE)
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = logical_count_result,
    results_schema = "results",
    cohort_table = "cg_review_cohort"
  ),
  "row_count",
  "Logical row counts must fail."
)
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = generation_result,
    results_schema = "results",
    cohort_table = "missing_cohort"
  ),
  "does not exist",
  "A missing cohort table must fail."
)

invisible(DBI::dbExecute(
  conn = con,
  statement = "
  CREATE TABLE results.invalid_cohort_ids (
    cohort_definition_id INTEGER,
    subject_id BIGINT
  )
  "
))
invisible(DBI::dbExecute(
  conn = con,
  statement = "
  INSERT INTO results.invalid_cohort_ids VALUES (NULL, 701)
  "
))
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = generation_result,
    results_schema = "results",
    cohort_table = "invalid_cohort_ids"
  ),
  "NULL cohort_definition_id",
  "A NULL cohort ID in SQL must fail."
)

invisible(DBI::dbExecute(
  conn = con,
  statement = "
  INSERT INTO results.cg_review_cohort (
    cohort_definition_id,
    subject_id
  ) VALUES (99, 901)
  "
))
expect_error(
  summarise_generated_cohorts(
    con = con,
    generation_result = generation_result,
    results_schema = "results",
    cohort_table = "cg_review_cohort"
  ),
  "unexpected cohort_definition_id",
  "Unexpected cohort IDs in the SQL table must fail."
)
}

run_diagnostics_checks <- function() {
  con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = ":memory:"
  )
  tryCatch(
    check_diagnostics(con),
    finally = DBI::dbDisconnect(con, shutdown = TRUE)
  )
}
run_diagnostics_checks()

# ---------------------------------------------------------------------------
# Orchestrator input validation
# ---------------------------------------------------------------------------
if (all(vapply(
  c("CausalGraph", "Capr", "DatabaseConnector", "CohortGenerator", "CirceR"),
  requireNamespace,
  logical(1),
  quietly = TRUE
))) {
  expect_error(
    run_causal_graph_generation_review(
      db_path = tempfile(fileext = ".duckdb")
    ),
    "does not exist",
    "A missing database must fail."
  )

  make_person_db <- function(n_people) {
    path <- tempfile(fileext = ".duckdb")
    db <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = path)
    DBI::dbExecute(
      db,
      "CREATE TABLE main.person (person_id INTEGER, year_of_birth INTEGER)"
    )
    DBI::dbExecute(
      db,
      sprintf(
        "INSERT INTO main.person SELECT i, 1950 FROM range(1, %d) t(i)",
        n_people + 1L
      )
    )
    DBI::dbDisconnect(db, shutdown = TRUE)
    path
  }
  person_db <- make_person_db(3L)
  expect_error(
    run_causal_graph_generation_review(
      db_path = person_db,
      expected_persons = 5L
    ),
    "Expected 5 person",
    "An expected_persons mismatch must fail."
  )
  expect_error(
    run_causal_graph_generation_review(
      db_path = person_db,
      expected_persons = NULL,
      out_csv = tempdir()
    ),
    "not a directory",
    "A directory cannot be used as out_csv."
  )
  wal_db <- make_person_db(3L)
  file.create(paste0(wal_db, ".wal"))
  expect_error(
    run_causal_graph_generation_review(
      db_path = wal_db,
      expected_persons = 3L
    ),
    "write-ahead log",
    "A sibling .wal file must be rejected."
  )
  unlink(c(person_db, wal_db, paste0(wal_db, ".wal")))
} else {
  message("Skipping orchestrator checks: execution packages missing.")
}

# ---------------------------------------------------------------------------
# Causal graph and phenotype bindings
# ---------------------------------------------------------------------------
if (requireNamespace(package = "Capr", quietly = TRUE)) {
  graph <- build_review_causal_graph()
  expected_nodes <- c(
    "Age at initiation",
    "Recorded prior peptic ulcer disease",
    "Recorded prior hypertension",
    "Recorded prior CAD",
    "Recorded prior GI bleeding",
    "NSAID initiation choice",
    "Recorded active NSAID exposure",
    "Recorded active PPI exposure",
    "GI bleed during follow-up"
  )
  actual_nodes <- graph$constructs()$name
  assert_true(
    identical(actual_nodes, expected_nodes),
    "The review graph must contain the nine clinical nodes in order."
  )
  assert_true(
    identical(
      actual_nodes[[length(actual_nodes)]],
      "GI bleed during follow-up"
    ) &&
      !("GI bleed within 365 days" %in% actual_nodes),
    paste0(
      "The review graph outcome must be GI bleed during follow-up, ",
      "not the legacy label."
    )
  )

  expected_edges <- c(
    "Age at initiation__NSAID initiation choice",
    "Age at initiation__Recorded active PPI exposure",
    "Age at initiation__GI bleed during follow-up",
    paste0(
      "Recorded prior peptic ulcer disease__NSAID initiation choice"
    ),
    paste0(
      "Recorded prior peptic ulcer disease__Recorded active PPI exposure"
    ),
    "Recorded prior peptic ulcer disease__GI bleed during follow-up",
    "Recorded prior hypertension__NSAID initiation choice",
    "Recorded prior hypertension__Recorded prior CAD",
    "Recorded prior hypertension__GI bleed during follow-up",
    "Recorded prior CAD__NSAID initiation choice",
    "Recorded prior CAD__GI bleed during follow-up",
    "Recorded prior GI bleeding__NSAID initiation choice",
    "Recorded prior GI bleeding__GI bleed during follow-up",
    "NSAID initiation choice__Recorded active NSAID exposure",
    "Recorded active NSAID exposure__GI bleed during follow-up",
    "Recorded active PPI exposure__GI bleed during follow-up"
  )
  edges <- graph$edges()
  assert_true(
    is.data.frame(edges) &&
      all(c("cause", "effect") %in% names(edges)) &&
      nrow(edges) == 16L,
    "The review graph must contain exactly sixteen directed edges."
  )
  actual_edges <- paste(edges$cause, edges$effect, sep = "__")
  assert_true(
    !anyNA(actual_edges) &&
      anyDuplicated(actual_edges) == 0L &&
      setequal(actual_edges, expected_edges),
    "The review graph must contain the expected sixteen directed edges."
  )

  roles <- graph$roles()
  assert_true(
    identical(
      roles$node[roles$role == "exposure"],
      "NSAID initiation choice"
    ),
    "The review graph exposure role must be set."
  )
  assert_true(
    identical(
      roles$node[roles$role == "outcome"],
      "GI bleed during follow-up"
    ),
    "The review graph outcome role must be set."
  )

  adjustment_sets <- graph$adjustmentSets()
  pair_key <- "NSAID initiation choice__GI bleed during follow-up"
  expected_adjustment_nodes <- c(
    "Age at initiation",
    "Recorded prior peptic ulcer disease",
    "Recorded prior hypertension",
    "Recorded prior CAD",
    "Recorded prior GI bleeding"
  )
  assert_true(
    pair_key %in% names(adjustment_sets),
    "The review graph must record an adjustment set for the study pair."
  )
  saved_nodes <- adjustment_sets[[pair_key]]$nodes
  assert_true(
    identical(adjustment_sets[[pair_key]]$index, 3L),
    "The recorded adjustment strategy must be the backdoor index."
  )
  assert_true(
    is.character(saved_nodes) &&
      length(saved_nodes) == 5L &&
      !anyNA(saved_nodes) &&
      anyDuplicated(saved_nodes) == 0L &&
      setequal(saved_nodes, expected_adjustment_nodes),
    "The recorded adjustment set must contain the five baseline nodes."
  )

  bindings <- graph$bindings()
  age_binding <- bindings[["Age at initiation"]]
  assert_true(
    !is.null(age_binding),
    "Age at initiation must have a binding."
  )
  assert_true(
    identical(age_binding$active, "yearOfBirth"),
    "The age demographic binding must be active under yearOfBirth."
  )
  assert_true(
    identical(
      age_binding$alternatives$yearOfBirth$type,
      "demographics"
    ),
    "The age binding must be a demographic binding."
  )
  assert_true(
    identical(
      age_binding$alternatives$yearOfBirth$column,
      "year_of_birth"
    ),
    "The age demographic binding must use year_of_birth."
  )

  expected_capr_bindings <- list(
    list(
      node = "Recorded prior peptic ulcer disease",
      alias = "ulcerStarts",
      concept_ids = 4027663L
    ),
    list(
      node = "Recorded prior hypertension",
      alias = "hypertensionStarts",
      concept_ids = 320128L
    ),
    list(
      node = "Recorded prior CAD",
      alias = "cadStarts",
      concept_ids = 317576L
    ),
    list(
      node = "Recorded prior GI bleeding",
      alias = "giBleedStarts",
      concept_ids = 192671L
    ),
    list(
      node = "NSAID initiation choice",
      alias = "celecoxibStarts",
      concept_ids = 1118084L
    ),
    list(
      node = "NSAID initiation choice",
      alias = "nonSelectiveNsaidStarts",
      concept_ids = c(1124300L, 1115008L, 1177480L)
    ),
    list(
      node = "Recorded active PPI exposure",
      alias = "ppiStarts",
      concept_ids = c(923645L, 948078L)
    )
  )
  for (spec in expected_capr_bindings) {
    node_binding <- bindings[[spec$node]]
    assert_true(
      !is.null(node_binding),
      paste0(spec$node, " must have a binding.")
    )
    alternative <- node_binding$alternatives[[spec$alias]]
    assert_true(
      !is.null(alternative),
      paste0(
        spec$node,
        " must expose the ",
        spec$alias,
        " alternative."
      )
    )
    assert_true(
      identical(alternative$type, "capr"),
      paste0(spec$alias, " must be a Capr binding.")
    )
    assert_true(
      is.character(alternative$json) &&
        length(alternative$json) == 1L &&
        !is.na(alternative$json) &&
        nzchar(alternative$json),
      paste0(spec$alias, " must store compiled cohort JSON.")
    )
    circe <- jsonlite::fromJSON(alternative$json, simplifyVector = FALSE)
    assert_true(
      identical(circe$PrimaryCriteria$PrimaryCriteriaLimit$Type, "All"),
      paste0(spec$alias, " must use PrimaryCriteriaLimit All.")
    )
    assert_true(
      identical(circe$QualifiedLimit$Type, "All"),
      paste0(spec$alias, " must use QualifiedLimit All.")
    )
    assert_true(
      identical(circe$ExpressionLimit$Type, "All"),
      paste0(spec$alias, " must use ExpressionLimit All.")
    )
    assert_true(
      identical(
        circe$EndStrategy$DateOffset$DateField,
        "StartDate"
      ) &&
        identical(circe$EndStrategy$DateOffset$Offset, 0L) &&
        identical(circe$CollapseSettings$CollapseType, "ERA") &&
        identical(circe$CollapseSettings$EraPad, 0L),
      paste0(
        spec$alias,
        " must use a 0-day fixed point-event exit with a 0-day era pad."
      )
    )
    assert_true(
      is.list(circe$ConceptSets) &&
        length(circe$ConceptSets) >= 1L &&
        is.list(circe$ConceptSets[[1L]]$expression$items) &&
        length(circe$ConceptSets[[1L]]$expression$items) ==
          length(spec$concept_ids),
      paste0(
        spec$alias,
        " must define an entry concept set with the expected concept IDs."
      )
    )
    entry_concept_set <- circe$ConceptSets[[1L]]
    concept_ids <- vapply(
      entry_concept_set$expression$items,
      function(item) as.integer(item$concept$CONCEPT_ID),
      integer(1)
    )
    assert_true(
      identical(sort(concept_ids), sort(spec$concept_ids)),
      paste0(
        spec$alias,
        " must reference the expected concept IDs: ",
        paste(spec$concept_ids, collapse = ", "),
        "."
      )
    )
    assert_true(
      is.character(alternative$sha256) &&
        length(alternative$sha256) == 1L &&
        !is.na(alternative$sha256) &&
        grepl("^[0-9a-f]{64}$", alternative$sha256) &&
        identical(
          alternative$sha256,
          paste0(
            openssl::sha256(
              charToRaw(enc2utf8(alternative$json))
            )
          )
        ),
      paste0(
        spec$alias,
        " must store a matching 64-hex SHA-256 JSON digest."
      )
    )
  }

  alternative_types <- unlist(
    lapply(
      bindings,
      function(node_binding) {
        vapply(
          node_binding$alternatives,
          function(alternative) alternative$type,
          character(1)
        )
      }
    ),
    use.names = FALSE
  )
  assert_true(
    sum(alternative_types == "capr") == 7L,
    "The review graph must contain exactly seven Capr bindings."
  )
  assert_true(
    sum(alternative_types == "demographics") == 1L,
    "The review graph must contain exactly one demographic binding."
  )
  assert_true(
    length(alternative_types) == 8L,
    "The review graph must contain exactly eight phenotype bindings."
  )
  assert_true(
    identical(
      bindings[["NSAID initiation choice"]]$active,
      "celecoxibStarts"
    ),
    "The first exposure binding must remain active by default."
  )
  assert_true(
    is.null(bindings[["GI bleed during follow-up"]]),
    "The clinical outcome node must remain unbound."
  )
  assert_true(
    is.null(bindings[["Recorded active NSAID exposure"]]),
    "Recorded active NSAID exposure must remain unbound."
  )

  execution_db <- tempfile(fileext = ".duckdb")
  execution_connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = execution_db
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.person (
      person_id BIGINT,
      year_of_birth INTEGER
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.condition_occurrence (
      condition_occurrence_id BIGINT,
      person_id BIGINT,
      condition_concept_id INTEGER,
      condition_type_concept_id INTEGER,
      condition_status_concept_id INTEGER,
      stop_reason VARCHAR,
      provider_id BIGINT,
      visit_occurrence_id BIGINT,
      condition_start_date DATE,
      condition_start_datetime TIMESTAMP,
      condition_end_date DATE,
      condition_end_datetime TIMESTAMP,
      condition_source_value VARCHAR,
      condition_source_concept_id INTEGER,
      condition_status_source_value VARCHAR
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.visit_occurrence (
      visit_occurrence_id BIGINT,
      person_id BIGINT,
      visit_concept_id INTEGER,
      visit_start_date DATE,
      visit_start_datetime TIMESTAMP,
      visit_end_date DATE,
      visit_end_datetime TIMESTAMP,
      visit_type_concept_id INTEGER,
      provider_id BIGINT,
      care_site_id BIGINT,
      visit_source_value VARCHAR,
      visit_source_concept_id INTEGER,
      admitted_from_concept_id INTEGER,
      admitted_from_source_value VARCHAR,
      discharge_to_concept_id INTEGER,
      discharge_to_source_value VARCHAR,
      preceding_visit_occurrence_id BIGINT
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.drug_exposure (
      drug_exposure_id BIGINT,
      person_id BIGINT,
      drug_concept_id INTEGER,
      drug_type_concept_id INTEGER,
      stop_reason VARCHAR,
      drug_exposure_start_date DATE,
      drug_exposure_start_datetime TIMESTAMP,
      drug_exposure_end_date DATE,
      drug_exposure_end_datetime TIMESTAMP,
      verbatim_end_date DATE,
      quantity DOUBLE,
      days_supply INTEGER,
      sig VARCHAR,
      refills INTEGER,
      lot_number VARCHAR,
      provider_id BIGINT,
      visit_occurrence_id BIGINT,
      drug_source_value VARCHAR,
      drug_source_concept_id INTEGER,
      route_source_value VARCHAR,
      dose_unit_source_value VARCHAR
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.observation_period (
      observation_period_id BIGINT,
      person_id BIGINT,
      observation_period_start_date DATE,
      observation_period_end_date DATE
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.concept (
      concept_id INTEGER,
      concept_name VARCHAR,
      domain_id VARCHAR,
      vocabulary_id VARCHAR,
      concept_class_id VARCHAR,
      standard_concept VARCHAR,
      concept_code VARCHAR,
      valid_start_date DATE,
      valid_end_date DATE,
      invalid_reason VARCHAR
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    CREATE TABLE main.concept_ancestor (
      ancestor_concept_id INTEGER,
      descendant_concept_id INTEGER,
      min_levels_of_separation INTEGER,
      max_levels_of_separation INTEGER
    )
    "
  )
  DBI::dbExecute(
    execution_connection,
    "CREATE SCHEMA results"
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.concept (
      concept_id,
      concept_name,
      domain_id,
      vocabulary_id,
      concept_class_id,
      standard_concept,
      concept_code,
      valid_start_date,
      valid_end_date
    ) VALUES
      (80180, 'OA', 'Condition', 'SNOMED', 'Clinical Finding', 'S',
       '80180', DATE '1970-01-01', DATE '2099-12-31'),
      (4027663, 'Ulcer', 'Condition', 'SNOMED', 'Clinical Finding', 'S',
       '4027663', DATE '1970-01-01', DATE '2099-12-31'),
      (320128, 'Hypertension', 'Condition', 'SNOMED', 'Clinical Finding', 'S',
       '320128', DATE '1970-01-01', DATE '2099-12-31'),
      (317576, 'CAD', 'Condition', 'SNOMED', 'Clinical Finding', 'S',
       '317576', DATE '1970-01-01', DATE '2099-12-31'),
      (192671, 'GI bleed', 'Condition', 'SNOMED', 'Clinical Finding', 'S',
       '192671', DATE '1970-01-01', DATE '2099-12-31'),
      (1118084, 'Celecoxib', 'Drug', 'RxNorm', 'Ingredient', 'S',
       '1118084', DATE '1970-01-01', DATE '2099-12-31'),
      (1124300, 'Diclofenac', 'Drug', 'RxNorm', 'Ingredient', 'S',
       '1124300', DATE '1970-01-01', DATE '2099-12-31'),
      (1115008, 'Naproxen', 'Drug', 'RxNorm', 'Ingredient', 'S',
       '1115008', DATE '1970-01-01', DATE '2099-12-31'),
      (1177480, 'Ibuprofen', 'Drug', 'RxNorm', 'Ingredient', 'S',
       '1177480', DATE '1970-01-01', DATE '2099-12-31'),
      (923645, 'Omeprazole', 'Drug', 'RxNorm', 'Ingredient', 'S',
       '923645', DATE '1970-01-01', DATE '2099-12-31'),
      (948078, 'Pantoprazole', 'Drug', 'RxNorm', 'Ingredient', 'S',
       '948078', DATE '1970-01-01', DATE '2099-12-31')
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.concept_ancestor (
      ancestor_concept_id,
      descendant_concept_id,
      min_levels_of_separation,
      max_levels_of_separation
    )
    SELECT concept_id, concept_id, 0, 0
    FROM main.concept
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.visit_occurrence (
      visit_occurrence_id,
      person_id,
      visit_concept_id,
      visit_start_date,
      visit_end_date,
      visit_type_concept_id
    ) VALUES
      (1, 1, 0, DATE '2015-01-01', DATE '2024-12-31', 0)
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.person VALUES (1, 1980)
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.observation_period VALUES
      (1, 1, DATE '2015-01-01', DATE '2024-12-31')
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.condition_occurrence (
      condition_occurrence_id,
      person_id,
      condition_concept_id,
      condition_start_date
    ) VALUES
      (1, 1, 80180, DATE '2018-01-01'),
      (2, 1, 80180, DATE '2019-01-01'),
      (3, 1, 4027663, DATE '2018-02-01'),
      (4, 1, 4027663, DATE '2019-02-01'),
      (5, 1, 192671, DATE '2018-05-01'),
      (6, 1, 192671, DATE '2019-05-01'),
      (7, 1, 320128, DATE '2018-06-01'),
      (8, 1, 320128, DATE '2019-06-01'),
      (9, 1, 317576, DATE '2018-07-01'),
      (10, 1, 317576, DATE '2019-07-01')
    "
  )
  DBI::dbExecute(
    execution_connection,
    "
    INSERT INTO main.drug_exposure (
      drug_exposure_id,
      person_id,
      drug_concept_id,
      drug_exposure_start_date,
      drug_exposure_end_date
    ) VALUES
      (1, 1, 1118084, DATE '2018-03-01', DATE '2018-03-01'),
      (2, 1, 1118084, DATE '2019-03-01', DATE '2019-03-01'),
      (3, 1, 923645, DATE '2018-04-01', DATE '2018-04-01'),
      (4, 1, 923645, DATE '2019-04-01', DATE '2019-04-01')
    "
  )
  DBI::dbDisconnect(execution_connection, shutdown = TRUE)

  source_hash <- unname(tools::md5sum(execution_db))
  execution_result <- run_causal_graph_generation_review(
    db_path = execution_db,
    out_csv = tempfile(fileext = ".csv"),
    cdm_schema = "main",
    results_schema = "results",
    cohort_table = "cg_review_e2e",
    expected_persons = 1L,
    use_temp_copy = TRUE
  )
  assert_true(
    unname(tools::md5sum(execution_db)) == source_hash,
    "Temporary-copy execution must leave the source DuckDB unchanged."
  )
  source_check <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = execution_db,
    read_only = TRUE
  )
  source_cohort_tables <- DBI::dbGetQuery(
    source_check,
    "
    SELECT table_name
    FROM information_schema.tables
    WHERE lower(table_schema) = 'results'
      AND lower(table_name) LIKE 'cg_review_e2e%'
    "
  )$table_name
  DBI::dbDisconnect(source_check, shutdown = TRUE)
  assert_true(
    length(source_cohort_tables) == 0L,
    "Temporary-copy execution must not create cohort tables in the source."
  )
  expected_e2e_aliases <- vapply(
    expected_capr_bindings,
    function(spec) spec$alias,
    character(1)
  )
  diagnostics <- execution_result$diagnostics
  assert_true(
    is.data.frame(diagnostics) &&
      nrow(diagnostics) == length(expected_e2e_aliases) &&
      setequal(diagnostics$alias, expected_e2e_aliases),
    "End-to-end diagnostics must include all seven generated Capr cohorts."
  )
  repeated_aliases <- c(
    "ulcerStarts",
    "hypertensionStarts",
    "cadStarts",
    "giBleedStarts",
    "ppiStarts"
  )
  repeated_rows <- diagnostics[
    match(repeated_aliases, diagnostics$alias),
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(repeated_rows) == length(repeated_aliases) &&
      !anyNA(repeated_rows$alias) &&
      all(repeated_rows$n_episodes > repeated_rows$n_distinct_patients),
    "Repeated synthetic events must produce multiple cohort episodes."
  )
  unlink(c(execution_db, paste0(execution_db, ".wal")))
} else {
  message(
    "Skipping graph binding checks: Capr is not installed."
  )
}

cat("Causal-graph generation review checks passed.\n")
