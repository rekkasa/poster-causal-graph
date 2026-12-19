#!/usr/bin/env Rscript
#
# Acceptance checks for deriving DAG baseline covariates.
# Run from the restored project root with:
#   Rscript tests/check-dag-baseline-covariates.R

source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")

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

sha256_text <- function(text) {
  paste0(openssl::sha256(charToRaw(enc2utf8(text))))
}

expected_covariate_map <- function(age_node, ulcer_node, alias, binding_sha256) {
  data.frame(
    node = c(age_node, ulcer_node),
    alias = c("yearOfBirth", alias),
    binding_type = c("demographics", "capr"),
    source_column = c("year_of_birth", NA_character_),
    binding_sha256 = c(NA_character_, binding_sha256),
    analysis_id = c(2L, 990L),
    covariate_id = c(1002L, 1990L),
    source_cohort_id = c(NA_integer_, 1L),
    start_day = c(NA_integer_, -365L),
    end_day = c(NA_integer_, -1L),
    value_type = c("continuous", "binary"),
    stringsAsFactors = FALSE
  )
}

assert_covariate_map <- function(actual, expected, label) {
  assert_true(
    is.data.frame(actual) && identical(names(actual), names(expected)),
    paste0(label, ": covariate_map columns must match the planned schema.")
  )
  for (column in names(expected)) {
    assert_true(
      identical(actual[[column]], expected[[column]]),
      paste0(label, ": covariate_map ", column, " differs.")
    )
  }
  invisible(TRUE)
}

fixture_index_rows <- function() {
  rows <- data.frame(
    subject_id = c(
      "101", "102", "103", "104", "105", "106", "107", "108",
      "9007199254740995", "9007199254740997"
    ),
    cohort_definition_id = c(1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L),
    cohort_start_date = as.Date(c(
      "2020-02-29", "2021-06-15", "2022-03-10", "2023-04-20",
      "2019-07-04", "2024-01-15", "2018-11-30", "2017-08-22",
      "2021-01-10", "2022-05-05"
    )),
    year_of_birth = c(
      1980L, 1975L, 1990L, 1985L, 1970L,
      1995L, 1960L, 1965L, 1950L, 1970L
    ),
    stringsAsFactors = FALSE
  )
  rows$cohort_end_date <- rows$cohort_start_date + 180L
  rows[, c(
    "subject_id", "cohort_definition_id", "cohort_start_date",
    "cohort_end_date", "year_of_birth"
  )]
}

fixture_condition_rows <- function(index_rows = fixture_index_rows()) {
  rows <- data.frame(
    subject_id = c(
      "101", "102", "102", "103", "104", "105", "106",
      "101", "102", "104", "105", "106", "107", "108"
    ),
    concept_id = c(rep(4027663L, 7L), rep(80180L, 5L), rep(192671L, 2L)),
    offset_days = c(
      -365L, -365L, -1L, -1L, -366L, 0L, 1L,
      -1L, -366L, -10L, -365L, 1L, -10L, -1L
    ),
    stringsAsFactors = FALSE
  )
  index_match <- match(rows$subject_id, index_rows$subject_id)
  rows$condition_start_date <- index_rows$cohort_start_date[index_match] +
    rows$offset_days
  rows[, c("subject_id", "concept_id", "condition_start_date")]
}

create_fixture_db <- function(db_path) {
  assert_true(
    !file.exists(db_path),
    paste0("Fixture database already exists: ", db_path, ".")
  )
  index_rows <- fixture_index_rows()
  condition_rows <- fixture_condition_rows(index_rows)
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = db_path
  )
  append_table <- function(schema, table, data) {
    DBI::dbAppendTable(
      connection, DBI::Id(schema = schema, table = table), data
    )
  }
  tryCatch(
    {
      ddl <- c(
        "CREATE SCHEMA results",
        "CREATE TABLE main.person (person_id BIGINT, year_of_birth INTEGER)",
        "CREATE TABLE main.condition_occurrence (
          condition_occurrence_id BIGINT, person_id BIGINT,
          condition_concept_id INTEGER, condition_type_concept_id INTEGER,
          condition_status_concept_id INTEGER, stop_reason VARCHAR,
          provider_id BIGINT, visit_occurrence_id BIGINT,
          condition_start_date DATE, condition_start_datetime TIMESTAMP,
          condition_end_date DATE, condition_end_datetime TIMESTAMP,
          condition_source_value VARCHAR, condition_source_concept_id INTEGER,
          condition_status_source_value VARCHAR
        )",
        "CREATE TABLE main.visit_occurrence (
          visit_occurrence_id BIGINT, person_id BIGINT,
          visit_concept_id INTEGER, visit_start_date DATE,
          visit_start_datetime TIMESTAMP, visit_end_date DATE,
          visit_end_datetime TIMESTAMP, visit_type_concept_id INTEGER,
          provider_id BIGINT, care_site_id BIGINT, visit_source_value VARCHAR,
          visit_source_concept_id INTEGER, admitted_from_concept_id INTEGER,
          admitted_from_source_value VARCHAR, discharge_to_concept_id INTEGER,
          discharge_to_source_value VARCHAR, preceding_visit_occurrence_id BIGINT
        )",
        "CREATE TABLE main.drug_exposure (
          drug_exposure_id BIGINT, person_id BIGINT,
          drug_concept_id INTEGER, drug_type_concept_id INTEGER,
          stop_reason VARCHAR, drug_exposure_start_date DATE,
          drug_exposure_start_datetime TIMESTAMP, drug_exposure_end_date DATE,
          drug_exposure_end_datetime TIMESTAMP, verbatim_end_date DATE,
          quantity DOUBLE, days_supply INTEGER, sig VARCHAR, refills INTEGER,
          lot_number VARCHAR, provider_id BIGINT, visit_occurrence_id BIGINT,
          drug_source_value VARCHAR, drug_source_concept_id INTEGER,
          route_source_value VARCHAR, dose_unit_source_value VARCHAR
        )",
        "CREATE TABLE main.observation_period (
          observation_period_id BIGINT, person_id BIGINT,
          observation_period_start_date DATE, observation_period_end_date DATE
        )",
        "CREATE TABLE main.concept (
          concept_id INTEGER, concept_name VARCHAR, domain_id VARCHAR,
          vocabulary_id VARCHAR, concept_class_id VARCHAR,
          standard_concept VARCHAR, concept_code VARCHAR,
          valid_start_date DATE, valid_end_date DATE, invalid_reason VARCHAR
        )",
        "CREATE TABLE main.concept_ancestor (
          ancestor_concept_id INTEGER, descendant_concept_id INTEGER,
          min_levels_of_separation INTEGER, max_levels_of_separation INTEGER
        )",
        "CREATE TABLE results.cohort (
          cohort_definition_id BIGINT, subject_id BIGINT,
          cohort_start_date DATE, cohort_end_date DATE
        )"
      )
      for (statement in ddl) DBI::dbExecute(connection, statement)
      concepts <- data.frame(
        concept_id = c(80180L, 4027663L, 192671L),
        concept_name = c("OA", "Ulcer", "GI bleed"),
        domain_id = "Condition",
        vocabulary_id = "SNOMED",
        concept_class_id = "Clinical Finding",
        standard_concept = "S",
        concept_code = c("80180", "4027663", "192671"),
        valid_start_date = as.Date("1970-01-01"),
        valid_end_date = as.Date("2099-12-31"),
        invalid_reason = NA_character_,
        stringsAsFactors = FALSE
      )
      append_table("main", "concept", concepts)
      append_table(
        "main", "concept_ancestor",
        data.frame(
          ancestor_concept_id = concepts$concept_id,
          descendant_concept_id = concepts$concept_id,
          min_levels_of_separation = 0L,
          max_levels_of_separation = 0L
        )
      )
      append_table(
        "main", "person",
        data.frame(
          person_id = index_rows$subject_id,
          year_of_birth = index_rows$year_of_birth
        )
      )
      append_table(
        "results", "cohort",
        data.frame(
          cohort_definition_id = index_rows$cohort_definition_id,
          subject_id = index_rows$subject_id,
          cohort_start_date = index_rows$cohort_start_date,
          cohort_end_date = index_rows$cohort_end_date
        )
      )
      append_table(
        "main", "observation_period",
        data.frame(
          observation_period_id = seq_len(nrow(index_rows)),
          person_id = index_rows$subject_id,
          observation_period_start_date = rep(as.Date("2015-01-01"), nrow(index_rows)),
          observation_period_end_date = rep(as.Date("2026-12-31"), nrow(index_rows))
        )
      )
      append_table(
        "main", "condition_occurrence",
        data.frame(
          condition_occurrence_id = seq_len(nrow(condition_rows)),
          person_id = condition_rows$subject_id,
          condition_concept_id = condition_rows$concept_id,
          condition_start_date = condition_rows$condition_start_date
        )
      )
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  invisible(index_rows)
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

read_results_tables <- function(db_path) {
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = db_path,
    read_only = TRUE
  )
  tryCatch(
    DBI::dbGetQuery(
      connection,
      "
      SELECT lower(table_name) AS table_name
      FROM information_schema.tables
      WHERE lower(table_schema) = 'results'
      ORDER BY lower(table_name)
      "
    )$table_name,
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
}

source_md5 <- function(path) unname(tools::md5sum(path))

expected_private_results_tables <- function() {
  sort(tolower(unique(c(
    "cohort",
    unlist(
      CohortGenerator::getCohortTableNames(cohortTable = "dag_ulcer_events"),
      use.names = FALSE
    )
  ))))
}

run_dag_baseline_covariate_checks <- function() {
  required_packages <- c(
    "CausalGraph", "Capr", "CirceR", "CohortGenerator", "DatabaseConnector",
    "FeatureExtraction", "CohortMethod", "Andromeda", "DBI", "duckdb",
    "dplyr", "openssl"
  )
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages) > 0L) {
    stop(
      paste0("Missing required package(s): ", paste(missing_packages, collapse = ", "), "."),
      call. = FALSE
    )
  }
  old_options <- options(errorReportFileLocation = tempdir())
  on.exit(options(old_options), add = TRUE)
  scratch_root <- tempfile("dag-baseline-covariates-")
  dir.create(scratch_root)
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)

  age_node <- "Age at initiation"
  ulcer_node <- "Recorded prior peptic ulcer disease"
  exposure_node <- "NSAID initiation choice"
  outcome_node <- "GI bleed within 365 days"
  pair_key <- paste0(exposure_node, "__", outcome_node)
  original_alias <- "ulcerStarts"
  alternative_alias <- "ulcerAlternativeStarts"

  graph <- build_review_causal_graph()
  original_bindings <- graph$bindings()
  original_adjustments <- graph$adjustmentSets()
  original_roles <- graph$roles()
  ulcer_binding <- original_bindings[[ulcer_node]]$alternatives[[original_alias]]
  ulcer_hash <- sha256_text(ulcer_binding$json)
  assert_true(
    identical(ulcer_hash, ulcer_binding$sha256),
    "Fixture graph ulcer SHA-256 must match its embedded JSON."
  )
  base_map <- expected_covariate_map(
    age_node, ulcer_node, original_alias, ulcer_hash
  )

  # Resolution
  resolution <- resolve_dag_baseline_covariates(graph)
  assert_true(
    identical(names(resolution), c("covariate_map", "ulcer_json")),
    "Graph resolution must return covariate_map and ulcer_json only."
  )
  assert_covariate_map(resolution$covariate_map, base_map, "Resolved base map")
  assert_true(
    identical(resolution$ulcer_json, ulcer_binding$json),
    "Resolution must return the exact original ulcer JSON."
  )
  assert_true(
    identical(graph$bindings(), original_bindings) &&
      identical(graph$adjustmentSets(), original_adjustments) &&
      identical(graph$roles(), original_roles),
    "Resolution must not mutate the graph."
  )

  mutate_binding <- function(node, transform) {
    clone <- graph$clone(deep = TRUE)
    private <- clone$.__enclos_env__$private
    bindings <- private$bindings_
    bindings[[node]] <- transform(bindings[[node]])
    private$bindings_ <- bindings
    clone
  }
  mutate_adjustment <- function(transform) {
    clone <- graph$clone(deep = TRUE)
    private <- clone$.__enclos_env__$private
    sets <- private$adjustmentSets_
    sets[[pair_key]] <- transform(sets[[pair_key]])
    private$adjustmentSets_ <- sets
    clone
  }
  missing_adjustment_graph <- graph$clone(deep = TRUE)
  missing_adjustment_graph$.__enclos_env__$private$adjustmentSets_ <- list()
  missing_role_graph <- graph$clone(deep = TRUE)
  missing_role_graph$.__enclos_env__$private$roles_ <- original_roles[
    original_roles$role != "exposure", , drop = FALSE
  ]
  unsupported_age_graph <- graph$clone(deep = TRUE)
  unsupported_age_graph <- CausalGraph::bindPhenotype(
    causalGraph = unsupported_age_graph, node = age_node,
    type = "demographics", definition = "gender_concept_id", alias = "sexAtInit"
  )
  unsupported_age_graph <- CausalGraph::setActiveBinding(
    causalGraph = unsupported_age_graph, node = age_node, alias = "sexAtInit"
  )
  malformed_graph <- mutate_binding(ulcer_node, function(binding) {
    invalid_json <- "{not valid json"
    binding$alternatives[[original_alias]]$json <- invalid_json
    binding$alternatives[[original_alias]]$sha256 <- sha256_text(invalid_json)
    binding
  })
  resolution_case <- function(graph_value, pattern, message, mentions = character(0)) {
    list(graph = graph_value, pattern = pattern, message = message, mentions = mentions)
  }
  pair_mentions <- c(exposure_node, outcome_node)
  resolution_cases <- c(
    list(
      resolution_case(
        missing_adjustment_graph, "saved adjustment set",
        "Missing saved adjustment set must name the study pair.", pair_mentions
      ),
      resolution_case(
        mutate_adjustment(function(set) { set$index <- 2L; set }),
        "saved adjustment set",
        "Changed adjustment index must name the study pair.", pair_mentions
      ),
      resolution_case(
        mutate_adjustment(function(set) {
          set$nodes <- c(age_node, "Recorded prior GI bleeding"); set
        }),
        "saved adjustment set",
        "Changed adjustment nodes must name the study pair.", pair_mentions
      ),
      resolution_case(
        mutate_adjustment(function(set) {
          set$nodes <- c(age_node, ulcer_node, "Recorded prior GI bleeding"); set
        }),
        "saved adjustment set",
        "Extra adjustment nodes must name the study pair.", pair_mentions
      ),
      resolution_case(
        missing_role_graph, "exposure|outcome|role",
        "A graph without the exposure role must be rejected."
      ),
      resolution_case(
        mutate_binding(ulcer_node, function(binding) {
          binding$alternatives[[original_alias]] <- NULL; binding
        }),
        "alias|alternative", "Missing active alternative must name node and alias.",
        c(ulcer_node, original_alias)
      ),
      resolution_case(
        mutate_binding(ulcer_node, function(binding) {
          binding$active <- ""; binding
        }),
        "alias", "Empty active alias must name the node.", ulcer_node
      ),
      resolution_case(
        mutate_binding(ulcer_node, function(binding) {
          binding$alternatives[[original_alias]]$json <- ""
          binding$alternatives[[original_alias]]$sha256 <- ""
          binding
        }),
        "json|empty", "Empty embedded JSON must name node and alias.",
        c(ulcer_node, original_alias)
      ),
      resolution_case(
        mutate_binding(ulcer_node, function(binding) {
          binding$alternatives[[original_alias]]$json <- paste0(
            binding$alternatives[[original_alias]]$json, "\n"
          )
          binding
        }),
        "SHA-256", "Mismatched stored SHA-256 must name node and alias.",
        c(ulcer_node, original_alias)
      ),
      resolution_case(
        mutate_binding(ulcer_node, function(binding) {
          binding$alternatives[[original_alias]]$type <- "atlasJson"; binding
        }),
        "capr|type", "Unsupported ulcer binding type must name node and alias.",
        c(ulcer_node, original_alias)
      ),
      resolution_case(
        malformed_graph, "json|parse|circe|malformed",
        "Malformed embedded JSON must name node and alias.",
        c(ulcer_node, original_alias)
      ),
      resolution_case(
        unsupported_age_graph, "year_of_birth",
        "Unsupported demographics binding must name node and alias.",
        c(age_node, "sexAtInit")
      )
    ),
    lapply(c(age_node, ulcer_node), function(node) {
      resolution_case(
        mutate_binding(node, function(binding) NULL),
        "binding", paste0("Missing binding for ", node, " must name the node."),
        node
      )
    })
  )
  for (case in resolution_cases) {
    expect_error_matching(
      resolve_dag_baseline_covariates(case$graph),
      case$pattern, case$message, case$mentions
    )
  }
  assert_true(
    identical(graph$bindings(), original_bindings),
    "Resolution rejection checks must not mutate the original graph."
  )

  # Fixture and reusable extraction helpers
  template_db <- file.path(scratch_root, "template.duckdb")
  fixture_index <- create_fixture_db(template_db)
  fixture_conditions <- fixture_condition_rows(fixture_index)
  original_events <- fixture_conditions[
    fixture_conditions$concept_id == 4027663L, , drop = FALSE
  ]
  alternative_events <- fixture_conditions[
    fixture_conditions$concept_id == 80180L, , drop = FALSE
  ]
  assert_true(
    all(c("9007199254740995", "9007199254740997") %in% fixture_index$subject_id),
    "Fixture must include two distinct BIGINT IDs above 2^53."
  )
  assert_true(
    any(fixture_index$cohort_start_date == as.Date("2020-02-29")) &&
      all(c(1L, 2L) %in% fixture_index$cohort_definition_id),
    "Fixture must include both arms and a leap-date index."
  )
  leap_event <- original_events[
    original_events$subject_id == "101", , drop = FALSE
  ]
  assert_true(
    nrow(leap_event) == 1L &&
      leap_event$condition_start_date[[1L]] == as.Date("2020-02-29") - 365L,
    "Fixture must build the leap-date event by subtracting day offsets."
  )
  assert_true(
    sum(original_events$subject_id == "102") == 2L,
    "Fixture must include a subject with duplicate qualifying events."
  )

  fixture_copy <- function(name, statements = character(0)) {
    copy_fixture_db(
      template_db, file.path(scratch_root, paste0(name, ".duckdb")), statements
    )
  }
  make_capr_cohort <- function(concept_id, name, offset_days = 0L) {
    Capr::cohort(
      entry = Capr::entry(
        Capr::conditionOccurrence(conceptSet = Capr::cs(concept_id, name = name)),
        primaryCriteriaLimit = "All", qualifiedLimit = "All"
      ),
      exit = Capr::exit(
        endStrategy = Capr::fixedExit(index = "startDate", offsetDays = offset_days)
      ),
      era = Capr::era(eraDays = 0L),
      attrition = Capr::attrition(expressionLimit = "All")
    )
  }
  expect_pre_callback_error <- function(
      graph_value, db_path, pattern, message, mentions = character(0)) {
    callback_called <- FALSE
    run <- function(baseline) { callback_called <<- TRUE; NULL }
    expect_error_matching(
      with_dag_baseline_covariates(graph_value, db_path, run),
      pattern, message, mentions
    )
    assert_true(!callback_called, paste0(message, " Callback was invoked."))
  }

  make_extraction_callback <- function(source_db_path) {
    force(source_db_path)
    function(baseline) {
      assert_true(
        is.list(baseline) && length(baseline) == 3L &&
          identical(
            sort(names(baseline)),
            c("connection_details", "covariate_map", "covariate_settings")
          ),
        "Callback input must contain exactly connection_details, covariate_settings and covariate_map."
      )
      assert_true(
        inherits(baseline$connection_details, "ConnectionDetails") &&
          inherits(baseline$covariate_settings$age, "covariateSettings") &&
          inherits(baseline$covariate_settings$prior_ulcer, "covariateSettings") &&
          is.data.frame(baseline$covariate_map),
        "Callback input values must have the planned types."
      )
      working_path <- baseline$connection_details$server()
      assert_true(
        is.character(working_path) && length(working_path) == 1L &&
          file.exists(working_path) &&
          normalizePath(working_path) != normalizePath(source_db_path),
        "Callback connection_details must refer to the existing private copy."
      )
      assert_true(
        inherits(
          CohortMethod::createGetDbCohortMethodDataArgs(
            covariateSettings = baseline$covariate_settings
          ),
          "GetDbCohortMethodDataArgs"
        ),
        "CohortMethod must accept the provided covariate settings."
      )
      connection <- DatabaseConnector::connect(baseline$connection_details)
      covariate_data <- NULL
      on.exit(
        {
          if (!is.null(covariate_data)) {
            try(Andromeda::close(covariate_data), silent = TRUE)
          }
          if (!is.null(connection)) {
            try(DatabaseConnector::disconnect(connection), silent = TRUE)
          }
        },
        add = TRUE
      )
      stored_cohort <- DatabaseConnector::querySql(
        connection,
        paste(
          "SELECT cohort_definition_id,",
          "CAST(subject_id AS VARCHAR) AS subject_id,",
          "cohort_start_date, cohort_end_date FROM results.cohort",
          "ORDER BY CAST(subject_id AS VARCHAR), cohort_definition_id"
        ),
        snakeCaseToCamelCase = FALSE
      )
      results_tables <- DatabaseConnector::getTableNames(connection, "results")
      event_rows <- DatabaseConnector::querySql(
        connection,
        paste(
          "SELECT cohort_definition_id,",
          "CAST(subject_id AS VARCHAR) AS subject_id,",
          "cohort_start_date, cohort_end_date FROM results.dag_ulcer_events",
          "ORDER BY CAST(subject_id AS VARCHAR), cohort_start_date, cohort_end_date"
        ),
        snakeCaseToCamelCase = FALSE
      )
      index_rows <- stored_cohort
      index_rows$row_id <- as.integer(10000L + seq_len(nrow(index_rows)) * 10L)
      DatabaseConnector::renderTranslateExecuteSql(
        connection,
        "
        CREATE TABLE #dag_index (
          row_id BIGINT, cohort_definition_id BIGINT, subject_id BIGINT,
          cohort_start_date DATE, cohort_end_date DATE
        );
        ",
        progressBar = FALSE, reportOverallTime = FALSE
      )
      if (nrow(index_rows) > 0L) {
        value_sql <- vapply(seq_len(nrow(index_rows)), function(index) {
          sprintf(
            "(%d, %d, CAST('%s' AS BIGINT), DATE '%s', DATE '%s')",
            as.integer(index_rows$row_id[[index]]),
            as.integer(index_rows$cohort_definition_id[[index]]),
            index_rows$subject_id[[index]],
            format(as.Date(index_rows$cohort_start_date[[index]]), "%Y-%m-%d"),
            format(as.Date(index_rows$cohort_end_date[[index]]), "%Y-%m-%d")
          )
        }, character(1))
        DatabaseConnector::renderTranslateExecuteSql(
          connection,
          paste0(
            "INSERT INTO #dag_index (row_id, cohort_definition_id, subject_id,",
            " cohort_start_date, cohort_end_date) VALUES ",
            paste(value_sql, collapse = ", "), ";"
          ),
          progressBar = FALSE, reportOverallTime = FALSE
        )
      }
      covariate_data <- FeatureExtraction::getDbCovariateData(
        connection = connection, cdmDatabaseSchema = "main",
        cohortTable = "#dag_index", cohortTableIsTemp = TRUE,
        rowIdField = "row_id", covariateSettings = baseline$covariate_settings,
        aggregated = FALSE
      )
      collect_table <- function(table) {
        if (is.null(table)) data.frame() else as.data.frame(dplyr::collect(table))
      }
      covariates <- collect_table(covariate_data$covariates)
      covariate_ref <- collect_table(covariate_data$covariateRef)
      analysis_ref <- collect_table(covariate_data$analysisRef)
      Andromeda::close(covariate_data)
      covariate_data <- NULL
      DatabaseConnector::disconnect(connection)
      connection <- NULL
      list(
        settings = baseline$covariate_settings,
        map = baseline$covariate_map,
        working_path = working_path,
        working_dir = dirname(working_path),
        stored = stored_cohort,
        index_rows = index_rows,
        events = event_rows,
        tables = results_tables,
        covariates = covariates,
        covariate_ref = covariate_ref,
        analysis_ref = analysis_ref
      )
    }
  }

  assert_settings <- function(settings, alias, expected_map, label) {
    assert_true(
      is.list(settings) && length(settings) == 2L &&
        setequal(names(settings), c("age", "prior_ulcer")),
      paste0(label, ": settings must contain exactly age and prior_ulcer.")
    )
    assert_true(
      identical(
        settings$age,
        FeatureExtraction::createCovariateSettings(useDemographicsAge = TRUE)
      ),
      paste0(label, ": age setting must be age-only demographics settings.")
    )
    ulcer <- settings$prior_ulcer
    assert_true(
      inherits(ulcer, "covariateSettings") &&
        identical(as.integer(ulcer$analysisId), expected_map$analysis_id[[2L]]),
      paste0(label, ": ulcer setting must use analysis ID 990.")
    )
    assert_true(
      identical(ulcer$covariateCohortDatabaseSchema, "results") &&
        identical(ulcer$covariateCohortTable, "dag_ulcer_events"),
      paste0(label, ": ulcer setting must name results.dag_ulcer_events.")
    )
    assert_true(
      identical(ulcer$valueType, "binary") &&
        identical(as.integer(ulcer$startDay), expected_map$start_day[[2L]]) &&
        identical(as.integer(ulcer$endDay), expected_map$end_day[[2L]]),
      paste0(label, ": ulcer setting must use binary [-365, -1] days.")
    )
    cohorts <- ulcer$covariateCohorts
    assert_true(
      is.data.frame(cohorts) && nrow(cohorts) == 1L &&
        all(c("cohortId", "cohortName") %in% names(cohorts)) &&
        identical(
          as.integer(cohorts$cohortId[[1L]]),
          expected_map$source_cohort_id[[2L]]
        ) &&
        identical(as.character(cohorts$cohortName[[1L]]), alias),
      paste0(label, ": ulcer setting must map cohort 1 to the active alias.")
    )
    invisible(TRUE)
  }

  assert_event_rows <- function(actual, expected, label) {
    assert_true(
      is.data.frame(actual) &&
        all(c(
          "cohort_definition_id", "subject_id",
          "cohort_start_date", "cohort_end_date"
        ) %in% names(actual)),
      paste0(label, ": events table must have subject and date columns.")
    )
    if (nrow(actual) > 0L) {
      assert_true(
        all(as.integer(actual$cohort_definition_id) == 1L) &&
          all(!is.na(actual$subject_id)) &&
          all(!is.na(actual$cohort_start_date)) &&
          all(!is.na(actual$cohort_end_date)),
        paste0(label, ": events must use cohort 1 with nonnull subject/dates.")
      )
      assert_true(
        all(as.Date(actual$cohort_start_date) ==
          as.Date(actual$cohort_end_date)),
        paste0(label, ": ulcer events must satisfy the point-event contract.")
      )
    }
    actual_pairs <- paste(
      actual$subject_id,
      format(as.Date(actual$cohort_start_date), "%Y-%m-%d")
    )
    expected_pairs <- paste(
      expected$subject_id,
      format(as.Date(expected$condition_start_date), "%Y-%m-%d")
    )
    assert_true(
      length(actual_pairs) == length(expected_pairs) &&
        setequal(actual_pairs, expected_pairs),
      paste0(label, ": episodes must match the active phenotype concept.")
    )
    invisible(TRUE)
  }

  assert_extraction <- function(
      result, expected_index, expected_map,
      expected_positive, expected_events, label) {
    assert_settings(result$settings, expected_map$alias[[2L]], expected_map, label)
    assert_covariate_map(result$map, expected_map, paste0(label, " callback map"))
    assert_event_rows(result$events, expected_events, label)
    assert_true(
      identical(sort(tolower(result$tables)), expected_private_results_tables()),
      paste0(label, ": results schema must contain only cohort and dag tables.")
    )

    expected_index <- expected_index[
      order(expected_index$subject_id), , drop = FALSE
    ]
    rownames(expected_index) <- NULL
    stored <- result$stored
    assert_true(
      nrow(stored) == nrow(expected_index) &&
        identical(stored$subject_id, expected_index$subject_id) &&
        identical(
          as.integer(stored$cohort_definition_id),
          as.integer(expected_index$cohort_definition_id)
        ),
      paste0(label, ": stored results.cohort subjects and arms must match.")
    )
    assert_true(
      identical(
        as.Date(stored$cohort_start_date),
        as.Date(expected_index$cohort_start_date)
      ) &&
        identical(
          as.Date(stored$cohort_end_date),
          as.Date(expected_index$cohort_end_date)
        ),
      paste0(label, ": stored results.cohort dates must remain intact.")
    )
    index_rows <- result$index_rows
    assert_true(
      nrow(index_rows) == nrow(expected_index) &&
        !anyDuplicated(index_rows$row_id),
      paste0(label, ": #dag_index must have one unique row per stored index.")
    )
    assert_true(
      all(!(as.character(index_rows$row_id) %in% expected_index$subject_id)),
      paste0(label, ": study row_id values must be distinct from subject_id.")
    )
    index_match <- match(expected_index$subject_id, index_rows$subject_id)
    assert_true(
      !anyNA(index_match),
      paste0(label, ": #dag_index must cover every stored subject.")
    )
    index_rows <- index_rows[index_match, , drop = FALSE]
    assert_true(
      identical(
        as.integer(index_rows$cohort_definition_id),
        as.integer(expected_index$cohort_definition_id)
      ) &&
        identical(
          as.Date(index_rows$cohort_start_date),
          as.Date(expected_index$cohort_start_date)
        ) &&
        identical(
          as.Date(index_rows$cohort_end_date),
          as.Date(expected_index$cohort_end_date)
        ),
      paste0(label, ": #dag_index arms and dates must match results.cohort.")
    )

    covariates <- result$covariates
    assert_true(
      is.data.frame(covariates) &&
        all(c("rowId", "covariateId", "covariateValue") %in% names(covariates)),
      paste0(label, ": covariates must expose rowId, covariateId and covariateValue.")
    )
    row_id <- as.integer(covariates$rowId)
    covariate_id <- as.integer(covariates$covariateId)
    covariate_value <- as.numeric(covariates$covariateValue)
    assert_true(
      !anyNA(row_id) && !anyNA(covariate_id) && !anyNA(covariate_value) &&
        !anyDuplicated(paste(row_id, covariate_id, sep = ":")),
      paste0(label, ": covariates must be complete with distinct row/id pairs.")
    )
    age_id <- expected_map$covariate_id[[1L]]
    ulcer_id <- expected_map$covariate_id[[2L]]
    assert_true(
      all(covariate_id %in% c(age_id, ulcer_id)),
      paste0(label, ": covariates must contain only planned IDs 1002 and 1990.")
    )
    age_rows <- covariates[covariate_id == age_id, , drop = FALSE]
    assert_true(
      nrow(age_rows) == nrow(expected_index),
      paste0(label, ": every index must have exactly one age row.")
    )
    age_match <- match(index_rows$row_id, as.integer(age_rows$rowId))
    assert_true(!anyNA(age_match), paste0(label, ": age rows must use study row_ids."))
    expected_age <- as.integer(
      format(as.Date(expected_index$cohort_start_date), "%Y")
    ) - as.integer(expected_index$year_of_birth)
    assert_true(
      identical(
        as.numeric(age_rows$covariateValue[age_match]),
        as.numeric(expected_age)
      ),
      paste0(label, ": age must equal calendar index year minus year_of_birth.")
    )
    ulcer_rows <- covariates[covariate_id == ulcer_id, , drop = FALSE]
    expected_positive_rows <- as.integer(
      index_rows$row_id[index_rows$subject_id %in% expected_positive]
    )
    assert_true(
      nrow(ulcer_rows) == length(expected_positive_rows) &&
        setequal(as.integer(ulcer_rows$rowId), expected_positive_rows),
      paste0(label, ": sparse ulcer positives must match in-window subjects.")
    )
    assert_true(
      all(as.numeric(ulcer_rows$covariateValue) == 1),
      paste0(label, ": qualifying ulcer rows must have value 1.")
    )

    analysis_ref <- result$analysis_ref
    assert_true(
      is.data.frame(analysis_ref) &&
        all(c("analysisId", "startDay", "endDay", "isBinary") %in%
          names(analysis_ref)) &&
        all(expected_map$analysis_id %in% as.integer(analysis_ref$analysisId)),
      paste0(label, ": analysisRef must retain both planned analysis IDs.")
    )
    ulcer_analysis <- analysis_ref[
      as.integer(analysis_ref$analysisId) == expected_map$analysis_id[[2L]],
      ,
      drop = FALSE
    ]
    assert_true(
      nrow(ulcer_analysis) == 1L &&
        identical(as.integer(ulcer_analysis$startDay), expected_map$start_day[[2L]]) &&
        identical(as.integer(ulcer_analysis$endDay), expected_map$end_day[[2L]]) &&
        identical(as.character(ulcer_analysis$isBinary), "Y"),
      paste0(label, ": ulcer analysis metadata must retain window and type.")
    )
    covariate_ref <- result$covariate_ref
    ref_ids <- if (is.data.frame(covariate_ref) && nrow(covariate_ref) > 0L) {
      as.integer(covariate_ref$covariateId)
    } else {
      integer(0)
    }
    assert_true(
      age_id %in% ref_ids,
      paste0(label, ": age covariate metadata must be retained.")
    )
    if (length(expected_positive) > 0L) {
      ulcer_ref <- covariate_ref[ref_ids == ulcer_id, , drop = FALSE]
      assert_true(
        nrow(ulcer_ref) == 1L &&
          grepl(
            expected_map$alias[[2L]],
            as.character(ulcer_ref$covariateName[[1L]]), fixed = TRUE
          ),
        paste0(label, ": ulcer metadata must name the active alias.")
      )
    }
    invisible(TRUE)
  }

  run_extraction <- function(
      graph, db_path, expected_index, expected_map,
      expected_positive, expected_events, label) {
    hash_before <- source_md5(db_path)
    result <- with_dag_baseline_covariates(
      graph, db_path, make_extraction_callback(db_path)
    )
    assert_extraction(
      result, expected_index, expected_map,
      expected_positive, expected_events, label
    )
    assert_true(
      !file.exists(result$working_path) &&
        !file.exists(paste0(result$working_path, ".wal")) &&
        !dir.exists(result$working_dir),
      paste0(label, ": private database, WAL and directory must be removed.")
    )
    assert_true(
      identical(source_md5(db_path), hash_before),
      paste0(label, ": source database must remain unchanged.")
    )
    assert_true(
      identical(read_results_tables(db_path), "cohort") &&
        !file.exists(paste0(db_path, ".wal")),
      paste0(label, ": source must contain no dag_ulcer_events tables.")
    )
    result
  }

  # Baseline, active alternative, zero prevalence, and single arm
  base_db <- fixture_copy("base-read-only")
  Sys.chmod(base_db, mode = "0444")
  run_extraction(
    graph, base_db, fixture_index, base_map,
    c("101", "102", "103"), original_events, "Base extraction"
  )

  alternative_graph <- graph$clone(deep = TRUE)
  alternative_graph <- CausalGraph::bindPhenotype(
    causalGraph = alternative_graph, node = ulcer_node, type = "capr",
    definition = make_capr_cohort(80180L, "Synthetic osteoarthritis"),
    alias = alternative_alias
  )
  assert_true(
    identical(
      alternative_graph$bindings()[[ulcer_node]]$active, original_alias
    ),
    "Binding a second alternative must not switch active alias by itself."
  )
  alternative_graph <- CausalGraph::setActiveBinding(
    causalGraph = alternative_graph,
    node = ulcer_node, alias = alternative_alias
  )
  alt_binding <- alternative_graph$bindings()[[ulcer_node]]$alternatives[[
    alternative_alias
  ]]
  alt_map <- expected_covariate_map(
    age_node, ulcer_node, alternative_alias, sha256_text(alt_binding$json)
  )
  alt_resolution <- resolve_dag_baseline_covariates(alternative_graph)
  assert_covariate_map(alt_resolution$covariate_map, alt_map, "Alternative map")
  assert_true(
    identical(alt_resolution$ulcer_json, alt_binding$json),
    "Alternative resolution must return the exact alternative JSON."
  )
  stable_columns <- c(
    "analysis_id", "covariate_id", "source_cohort_id", "start_day", "end_day"
  )
  assert_true(
    identical(
      alt_resolution$covariate_map[, stable_columns],
      resolution$covariate_map[, stable_columns]
    ),
    "Active alternative must keep analysis/covariate IDs and window stable."
  )
  unrelated_nodes <- setdiff(names(original_bindings), ulcer_node)
  assert_true(
    all(vapply(
      unrelated_nodes,
      function(node) {
        identical(
          alternative_graph$bindings()[[node]], original_bindings[[node]]
        )
      },
      logical(1)
    )),
    "Unrelated bindings must remain unchanged on the alternative graph."
  )
  assert_true(
    identical(
      alternative_graph$bindings()[[ulcer_node]]$alternatives[[original_alias]],
      ulcer_binding
    ) &&
      identical(
        graph$bindings()[[ulcer_node]], original_bindings[[ulcer_node]]
      ),
    "Original inactive binding and original graph must remain unchanged."
  )
  alternative_db <- fixture_copy("active-alternative")
  run_extraction(
    alternative_graph, alternative_db, fixture_index, alt_map,
    c("101", "104", "105"), alternative_events,
    "Active alternative extraction"
  )

  zero_db <- fixture_copy(
    "zero-prevalence",
    "DELETE FROM main.condition_occurrence WHERE condition_concept_id = 4027663"
  )
  run_extraction(
    graph, zero_db, fixture_index, base_map,
    character(0), original_events[0L, , drop = FALSE],
    "Zero prevalence extraction"
  )

  single_db <- fixture_copy(
    "single-arm", "DELETE FROM results.cohort WHERE cohort_definition_id = 2"
  )
  single_index <- fixture_index[
    fixture_index$cohort_definition_id == 1L, , drop = FALSE
  ]
  rownames(single_index) <- NULL
  run_extraction(
    graph, single_db, single_index, base_map,
    c("101", "103"), original_events, "Single arm extraction"
  )

  # Invalid inputs and fail-closed generation
  expect_error_matching(
    with_dag_baseline_covariates(graph, template_db, "not a function"),
    "run|function", "A non-function callback must be rejected before running."
  )
  expect_pre_callback_error(
    graph, file.path(scratch_root, "missing-source.duckdb"),
    "exist|readable|regular file", "A missing source path must be rejected."
  )
  directory_path <- file.path(scratch_root, "not-a-database")
  dir.create(directory_path)
  expect_pre_callback_error(
    graph, directory_path, "regular file|directory|readable",
    "A directory source path must be rejected."
  )
  wal_db <- fixture_copy("source-with-wal")
  assert_true(
    file.create(paste0(wal_db, ".wal")),
    "Could not create the fixture WAL file."
  )
  expect_pre_callback_error(
    graph, wal_db, "write-ahead|\\.wal|WAL",
    "An adjacent write-ahead log must be rejected."
  )

  sql_case <- function(name, sql, pattern, message) {
    list(name = name, sql = sql, pattern = pattern, message = message)
  }
  invalid_sql_cases <- list(
    sql_case(
      "missing-cohort", "DROP TABLE results.cohort",
      "results.cohort", "Missing results.cohort must be rejected."
    ),
    sql_case(
      "missing-person", "DROP TABLE main.person",
      "main.person", "Missing main.person must be rejected."
    ),
    sql_case(
      "empty-index", "DELETE FROM results.cohort",
      "empty|no prepared|no rows|at least one|zero",
      "An empty results.cohort index table must be rejected."
    ),
    sql_case(
      "duplicate-same-arm",
      paste(
        "INSERT INTO results.cohort",
        "SELECT cohort_definition_id, subject_id, cohort_start_date,",
        "cohort_end_date FROM results.cohort WHERE subject_id = '101'"
      ),
      "duplicate", "A duplicate index row in the same arm must be rejected."
    ),
    sql_case(
      "duplicate-cross-arm",
      paste(
        "INSERT INTO results.cohort",
        "SELECT 2, subject_id, cohort_start_date, cohort_end_date",
        "FROM results.cohort WHERE subject_id = '101'"
      ),
      "duplicate", "A subject duplicated across arms must be rejected."
    ),
    sql_case(
      "wrong-arm",
      "UPDATE results.cohort SET cohort_definition_id = 3 WHERE subject_id = '101'",
      "arm|cohort_definition_id", "An unsupported arm ID must be rejected."
    ),
    sql_case(
      "null-subject",
      "UPDATE results.cohort SET subject_id = NULL WHERE subject_id = '101'",
      "subject_id", "A null index subject ID must be rejected."
    ),
    sql_case(
      "null-start-date",
      "UPDATE results.cohort SET cohort_start_date = NULL WHERE subject_id = '103'",
      "cohort_start_date", "A null index start date must be rejected."
    ),
    sql_case(
      "reversed-dates",
      "UPDATE results.cohort SET cohort_end_date = DATE '2019-01-01' WHERE subject_id = '105'",
      "cohort_end_date|end.*start|before",
      "An index row with end before start must be rejected."
    ),
    sql_case(
      "missing-birth-year",
      "UPDATE main.person SET year_of_birth = NULL WHERE person_id = 101",
      "year_of_birth", "A selected person without a birth year must be rejected."
    ),
    sql_case(
      "missing-selected-person", "DELETE FROM main.person WHERE person_id = 103",
      "person|match", "A selected subject without a person row must be rejected."
    ),
    sql_case(
      "nonpositive-age",
      "UPDATE main.person SET year_of_birth = 2022 WHERE person_id = 105",
      "age|positive|birth",
      "A selected person without positive index-year age must be rejected."
    ),
    sql_case(
      "duplicate-person",
      paste(
        "INSERT INTO main.person",
        "SELECT person_id, year_of_birth FROM main.person WHERE person_id = 107"
      ),
      "duplicate", "Duplicate person rows for a selected subject must be rejected."
    ),
    sql_case(
      "table-collision",
      "CREATE TABLE results.dag_ulcer_events_inclusion (dummy INTEGER)",
      "collision|already exist|dag_ulcer_events_inclusion",
      "An existing companion table must abort before generation."
    )
  )
  for (case in invalid_sql_cases) {
    expect_pre_callback_error(
      graph, fixture_copy(case$name, case$sql), case$pattern, case$message
    )
  }

  interval_graph <- graph$clone(deep = TRUE)
  interval_graph <- CausalGraph::bindPhenotype(
    causalGraph = interval_graph, node = ulcer_node, type = "capr",
    definition = make_capr_cohort(
      4027663L, "Synthetic ulcer interval", offset_days = 30L
    ),
    alias = "ulcerLongStay"
  )
  interval_graph <- CausalGraph::setActiveBinding(
    causalGraph = interval_graph,
    node = ulcer_node, alias = "ulcerLongStay"
  )
  expect_pre_callback_error(
    interval_graph, template_db, "point-event|point event|non-point",
    "A non-point alternative must fail before the callback."
  )

  failure_db <- fixture_copy("callback-failure")
  failure_hash <- source_md5(failure_db)
  observed_private_path <- NULL
  failure_error <- capture_error(
    with_dag_baseline_covariates(
      graph, failure_db,
      function(baseline) {
        observed_private_path <<- baseline$connection_details$server()
        assert_true(
          is.character(observed_private_path) &&
            length(observed_private_path) == 1L &&
            file.exists(observed_private_path),
          "Failing callback must receive the existing private database."
        )
        stop("intentional callback failure")
      }
    )
  )
  assert_true(
    !is.null(failure_error) &&
      grepl(
        "intentional callback failure",
        conditionMessage(failure_error), fixed = TRUE
      ),
    "Callback errors must propagate after cleanup."
  )
  assert_true(
    !is.null(observed_private_path) &&
      !file.exists(observed_private_path) &&
      !file.exists(paste0(observed_private_path, ".wal")) &&
      !dir.exists(dirname(observed_private_path)),
    "A failing callback must remove its private database, WAL and directory."
  )
  assert_true(
    identical(source_md5(failure_db), failure_hash),
    "A failing callback must leave the source database unchanged."
  )
  assert_true(
    identical(read_results_tables(failure_db), "cohort") &&
      !file.exists(paste0(failure_db, ".wal")),
    "A failing callback must leave no dag_ulcer_events tables in the source."
  )

  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_dag_baseline_covariate_checks()
  cat("DAG baseline covariate checks passed.\n")
}
