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

dag_condition_specs <- data.frame(
  source_cohort_id = 1:4,
  node = c(
    "Recorded prior peptic ulcer disease",
    "Recorded prior hypertension",
    "Recorded prior CAD",
    "Recorded prior GI bleeding"
  ),
  alias = c(
    "ulcerStarts",
    "hypertensionStarts",
    "cadStarts",
    "giBleedStarts"
  ),
  concept_id = c(4027663L, 320128L, 317576L, 192671L),
  covariate_id = c(1990L, 2990L, 3990L, 4990L),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

expected_capr_bindings_from_graph <- function(graph) {
  bindings <- graph$bindings()
  rows <- lapply(seq_len(nrow(dag_condition_specs)), function(index) {
    node <- dag_condition_specs$node[[index]]
    node_binding <- bindings[[node]]
    alias <- node_binding$active
    alternative <- node_binding$alternatives[[alias]]
    data.frame(
      source_cohort_id = as.integer(
        dag_condition_specs$source_cohort_id[[index]]
      ),
      node = node,
      alias = alias,
      json = alternative$json,
      sha256 = alternative$sha256,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

expected_covariate_map_from_capr <- function(
    capr_bindings, age_alias = "yearOfBirth") {
  n <- nrow(capr_bindings)
  data.frame(
    node = c("Age at initiation", capr_bindings$node),
    alias = c(age_alias, capr_bindings$alias),
    binding_type = c("demographics", rep("capr", n)),
    source_column = c("year_of_birth", rep(NA_character_, n)),
    binding_sha256 = c(NA_character_, capr_bindings$sha256),
    analysis_id = c(2L, rep(990L, n)),
    covariate_id = c(
      1002L,
      as.integer(capr_bindings$source_cohort_id) * 1000L + 990L
    ),
    source_cohort_id = c(
      NA_integer_,
      as.integer(capr_bindings$source_cohort_id)
    ),
    start_day = c(NA_integer_, rep(-99999L, n)),
    end_day = c(NA_integer_, rep(-1L, n)),
    value_type = c("continuous", rep("binary", n)),
    stringsAsFactors = FALSE,
    check.names = FALSE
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

assert_capr_bindings <- function(actual, expected, label) {
  assert_true(
    is.data.frame(actual) &&
      identical(
        names(actual),
        c("source_cohort_id", "node", "alias", "json", "sha256")
      ),
    paste0(label, ": capr_bindings columns must match the planned schema.")
  )
  assert_true(
    nrow(actual) == nrow(expected),
    paste0(label, ": capr_bindings row count differs.")
  )
  for (column in names(expected)) {
    assert_true(
      identical(actual[[column]], expected[[column]]),
      paste0(label, ": capr_bindings ", column, " differs.")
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

fixture_baseline_offsets <- function() {
  data.frame(
    subject_id = c(
      "101", "102", "102", "103", "104", "105", "106", "107", "108",
      "9007199254740995", "9007199254740997"
    ),
    offset_days = c(
      -365L, -500L, -1L, -800L, -900L, -1000L, 0L, 1L, -366L, -366L, -1L
    ),
    stringsAsFactors = FALSE
  )
}

fixture_oa_offsets <- function() {
  data.frame(
    subject_id = c("101", "102", "104", "105", "106", "107", "108"),
    offset_days = c(-1L, -366L, -10L, -365L, 1L, -10L, -1L),
    stringsAsFactors = FALSE
  )
}

fixture_condition_rows <- function(index_rows = fixture_index_rows()) {
  baseline_offsets <- fixture_baseline_offsets()
  offset_groups <- c(
    list(baseline_offsets),
    replicate(
      length(dag_condition_specs$concept_id) - 1L,
      baseline_offsets,
      simplify = FALSE
    ),
    list(fixture_oa_offsets())
  )
  concept_groups <- c(dag_condition_specs$concept_id, 80180L)
  rows <- do.call(rbind, Map(function(concept_id, offsets) {
    data.frame(
      subject_id = as.character(offsets$subject_id),
      concept_id = rep(as.integer(concept_id), nrow(offsets)),
      offset_days = as.integer(offsets$offset_days),
      stringsAsFactors = FALSE
    )
  }, concept_groups, offset_groups))
  rownames(rows) <- NULL
  index_match <- match(rows$subject_id, as.character(index_rows$subject_id))
  assert_true(
    !anyNA(index_match),
    "Every fixture condition row must match a fixture index subject."
  )
  rows$condition_start_date <- as.Date(
    index_rows$cohort_start_date[index_match] + rows$offset_days
  )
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
      concept_ids <- c(80180L, dag_condition_specs$concept_id)
      concepts <- data.frame(
        concept_id = concept_ids,
        concept_name = c(
          "OA", "Ulcer", "Hypertension", "CAD", "GI bleed"
        ),
        domain_id = "Condition",
        vocabulary_id = "SNOMED",
        concept_class_id = "Clinical Finding",
        standard_concept = "S",
        concept_code = as.character(concept_ids),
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
          observation_period_start_date = rep(
            as.Date("2015-01-01"), nrow(index_rows)
          ),
          observation_period_end_date = rep(
            as.Date("2026-12-31"), nrow(index_rows)
          )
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

expected_private_results_tables <- function(
    source_results_tables = "cohort") {
  sort(tolower(unique(c(
    source_results_tables,
    unlist(
      CohortGenerator::getCohortTableNames(
        cohortTable = "dag_baseline_events"
      ),
      use.names = FALSE
    )
  ))))
}

expected_covariate_positives <- function(
    index_rows, condition_rows, phenotype_concepts) {
  index_dates <- as.Date(index_rows$cohort_start_date)
  names(index_dates) <- as.character(index_rows$subject_id)
  lapply(seq_along(phenotype_concepts), function(index) {
    events <- condition_rows[
      condition_rows$concept_id == phenotype_concepts[[index]],
      ,
      drop = FALSE
    ]
    events <- events[
      events$subject_id %in% names(index_dates),
      ,
      drop = FALSE
    ]
    if (nrow(events) == 0L) return(character(0))
    offsets <- as.numeric(
      as.Date(events$condition_start_date) -
        index_dates[as.character(events$subject_id)]
    )
    positive <- as.character(
      events$subject_id[offsets >= -99999L & offsets <= -1L]
    )
    sort(unique(positive))
  })
}

expected_events_for <- function(condition_rows, phenotype_concepts) {
  pieces <- lapply(seq_along(phenotype_concepts), function(index) {
    rows <- condition_rows[
      condition_rows$concept_id == phenotype_concepts[[index]],
      ,
      drop = FALSE
    ]
    if (nrow(rows) == 0L) return(NULL)
    data.frame(
      cohort_definition_id = rep(as.integer(index), nrow(rows)),
      subject_id = as.character(rows$subject_id),
      cohort_start_date = as.Date(rows$condition_start_date),
      stringsAsFactors = FALSE
    )
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (length(pieces) == 0L) {
    return(data.frame(
      cohort_definition_id = integer(0),
      subject_id = character(0),
      cohort_start_date = as.Date(character(0)),
      stringsAsFactors = FALSE
    ))
  }
  expected <- do.call(rbind, pieces)
  rownames(expected) <- NULL
  expected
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
  scratch_root <- tempfile("dag-baseline-covariates-")
  dir.create(scratch_root)
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)

  list_private_scratch_dirs <- function() {
    dirs <- list.dirs(tempdir(), recursive = FALSE, full.names = TRUE)
    dirs <- dirs[
      startsWith(basename(dirs), "dag-baseline-covariates-")
    ]
    if (length(dirs) == 0L) return(character(0))
    setdiff(normalizePath(dirs), normalizePath(scratch_root))
  }

  age_node <- "Age at initiation"
  exposure_node <- "NSAID initiation choice"
  outcome_node <- "GI bleed during follow-up"
  legacy_outcome_node <- "GI bleed within 365 days"
  pair_key <- paste0(exposure_node, "__", outcome_node)
  supported_nodes <- c(age_node, dag_condition_specs$node)
  pair_mentions <- c(exposure_node, outcome_node)

  graph <- build_review_causal_graph()
  original_bindings <- graph$bindings()
  original_adjustments <- graph$adjustmentSets()
  original_roles <- graph$roles()
  base_capr <- expected_capr_bindings_from_graph(graph)
  assert_true(
    identical(base_capr$node, dag_condition_specs$node) &&
      identical(base_capr$alias, dag_condition_specs$alias) &&
      identical(
        base_capr$source_cohort_id,
        as.integer(dag_condition_specs$source_cohort_id)
      ),
    "Fixture graph must expose the four expected active baseline aliases."
  )
  assert_true(
    all(vapply(
      seq_len(nrow(base_capr)),
      function(index) {
        identical(
          base_capr$sha256[[index]],
          sha256_text(base_capr$json[[index]])
        )
      },
      logical(1)
    )) &&
      all(grepl("^[0-9a-f]{64}$", base_capr$sha256)),
    "Fixture graph Capr bindings must have matching 64-hex SHA-256 hashes."
  )
  base_map <- expected_covariate_map_from_capr(base_capr)
  assert_true(
    identical(
      base_map$covariate_id,
      c(1002L, 1990L, 2990L, 3990L, 4990L)
    ) &&
      identical(
        base_map$start_day,
        c(NA_integer_, rep(-99999L, 4L))
      ) &&
      identical(
        base_map$end_day,
        c(NA_integer_, rep(-1L, 4L))
      ),
    "Expected baseline covariate map must use the planned IDs and lookback."
  )

  # Resolution
  resolution <- resolve_dag_baseline_covariates(graph)
  assert_true(
    identical(names(resolution), c("covariate_map", "capr_bindings")),
    "Graph resolution must return covariate_map and capr_bindings only."
  )
  assert_covariate_map(
    resolution$covariate_map, base_map, "Resolved base map"
  )
  assert_capr_bindings(
    resolution$capr_bindings, base_capr, "Resolved base bindings"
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
  mutate_roles <- function(transform) {
    clone <- graph$clone(deep = TRUE)
    private <- clone$.__enclos_env__$private
    private$roles_ <- transform(private$roles_)
    clone
  }
  resolution_case <- function(
      graph_value, pattern, message, mentions = character(0)) {
    list(
      graph = graph_value,
      pattern = pattern,
      message = message,
      mentions = mentions
    )
  }

  missing_adjustment_graph <- graph$clone(deep = TRUE)
  missing_adjustment_graph$.__enclos_env__$private$adjustmentSets_ <- list()
  missing_exposure_graph <- mutate_roles(function(roles) {
    roles[roles$role != "exposure", , drop = FALSE]
  })
  missing_outcome_graph <- mutate_roles(function(roles) {
    roles[roles$role != "outcome", , drop = FALSE]
  })
  wrong_exposure_graph <- mutate_roles(function(roles) {
    roles$node[roles$role == "exposure"] <- "Recorded active PPI exposure"
    roles
  })
  legacy_outcome_graph <- mutate_roles(function(roles) {
    roles$node[roles$role == "outcome"] <- legacy_outcome_node
    roles
  })
  unsupported_age_graph <- graph$clone(deep = TRUE)
  unsupported_age_graph <- CausalGraph::bindPhenotype(
    causalGraph = unsupported_age_graph, node = age_node,
    type = "demographics", definition = "gender_concept_id",
    alias = "sexAtInit"
  )
  unsupported_age_graph <- CausalGraph::setActiveBinding(
    causalGraph = unsupported_age_graph, node = age_node, alias = "sexAtInit"
  )
  duplicate_alias_graph <- graph$clone(deep = TRUE)
  duplicate_alias_private <- duplicate_alias_graph$.__enclos_env__$private
  duplicate_alias_bindings <- duplicate_alias_private$bindings_
  shared_alias <- dag_condition_specs$alias[[1L]]
  first_capr_node <- dag_condition_specs$node[[1L]]
  second_capr_node <- dag_condition_specs$node[[2L]]
  second_capr_binding <- duplicate_alias_bindings[[second_capr_node]]
  second_capr_alternative <- second_capr_binding$alternatives[[
    second_capr_binding$active
  ]]
  renamed_alternatives <- list(second_capr_alternative)
  names(renamed_alternatives) <- shared_alias
  duplicate_alias_bindings[[second_capr_node]] <- list(
    active = shared_alias,
    alternatives = renamed_alternatives
  )
  duplicate_alias_private$bindings_ <- duplicate_alias_bindings

  resolution_cases <- list(
    resolution_case(
      list(), "CausalGraph",
      "A non-CausalGraph input must be rejected."
    ),
    resolution_case(
      missing_exposure_graph, "exposure|outcome|role",
      "A graph without the exposure role must be rejected.",
      pair_mentions
    ),
    resolution_case(
      missing_outcome_graph, "exposure|outcome|role",
      "A graph without the outcome role must be rejected.",
      pair_mentions
    ),
    resolution_case(
      wrong_exposure_graph, "exposure|outcome|role|study pair",
      "A graph with the wrong exposure role must be rejected.",
      pair_mentions
    ),
    resolution_case(
      legacy_outcome_graph, "exposure|outcome|role|study pair",
      "The legacy outcome role must be rejected.",
      pair_mentions
    ),
    resolution_case(
      missing_adjustment_graph, "saved adjustment set",
      "Missing saved adjustment set must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      mutate_adjustment(function(set) { set$index <- 2L; set }),
      "saved adjustment set",
      "Changed adjustment index must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      mutate_adjustment(function(set) {
        set$nodes <- supported_nodes[1:4]
        set
      }),
      "saved adjustment set",
      "A four-node adjustment set must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      mutate_adjustment(function(set) {
        set$nodes <- c(supported_nodes, "Recorded active NSAID exposure")
        set
      }),
      "saved adjustment set",
      "A six-node adjustment set must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      mutate_adjustment(function(set) {
        set$nodes <- c(
          age_node,
          dag_condition_specs$node[1:3],
          "Recorded active PPI exposure"
        )
        set
      }),
      "saved adjustment set",
      "A substituted adjustment set must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      mutate_adjustment(function(set) {
        set$nodes <- c(
          age_node,
          dag_condition_specs$node[[1L]],
          dag_condition_specs$node[[2L]],
          dag_condition_specs$node[[2L]],
          dag_condition_specs$node[[4L]]
        )
        set
      }),
      "saved adjustment set",
      "A duplicated adjustment node must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      mutate_adjustment(function(set) {
        set$nodes <- c(supported_nodes[1:4], NA_character_)
        set
      }),
      "saved adjustment set",
      "An NA adjustment node must name the study pair.",
      pair_mentions
    ),
    resolution_case(
      duplicate_alias_graph, "alias|duplicate|unique",
      paste0(
        "Duplicate active alias across two Capr nodes must name the ",
        "alias and both nodes."
      ),
      c(shared_alias, first_capr_node, second_capr_node)
    ),
    resolution_case(
      unsupported_age_graph, "year_of_birth",
      "Unsupported demographics binding must name node and alias.",
      c(age_node, "sexAtInit")
    )
  )

  for (node in c(age_node, dag_condition_specs$node)) {
    resolution_cases <- c(resolution_cases, list(
      resolution_case(
        mutate_binding(node, function(binding) NULL),
        "binding",
        paste0("Missing binding for ", node, " must name the node."),
        node
      )
    ))
  }

  for (index in seq_len(nrow(dag_condition_specs))) {
    node <- dag_condition_specs$node[[index]]
    alias <- dag_condition_specs$alias[[index]]
    node_mentions <- c(node, alias)
    resolution_cases <- c(resolution_cases, list(
      resolution_case(
        mutate_binding(node, function(binding) {
          binding$alternatives[[binding$active]] <- NULL
          binding
        }),
        "alias|alternative",
        "Missing active alternative must name node and alias.",
        node_mentions
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          binding$active <- ""
          binding
        }),
        "alias",
        "Empty active alias must name the node.",
        node
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          binding$alternatives[[binding$active]]$json <- ""
          binding$alternatives[[binding$active]]$sha256 <- ""
          binding
        }),
        "json|empty|nonempty",
        "Empty embedded JSON must name node and alias.",
        node_mentions
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          binding$alternatives[[binding$active]]$sha256 <- ""
          binding
        }),
        "SHA-256|sha256|sha",
        "Blank SHA-256 must name node and alias.",
        node_mentions
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          binding$alternatives[[binding$active]]$json <- paste0(
            binding$alternatives[[binding$active]]$json, "\n"
          )
          binding
        }),
        "SHA-256|sha256|mismatch",
        "Mismatched stored SHA-256 must name node and alias.",
        node_mentions
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          binding$alternatives[[binding$active]]$type <- "atlasJson"
          binding
        }),
        "capr|type",
        "Unsupported Capr binding type must name node and alias.",
        node_mentions
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          invalid_json <- "{not valid json"
          binding$alternatives[[binding$active]]$json <- invalid_json
          binding$alternatives[[binding$active]]$sha256 <- sha256_text(
            invalid_json
          )
          binding
        }),
        "json|parse|circe|malformed",
        "Malformed embedded JSON must name node and alias.",
        node_mentions
      ),
      resolution_case(
        mutate_binding(node, function(binding) {
          not_object_json <- "[1, 2, 3]"
          binding$alternatives[[binding$active]]$json <- not_object_json
          binding$alternatives[[binding$active]]$sha256 <- sha256_text(
            not_object_json
          )
          binding
        }),
        "json|object|parse|circe|malformed",
        "Non-object embedded JSON must name node and alias.",
        node_mentions
      )
    ))
  }
  for (case in resolution_cases) {
    expect_error_matching(
      resolve_dag_baseline_covariates(case$graph),
      case$pattern, case$message, case$mentions
    )
  }
  assert_true(
    identical(graph$bindings(), original_bindings) &&
      identical(graph$adjustmentSets(), original_adjustments) &&
      identical(graph$roles(), original_roles),
    "Resolution rejection checks must not mutate the original graph."
  )

  # Fixture and reusable extraction helpers
  template_db <- file.path(scratch_root, "template.duckdb")
  fixture_index <- create_fixture_db(template_db)
  fixture_conditions <- fixture_condition_rows(fixture_index)
  index_dates <- as.Date(fixture_index$cohort_start_date)
  names(index_dates) <- as.character(fixture_index$subject_id)

  for (concept_id in dag_condition_specs$concept_id) {
    concept_rows <- fixture_conditions[
      fixture_conditions$concept_id == concept_id,
      ,
      drop = FALSE
    ]
    concept_match <- match(
      concept_rows$subject_id, as.character(fixture_index$subject_id)
    )
    concept_offsets <- as.numeric(
      concept_rows$condition_start_date -
        fixture_index$cohort_start_date[concept_match]
    )
    assert_true(
      all(
        c(
          -366L, -500L, -800L, -900L, -1000L, -1L, 0L, 1L
        ) %in% concept_offsets
      ),
      paste0(
        "Fixture for concept ", concept_id,
        " must include historical, boundary, and excluded day offsets."
      )
    )
    assert_true(
      all(
        c("101", "9007199254740995", "9007199254740997") %in%
          concept_rows$subject_id
      ) &&
        sum(
          concept_rows$subject_id == "102" &
            concept_offsets >= -99999L & concept_offsets <= -1L
        ) == 2L,
      paste0(
        "Fixture for concept ", concept_id,
        " must include leap/BIGINT subjects and duplicate positives."
      )
    )
  }
  assert_true(
    all(c("9007199254740995", "9007199254740997") %in%
      fixture_index$subject_id),
    "Fixture must include two distinct BIGINT IDs above 2^53."
  )
  assert_true(
    any(fixture_index$cohort_start_date == as.Date("2020-02-29")) &&
      all(c(1L, 2L) %in% fixture_index$cohort_definition_id),
    "Fixture must include both arms and a leap-date index."
  )

  fixture_copy <- function(name, statements = character(0)) {
    copy_fixture_db(
      template_db,
      file.path(scratch_root, paste0(name, ".duckdb")),
      statements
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
      graph_value, db_path, pattern, message, mentions = character(0),
      cohort_table = "cohort") {
    callback_called <- FALSE
    run <- function(baseline) { callback_called <<- TRUE; NULL }
    private_dirs_before <- list_private_scratch_dirs()
    expect_error_matching(
      with_dag_baseline_covariates(
        graph_value, db_path, run, cohort_table = cohort_table
      ),
      pattern, message, mentions
    )
    assert_true(!callback_called, paste0(message, " Callback was invoked."))
    assert_true(
      identical(
        sort(list_private_scratch_dirs()),
        sort(private_dirs_before)
      ),
      paste0(message, " Private scratch directory was not cleaned up.")
    )
  }

  make_extraction_callback <- function(source_db_path, cohort_table = "cohort") {
    force(source_db_path)
    force(cohort_table)
    function(baseline) {
      assert_true(
        is.list(baseline) && length(baseline) == 3L &&
          identical(
            sort(names(baseline)),
            c("connection_details", "covariate_map", "covariate_settings")
          ),
        paste0(
          "Callback input must contain exactly connection_details, ",
          "covariate_settings and covariate_map."
        )
      )
      assert_true(
        inherits(baseline$connection_details, "ConnectionDetails") &&
          inherits(baseline$covariate_settings$age, "covariateSettings") &&
          inherits(
            baseline$covariate_settings$baseline_conditions,
            "covariateSettings"
          ) &&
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
      if (.Platform$OS.type == "unix") {
        private_permissions <- as.integer(
          file.info(dirname(working_path))$mode
        )
        assert_true(
          identical(private_permissions, 448L),
          paste0(
            "Callback private scratch directory must have ",
            "0700 permission bits."
          )
        )
      }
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
        sprintf(
          paste(
            "SELECT cohort_definition_id,",
            "CAST(subject_id AS VARCHAR) AS subject_id,",
            "cohort_start_date, cohort_end_date FROM results.%s",
            "ORDER BY CAST(subject_id AS VARCHAR), cohort_definition_id"
          ),
          cohort_table
        ),
        snakeCaseToCamelCase = FALSE
      )
      results_tables <- DatabaseConnector::getTableNames(connection, "results")
      event_rows <- DatabaseConnector::querySql(
        connection,
        paste(
          "SELECT cohort_definition_id,",
          "CAST(subject_id AS VARCHAR) AS subject_id,",
          "cohort_start_date, cohort_end_date FROM results.dag_baseline_events",
          "ORDER BY CAST(subject_id AS VARCHAR), cohort_start_date,",
          "cohort_end_date, cohort_definition_id"
        ),
        snakeCaseToCamelCase = FALSE
      )
      index_rows <- stored_cohort
      index_rows$row_id <- as.integer(
        10000L + seq_len(nrow(index_rows)) * 10L
      )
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
            format(
              as.Date(index_rows$cohort_start_date[[index]]), "%Y-%m-%d"
            ),
            format(
              as.Date(index_rows$cohort_end_date[[index]]), "%Y-%m-%d"
            )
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

  assert_settings <- function(settings, expected_map, label) {
    assert_true(
      is.list(settings) && length(settings) == 2L &&
        identical(names(settings), c("age", "baseline_conditions")),
      paste0(
        label,
        ": settings must contain exactly age and baseline_conditions."
      )
    )
    assert_true(
      identical(
        settings$age,
        FeatureExtraction::createCovariateSettings(useDemographicsAge = TRUE)
      ),
      paste0(label, ": age setting must be age-only demographics settings.")
    )
    conditions <- settings$baseline_conditions
    assert_true(
      inherits(conditions, "covariateSettings") &&
        identical(
          as.integer(conditions$analysisId),
          expected_map$analysis_id[[2L]]
        ),
      paste0(label, ": baseline condition setting must use analysis ID 990.")
    )
    assert_true(
      identical(conditions$covariateCohortDatabaseSchema, "results") &&
        identical(
          conditions$covariateCohortTable, "dag_baseline_events"
        ),
      paste0(
        label, ": condition setting must name results.dag_baseline_events."
      )
    )
    assert_true(
      identical(conditions$valueType, "binary") &&
        identical(
          as.integer(conditions$startDay),
          expected_map$start_day[[2L]]
        ) &&
        identical(
          as.integer(conditions$endDay),
          expected_map$end_day[[2L]]
        ),
      paste0(
        label,
        ": condition setting must use binary [-99999, -1] days."
      )
    )
    cohorts <- conditions$covariateCohorts
    assert_true(
      is.data.frame(cohorts) && nrow(cohorts) == 4L &&
        all(c("cohortId", "cohortName") %in% names(cohorts)) &&
        identical(
          as.integer(cohorts$cohortId),
          as.integer(expected_map$source_cohort_id[2:5])
        ) &&
        identical(
          as.character(cohorts$cohortName),
          as.character(expected_map$alias[2:5])
        ),
      paste0(
        label,
        ": condition setting must map all four cohorts to active aliases."
      )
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
        all(as.integer(actual$cohort_definition_id) %in% 1:4) &&
          all(!is.na(actual$subject_id)) &&
          all(!is.na(actual$cohort_start_date)) &&
          all(!is.na(actual$cohort_end_date)),
        paste0(
          label,
          ": events must use planned cohorts with nonnull subject/dates."
        )
      )
      assert_true(
        all(as.Date(actual$cohort_start_date) ==
          as.Date(actual$cohort_end_date)),
        paste0(label, ": events must satisfy the point-event contract.")
      )
    }
    actual_keys <- paste(
      as.integer(actual$cohort_definition_id),
      as.character(actual$subject_id),
      format(as.Date(actual$cohort_start_date), "%Y-%m-%d"),
      sep = "|"
    )
    expected_keys <- paste(
      as.integer(expected$cohort_definition_id),
      as.character(expected$subject_id),
      format(as.Date(expected$cohort_start_date), "%Y-%m-%d"),
      sep = "|"
    )
    assert_true(
      identical(sort(actual_keys), sort(expected_keys)),
      paste0(
        label,
        ": episodes must match each active phenotype concept and cohort ID."
      )
    )
    invisible(TRUE)
  }

  assert_extraction <- function(
      result, expected_index, expected_map, expected_positive,
      expected_events, label, cohort_table = "cohort",
      source_results_tables = "cohort") {
    assert_settings(result$settings, expected_map, label)
    assert_covariate_map(
      result$map, expected_map, paste0(label, " callback map")
    )
    assert_event_rows(result$events, expected_events, label)
    assert_true(
      identical(
        sort(tolower(result$tables)),
        expected_private_results_tables(source_results_tables)
      ),
      paste0(
        label,
        ": results schema must contain only source cohort tables and dag tables."
      )
    )

    expected_index <- expected_index[
      order(expected_index$subject_id), , drop = FALSE
    ]
    rownames(expected_index) <- NULL
    stored <- result$stored
    assert_true(
      nrow(stored) == nrow(expected_index) &&
        identical(
          as.character(stored$subject_id),
          as.character(expected_index$subject_id)
        ) &&
        identical(
          as.integer(stored$cohort_definition_id),
          as.integer(expected_index$cohort_definition_id)
        ),
      paste0(
        label, ": stored results.", cohort_table,
        " subjects and arms must match."
      )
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
      paste0(
        label, ": stored results.", cohort_table,
        " dates must remain intact."
      )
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
      paste0(
        label, ": #dag_index arms and dates must match results.", cohort_table,
        "."
      )
    )

    covariates <- result$covariates
    assert_true(
      is.data.frame(covariates) &&
        all(c("rowId", "covariateId", "covariateValue") %in% names(covariates)),
      paste0(
        label, ": covariates must expose rowId, covariateId and covariateValue."
      )
    )
    row_id <- as.integer(covariates$rowId)
    covariate_id <- as.integer(covariates$covariateId)
    covariate_value <- as.numeric(covariates$covariateValue)
    assert_true(
      !anyNA(row_id) && !anyNA(covariate_id) && !anyNA(covariate_value) &&
        !anyDuplicated(paste(row_id, covariate_id, sep = ":")),
      paste0(label, ": covariates must be complete with distinct row/id pairs.")
    )
    planned_ids <- as.integer(expected_map$covariate_id)
    assert_true(
      all(covariate_id %in% planned_ids),
      paste0(
        label,
        ": covariates must contain only planned IDs 1002 and 1990/2990/3990/4990."
      )
    )
    age_id <- planned_ids[[1L]]
    age_rows <- covariates[covariate_id == age_id, , drop = FALSE]
    assert_true(
      nrow(age_rows) == nrow(expected_index),
      paste0(label, ": every index must have exactly one age row.")
    )
    age_match <- match(index_rows$row_id, as.integer(age_rows$rowId))
    assert_true(
      !anyNA(age_match),
      paste0(label, ": age rows must use study row_ids.")
    )
    expected_age <- as.integer(
      format(as.Date(expected_index$cohort_start_date), "%Y")
    ) - as.integer(expected_index$year_of_birth)
    assert_true(
      identical(
        as.numeric(age_rows$covariateValue[age_match]),
        as.numeric(expected_age)
      ),
      paste0(
        label,
        ": age must equal calendar index year minus year_of_birth."
      )
    )
    assert_true(
      length(expected_positive) == nrow(dag_condition_specs),
      paste0(label, ": expected positives must cover four conditions.")
    )
    for (index in seq_len(nrow(dag_condition_specs))) {
      condition_id <- planned_ids[[index + 1L]]
      expected_positive_rows <- as.integer(
        index_rows$row_id[
          index_rows$subject_id %in% expected_positive[[index]]
        ]
      )
      condition_rows <- covariates[
        covariate_id == condition_id, , drop = FALSE
      ]
      assert_true(
        nrow(condition_rows) == length(expected_positive_rows) &&
          setequal(as.integer(condition_rows$rowId), expected_positive_rows),
        paste0(
          label, ": sparse positives for ",
          dag_condition_specs$node[[index]],
          " must match in-window subjects."
        )
      )
      assert_true(
        all(as.numeric(condition_rows$covariateValue) == 1),
        paste0(
          label, ": qualifying rows for ",
          dag_condition_specs$node[[index]],
          " must have value 1."
        )
      )
    }

    analysis_ref <- result$analysis_ref
    assert_true(
      is.data.frame(analysis_ref) &&
        all(c("analysisId", "startDay", "endDay", "isBinary") %in%
          names(analysis_ref)) &&
        all(expected_map$analysis_id %in% as.integer(analysis_ref$analysisId)),
      paste0(
        label, ": analysisRef must retain both planned analysis IDs."
      )
    )
    baseline_analysis <- analysis_ref[
      as.integer(analysis_ref$analysisId) == expected_map$analysis_id[[2L]],
      ,
      drop = FALSE
    ]
    assert_true(
      nrow(baseline_analysis) == 1L &&
        identical(
          as.integer(baseline_analysis$startDay),
          expected_map$start_day[[2L]]
        ) &&
        identical(
          as.integer(baseline_analysis$endDay),
          expected_map$end_day[[2L]]
        ) &&
        identical(as.character(baseline_analysis$isBinary), "Y"),
      paste0(
        label,
        ": baseline analysis metadata must retain window and binary type."
      )
    )
    covariate_ref <- result$covariate_ref
    ref_ids <- if (is.data.frame(covariate_ref) &&
        nrow(covariate_ref) > 0L &&
        "covariateId" %in% names(covariate_ref)) {
      as.integer(covariate_ref$covariateId)
    } else {
      integer(0)
    }
    assert_true(
      age_id %in% ref_ids,
      paste0(label, ": age covariate metadata must be retained.")
    )
    has_present_conditions <- any(vapply(
      expected_positive, function(subjects) length(subjects) > 0L, logical(1)
    ))
    if (has_present_conditions) {
      assert_true(
        is.data.frame(covariate_ref) &&
          all(c("covariateId", "covariateName") %in%
            names(covariate_ref)),
        paste0(
          label,
          ": covariateRef must expose IDs and names for present conditions."
        )
      )
    }
    for (index in seq_len(nrow(dag_condition_specs))) {
      if (length(expected_positive[[index]]) == 0L) next
      condition_id <- planned_ids[[index + 1L]]
      condition_ref <- covariate_ref[
        ref_ids == condition_id, , drop = FALSE
      ]
      assert_true(
        nrow(condition_ref) == 1L &&
          grepl(
            expected_map$alias[[index + 1L]],
            as.character(condition_ref$covariateName[[1L]]),
            fixed = TRUE
          ),
        paste0(
          label, ": covariateRef metadata must name active alias for ",
          dag_condition_specs$node[[index]], "."
        )
      )
    }
    invisible(TRUE)
  }

  run_extraction <- function(
      graph_value, db_path, expected_index, expected_map,
      expected_positive, expected_events, label,
      cohort_table = "cohort", source_results_tables = "cohort") {
    hash_before <- source_md5(db_path)
    assert_true(
      identical(
        read_results_tables(db_path),
        sort(tolower(source_results_tables))
      ),
      paste0(label, ": source fixture results tables differ from expectation.")
    )
    result <- with_dag_baseline_covariates(
      graph_value, db_path,
      make_extraction_callback(db_path, cohort_table = cohort_table),
      cohort_table = cohort_table
    )
    assert_extraction(
      result, expected_index, expected_map,
      expected_positive, expected_events, label,
      cohort_table = cohort_table,
      source_results_tables = source_results_tables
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
      identical(
        read_results_tables(db_path),
        sort(tolower(source_results_tables))
      ) &&
        !file.exists(paste0(db_path, ".wal")),
      paste0(label, ": source must contain no dag_baseline_events tables.")
    )
    result
  }

  # Baseline, lookback boundary, alternative, prevalence, arm, and table checks
  base_phenotype_concepts <- dag_condition_specs$concept_id
  base_expected_subjects <- sort(c(
    "101", "102", "103", "104", "105", "108",
    "9007199254740995", "9007199254740997"
  ))
  base_positive <- expected_covariate_positives(
    fixture_index, fixture_conditions, base_phenotype_concepts
  )
  base_events <- expected_events_for(
    fixture_conditions, base_phenotype_concepts
  )
  assert_true(
    all(vapply(
      base_positive,
      function(subjects) identical(subjects, base_expected_subjects),
      logical(1)
    )),
    paste0(
      "Base fixture positives must include historical events and exclude ",
      "index-day/post-index events."
    )
  )

  base_db <- fixture_copy("base-read-only")
  Sys.chmod(base_db, mode = "0444")
  assert_true(
    file.access(base_db, mode = 2L) != 0L,
    "Base fixture source database must be read-only."
  )
  run_extraction(
    graph, base_db, fixture_index, base_map,
    base_positive, base_events, "Base extraction"
  )

  distinctive_specs <- data.frame(
    subject_id = c(
      "101", "102", "106",
      "103", "104", "107",
      "105", "108", "106",
      "9007199254740995", "9007199254740997", "101"
    ),
    concept_id = c(
      rep(dag_condition_specs$concept_id[[1L]], 3L),
      rep(dag_condition_specs$concept_id[[2L]], 3L),
      rep(dag_condition_specs$concept_id[[3L]], 3L),
      rep(dag_condition_specs$concept_id[[4L]], 3L)
    ),
    offset_days = c(
      -365L, -1L, 0L,
      -366L, -500L, 1L,
      -800L, -900L, 1L,
      -1000L, -1L, 0L
    ),
    stringsAsFactors = FALSE
  )
  distinctive_conditions <- data.frame(
    subject_id = distinctive_specs$subject_id,
    concept_id = as.integer(distinctive_specs$concept_id),
    condition_start_date = as.Date(
      index_dates[distinctive_specs$subject_id] +
        distinctive_specs$offset_days
    ),
    stringsAsFactors = FALSE
  )
  distinctive_values <- sprintf(
    "(%d, %s, %d, DATE '%s')",
    5000L + seq_len(nrow(distinctive_conditions)),
    distinctive_conditions$subject_id,
    distinctive_conditions$concept_id,
    format(distinctive_conditions$condition_start_date, "%Y-%m-%d")
  )
  distinctive_statements <- c(
    paste0(
      "DELETE FROM main.condition_occurrence ",
      "WHERE condition_concept_id IN (",
      paste(dag_condition_specs$concept_id, collapse = ", "), ")"
    ),
    paste0(
      "INSERT INTO main.condition_occurrence ",
      "(condition_occurrence_id, person_id, condition_concept_id, ",
      "condition_start_date) VALUES ",
      paste(distinctive_values, collapse = ", ")
    )
  )
  distinctive_db <- fixture_copy(
    "distinctive-concept-mapping", distinctive_statements
  )
  distinctive_positive <- expected_covariate_positives(
    fixture_index, distinctive_conditions, base_phenotype_concepts
  )
  distinctive_expected <- list(
    sort(c("101", "102")),
    sort(c("103", "104")),
    sort(c("105", "108")),
    sort(c("9007199254740995", "9007199254740997"))
  )
  assert_true(
    identical(distinctive_positive, distinctive_expected),
    paste0(
      "Distinctive fixture must assign disjoint positive subjects ",
      "to each concept-to-cohort mapping."
    )
  )
  distinctive_events <- expected_events_for(
    distinctive_conditions, base_phenotype_concepts
  )
  assert_true(
    all(tabulate(distinctive_events$cohort_definition_id, nbins = 4L) == 3L),
    "Each distinctive condition phenotype must emit its own fixture events."
  )
  run_extraction(
    graph, distinctive_db, fixture_index, base_map,
    distinctive_positive, distinctive_events,
    "Distinctive concept mapping extraction"
  )

  lower_extra <- do.call(rbind, lapply(
    dag_condition_specs$concept_id,
    function(concept_id) {
      data.frame(
        subject_id = c("106", "107"),
        concept_id = c(as.integer(concept_id), as.integer(concept_id)),
        condition_start_date = as.Date(c(
          index_dates[["106"]] - 99999L,
          index_dates[["107"]] - 100000L
        )),
        stringsAsFactors = FALSE
      )
    }
  ))
  rownames(lower_extra) <- NULL
  lower_offsets <- as.numeric(
    lower_extra$condition_start_date -
      index_dates[as.character(lower_extra$subject_id)]
  )
  assert_true(
    all(lower_extra$condition_start_date >= as.Date("1700-01-01")) &&
      all(unique(lower_offsets) %in% c(-99999, -100000)),
    "Lower-bound fixture dates must span -99999L and -100000L in the 1700s."
  )
  lower_conditions <- rbind(fixture_conditions, lower_extra)
  rownames(lower_conditions) <- NULL
  lower_values <- sprintf(
    "(%d, %s, %d, DATE '%s')",
    1000L + seq_len(nrow(lower_extra)),
    lower_extra$subject_id,
    lower_extra$concept_id,
    format(lower_extra$condition_start_date, "%Y-%m-%d")
  )
  lower_statements <- c(
    paste(
      "UPDATE main.observation_period",
      "SET observation_period_start_date = DATE '1700-01-01'"
    ),
    paste0(
      "INSERT INTO main.condition_occurrence ",
      "(condition_occurrence_id, person_id, condition_concept_id, ",
      "condition_start_date) VALUES ",
      paste(lower_values, collapse = ", ")
    )
  )
  lower_db <- fixture_copy("lower-lookback-boundary", lower_statements)
  lower_positive <- expected_covariate_positives(
    fixture_index, lower_conditions, base_phenotype_concepts
  )
  lower_events <- expected_events_for(
    lower_conditions, base_phenotype_concepts
  )
  assert_true(
    all(vapply(
      lower_positive,
      function(subjects) {
        "106" %in% subjects && !("107" %in% subjects)
      },
      logical(1)
    )),
    paste0(
      "Lower boundary fixture must capture -99999L as positive and exclude ",
      "-100000L."
    )
  )
  run_extraction(
    graph, lower_db, fixture_index, base_map,
    lower_positive, lower_events, "Lower lookback boundary extraction"
  )

  original_alias <- dag_condition_specs$alias[[1L]]
  ulcer_node <- dag_condition_specs$node[[1L]]
  alternative_alias <- "ulcerAlternativeStarts"
  ulcer_binding <- original_bindings[[ulcer_node]]$alternatives[[
    original_alias
  ]]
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
  alt_capr <- expected_capr_bindings_from_graph(alternative_graph)
  alt_map <- expected_covariate_map_from_capr(alt_capr)
  alt_resolution <- resolve_dag_baseline_covariates(alternative_graph)
  assert_covariate_map(alt_resolution$covariate_map, alt_map, "Alternative map")
  assert_capr_bindings(
    alt_resolution$capr_bindings, alt_capr, "Alternative bindings"
  )
  stable_columns <- c(
    "analysis_id", "covariate_id", "source_cohort_id", "start_day", "end_day"
  )
  assert_true(
    identical(
      alt_resolution$covariate_map[, stable_columns, drop = FALSE],
      resolution$covariate_map[, stable_columns, drop = FALSE]
    ),
    "Active alternative must keep analysis/covariate IDs and window stable."
  )
  for (column in names(resolution$capr_bindings)) {
    assert_true(
      identical(
        alt_resolution$capr_bindings[[column]][-1L],
        resolution$capr_bindings[[column]][-1L]
      ),
      paste0(
        "Unrelated capr_bindings ", column,
        " must remain unchanged on the alternative graph."
      )
    )
  }
  for (column in names(resolution$covariate_map)) {
    assert_true(
      identical(
        alt_resolution$covariate_map[[column]][-2L],
        resolution$covariate_map[[column]][-2L]
      ),
      paste0(
        "Unrelated covariate_map ", column,
        " must remain unchanged on the alternative graph."
      )
    )
  }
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
  alt_phenotypes <- c(80180L, dag_condition_specs$concept_id[2:4])
  alt_positive <- expected_covariate_positives(
    fixture_index, fixture_conditions, alt_phenotypes
  )
  assert_true(
    identical(
      alt_positive[[1L]],
      sort(c("101", "102", "104", "105", "107", "108"))
    ) &&
      identical(alt_positive[2:4], base_positive[2:4]),
    "Active alternative must change only the switched phenotype positives."
  )
  alt_events <- expected_events_for(fixture_conditions, alt_phenotypes)
  alternative_db <- fixture_copy("active-alternative")
  run_extraction(
    alternative_graph, alternative_db, fixture_index, alt_map,
    alt_positive, alt_events, "Active alternative extraction"
  )

  cad_concept_id <- dag_condition_specs$concept_id[[3L]]
  partial_conditions <- fixture_conditions[
    fixture_conditions$concept_id != cad_concept_id,
    ,
    drop = FALSE
  ]
  partial_positive <- expected_covariate_positives(
    fixture_index, partial_conditions, base_phenotype_concepts
  )
  partial_events <- expected_events_for(
    partial_conditions, base_phenotype_concepts
  )
  assert_true(
    length(partial_positive[[3L]]) == 0L &&
      all(vapply(
        partial_positive[c(1L, 2L, 4L)],
        function(subjects) length(subjects) > 0L,
        logical(1)
      )),
    "Partial zero prevalence fixture must remove only CAD positives."
  )
  partial_db <- fixture_copy(
    "partial-zero-prevalence",
    sprintf(
      "DELETE FROM main.condition_occurrence WHERE condition_concept_id = %d",
      cad_concept_id
    )
  )
  run_extraction(
    graph, partial_db, fixture_index, base_map,
    partial_positive, partial_events, "Partial zero prevalence extraction"
  )

  all_condition_ids_sql <- paste(
    dag_condition_specs$concept_id, collapse = ", "
  )
  total_conditions <- fixture_conditions[
    !(fixture_conditions$concept_id %in% dag_condition_specs$concept_id),
    ,
    drop = FALSE
  ]
  total_positive <- expected_covariate_positives(
    fixture_index, total_conditions, base_phenotype_concepts
  )
  total_events <- expected_events_for(
    total_conditions, base_phenotype_concepts
  )
  assert_true(
    all(vapply(
      total_positive,
      function(subjects) length(subjects) == 0L,
      logical(1)
    )),
    "Total zero prevalence fixture must have no condition positives."
  )
  total_db <- fixture_copy(
    "total-zero-prevalence",
    paste0(
      "DELETE FROM main.condition_occurrence ",
      "WHERE condition_concept_id IN (", all_condition_ids_sql, ")"
    )
  )
  run_extraction(
    graph, total_db, fixture_index, base_map,
    total_positive, total_events, "Total zero prevalence extraction"
  )

  single_db <- fixture_copy(
    "single-arm", "DELETE FROM results.cohort WHERE cohort_definition_id = 2"
  )
  single_index <- fixture_index[
    fixture_index$cohort_definition_id == 1L, , drop = FALSE
  ]
  rownames(single_index) <- NULL
  single_positive <- expected_covariate_positives(
    single_index, fixture_conditions, base_phenotype_concepts
  )
  assert_true(
    all(vapply(
      single_positive,
      function(subjects) {
        identical(
          subjects, sort(c("101", "103", "105", "9007199254740995"))
        )
      },
      logical(1)
    )),
    "Single-arm fixture must restrict positives to arm 1 subjects."
  )
  run_extraction(
    graph, single_db, single_index, base_map,
    single_positive, base_events, "Single arm extraction"
  )

  on_treatment_statements <- c(
    paste(
      "CREATE TABLE results.cohort_on_treatment (",
      "cohort_definition_id BIGINT, subject_id BIGINT,",
      "cohort_start_date DATE, cohort_end_date DATE)"
    ),
    paste(
      "INSERT INTO results.cohort_on_treatment",
      "SELECT cohort_definition_id, subject_id, cohort_start_date,",
      "cohort_start_date + 540 FROM results.cohort"
    )
  )
  on_treatment_db <- fixture_copy(
    "cohort-on-treatment", on_treatment_statements
  )
  on_treatment_index <- fixture_index
  on_treatment_index$cohort_end_date <-
    on_treatment_index$cohort_start_date + 540L
  assert_true(
    all(as.numeric(
      on_treatment_index$cohort_end_date -
        on_treatment_index$cohort_start_date
    ) > 365L),
    "On-treatment fixture must include follow-up beyond 365 days."
  )
  on_treatment_positive <- expected_covariate_positives(
    on_treatment_index, fixture_conditions, base_phenotype_concepts
  )
  run_extraction(
    graph, on_treatment_db, on_treatment_index, base_map,
    on_treatment_positive, base_events,
    "On-treatment cohort extraction",
    cohort_table = "cohort_on_treatment",
    source_results_tables = c("cohort", "cohort_on_treatment")
  )

  missing_on_treatment_db <- fixture_copy("missing-on-treatment")
  expect_pre_callback_error(
    graph, missing_on_treatment_db,
    "cohort_on_treatment|missing|do not exist",
    "Missing results.cohort_on_treatment must be rejected before callback.",
    mentions = c("results.cohort_on_treatment"),
    cohort_table = "cohort_on_treatment"
  )

  on_treatment_corruptions <- list(
    list(
      name = "on-treatment-wrong-arm",
      sql = paste(
        "UPDATE results.cohort_on_treatment",
        "SET cohort_definition_id = 3 WHERE subject_id = 101"
      ),
      pattern = "arm|cohort_definition_id",
      message = paste0(
        "An unsupported arm in results.cohort_on_treatment ",
        "must be rejected."
      )
    ),
    list(
      name = "on-treatment-duplicate-subject",
      sql = paste(
        "INSERT INTO results.cohort_on_treatment",
        "SELECT 2, subject_id, cohort_start_date, cohort_end_date",
        "FROM results.cohort_on_treatment WHERE subject_id = 103"
      ),
      pattern = "duplicate",
      message = paste0(
        "A duplicate subject in results.cohort_on_treatment ",
        "must be rejected."
      )
    ),
    list(
      name = "on-treatment-null-start-date",
      sql = paste(
        "UPDATE results.cohort_on_treatment SET cohort_start_date = NULL",
        "WHERE subject_id = 104"
      ),
      pattern = "cohort_start_date|missing|invalid",
      message = paste0(
        "A null start date in results.cohort_on_treatment ",
        "must be rejected."
      )
    ),
    list(
      name = "on-treatment-reversed-dates",
      sql = paste(
        "UPDATE results.cohort_on_treatment",
        "SET cohort_end_date = DATE '2019-01-01'",
        "WHERE subject_id = 105"
      ),
      pattern = "cohort_end_date|end.*start|before",
      message = paste0(
        "Reversed dates in results.cohort_on_treatment ",
        "must be rejected."
      )
    )
  )
  for (case in on_treatment_corruptions) {
    case_db <- fixture_copy(
      case$name, c(on_treatment_statements, case$sql)
    )
    assert_true(
      identical(
        read_results_tables(case_db),
        c("cohort", "cohort_on_treatment")
      ),
      paste0(case$message, " Fixture tables differ from expectation.")
    )
    hash_before <- source_md5(case_db)
    expect_pre_callback_error(
      graph, case_db, case$pattern, case$message,
      mentions = c("results.cohort_on_treatment"),
      cohort_table = "cohort_on_treatment"
    )
    assert_true(
      identical(source_md5(case_db), hash_before) &&
        identical(
          read_results_tables(case_db),
          c("cohort", "cohort_on_treatment")
        ) &&
        !file.exists(paste0(case_db, ".wal")),
      paste0(case$message, " Source database must remain unchanged.")
    )
  }

  invalid_cohort_tables <- list(
    "", "COHORT", "cohort_on", "cohort_on_treatment_extra", "cohort ",
    "cohort; DROP TABLE results.cohort",
    c("cohort", "cohort_on_treatment"), NA_character_, NULL, 1L
  )
  for (bad_table in invalid_cohort_tables) {
    callback_called <- FALSE
    run <- function(baseline) { callback_called <<- TRUE; NULL }
    private_dirs_before <- list_private_scratch_dirs()
    expect_error_matching(
      with_dag_baseline_covariates(
        graph,
        file.path(scratch_root, "never-created-source.duckdb"),
        run,
        cohort_table = bad_table
      ),
      "cohort_table|cohort_on_treatment",
      paste0(
        "Invalid cohort_table value must be rejected before copying: ",
        paste(deparse(bad_table), collapse = "")
      )
    )
    assert_true(
      !callback_called,
      "Invalid cohort_table callback must not be invoked."
    )
    assert_true(
      identical(
        sort(list_private_scratch_dirs()),
        sort(private_dirs_before)
      ),
      "Invalid cohort_table must not allocate a private scratch directory."
    )
  }

  # Direct materializer guard checks
  assert_true(
    !exists(
      "materialize_dag_ulcer_events", mode = "function", inherits = TRUE
    ),
    "Obsolete materialize_dag_ulcer_events() must no longer be defined."
  )
  assert_true(
    exists(
      "materialize_dag_baseline_events", mode = "function", inherits = TRUE
    ),
    "materialize_dag_baseline_events() must be defined."
  )

  valid_bindings <- resolution$capr_bindings
  direct_db <- fixture_copy("direct-materialize")
  direct_connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = direct_db
  )
  tryCatch(
    {
      expect_materialize_error <- function(
          bindings, pattern, message, mentions = character(0)) {
        expect_error_matching(
          materialize_dag_baseline_events(direct_connection, bindings),
          pattern, message, mentions
        )
      }

      expect_materialize_error(
        NULL, "data.frame|capr_bindings",
        "A NULL capr_bindings value must be rejected."
      )
      missing_columns_bindings <- valid_bindings[
        , c("source_cohort_id", "node", "alias", "json"), drop = FALSE
      ]
      expect_materialize_error(
        missing_columns_bindings,
        "sha256|column|required|capr_bindings",
        "capr_bindings missing a required column must be rejected."
      )
      empty_bindings <- valid_bindings[0L, , drop = FALSE]
      expect_materialize_error(
        empty_bindings,
        "empty|nonempty|row|at least one|capr_bindings",
        "An empty capr_bindings data frame must be rejected."
      )
      duplicate_id_bindings <- valid_bindings
      duplicate_id_bindings$source_cohort_id[[2L]] <-
        duplicate_id_bindings$source_cohort_id[[1L]]
      expect_materialize_error(
        duplicate_id_bindings,
        "duplicate|source_cohort_id|distinct|unique",
        "Duplicate source_cohort_id values must be rejected."
      )
      zero_id_bindings <- valid_bindings
      zero_id_bindings$source_cohort_id[[3L]] <- 0L
      expect_materialize_error(
        zero_id_bindings,
        "source_cohort_id|positive|whole|integer|invalid|cohort",
        "A non-positive source_cohort_id must be rejected."
      )
      na_id_bindings <- valid_bindings
      na_id_bindings$source_cohort_id[[3L]] <- NA_integer_
      expect_materialize_error(
        na_id_bindings,
        "source_cohort_id|missing|NA|invalid|cohort",
        "An NA source_cohort_id must be rejected."
      )
      duplicate_alias_bindings <- valid_bindings
      duplicate_alias_bindings$alias[[2L]] <-
        duplicate_alias_bindings$alias[[1L]]
      expect_materialize_error(
        duplicate_alias_bindings,
        "duplicate|alias|unique",
        "Duplicate capr_bindings alias values must be rejected."
      )
      blank_node_bindings <- valid_bindings
      blank_node_bindings$node[[1L]] <- "   "
      expect_materialize_error(
        blank_node_bindings,
        "node|blank|empty|nonempty",
        "A blank capr_bindings node must be rejected."
      )
      blank_alias_bindings <- valid_bindings
      blank_alias_bindings$alias[[1L]] <- ""
      expect_materialize_error(
        blank_alias_bindings,
        "alias|blank|empty|nonempty",
        "A blank capr_bindings alias must be rejected."
      )
      blank_json_bindings <- valid_bindings
      blank_json_bindings$json[[1L]] <- ""
      blank_json_bindings$sha256[[1L]] <- sha256_text("")
      expect_materialize_error(
        blank_json_bindings,
        "json|blank|empty|nonempty",
        "A blank capr_bindings JSON value must be rejected."
      )
      blank_sha_bindings <- valid_bindings
      blank_sha_bindings$sha256[[1L]] <- ""
      expect_materialize_error(
        blank_sha_bindings,
        "SHA-256|sha256|sha|blank|empty|nonempty|missing",
        "A blank capr_bindings SHA-256 must be rejected."
      )
      mismatch_bindings <- valid_bindings
      mismatch_bindings$sha256[[1L]] <- strrep("0", 64L)
      expect_materialize_error(
        mismatch_bindings,
        "SHA-256|sha256|mismatch",
        "A capr_bindings SHA-256 mismatch must be rejected."
      )
      malformed_bindings <- valid_bindings
      bad_json <- "{not valid json"
      malformed_bindings$json[[2L]] <- bad_json
      malformed_bindings$sha256[[2L]] <- sha256_text(bad_json)
      expect_materialize_error(
        malformed_bindings,
        "Circe|compile|json|parse|malformed|phenotype",
        "Malformed JSON must fail Circe compilation and name the phenotype.",
        c(
          dag_condition_specs$node[[2L]],
          dag_condition_specs$alias[[2L]],
          "cohort"
        )
      )
      invalid_circe_json <- '{"unexpected": true}'
      invalid_circe_bindings <- valid_bindings
      invalid_circe_bindings$json[[1L]] <- invalid_circe_json
      invalid_circe_bindings$sha256[[1L]] <- sha256_text(
        invalid_circe_json
      )
      expect_materialize_error(
        invalid_circe_bindings,
        "Circe|compile|json|phenotype|invalid",
        paste0(
          "Syntactically valid but uncompilable JSON must name the ",
          "phenotype."
        ),
        c(
          dag_condition_specs$node[[1L]],
          dag_condition_specs$alias[[1L]],
          "cohort"
        )
      )
      direct_tables <- DBI::dbGetQuery(
        direct_connection,
        "
        SELECT lower(table_name) AS table_name
        FROM information_schema.tables
        WHERE lower(table_schema) = 'results'
        ORDER BY lower(table_name)
        "
      )$table_name
      assert_true(
        identical(direct_tables, "cohort"),
        "Rejected capr_bindings must not create any dag_baseline_events tables."
      )
    },
    finally = {
      if (DBI::dbIsValid(direct_connection)) {
        DBI::dbDisconnect(direct_connection, shutdown = TRUE)
      }
    }
  )
  assert_true(
    identical(read_results_tables(direct_db), "cohort") &&
      !file.exists(paste0(direct_db, ".wal")),
    "Direct materializer checks must leave the scratch copy unchanged."
  )

  closed_db <- fixture_copy("direct-closed-connection")
  closed_connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = closed_db
  )
  DBI::dbDisconnect(closed_connection, shutdown = TRUE)
  expect_error_matching(
    materialize_dag_baseline_events(closed_connection, valid_bindings),
    "connection|open|valid",
    "A closed connection must be rejected by the materializer."
  )
  assert_true(
    !any(grepl("^dag_baseline_events", read_results_tables(closed_db))),
    "Closed-connection rejection must not create baseline event tables."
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
  wal_hash <- source_md5(wal_db)
  expect_pre_callback_error(
    graph, wal_db, "write-ahead|\\.wal|WAL",
    "An adjacent write-ahead log must be rejected."
  )
  assert_true(
    identical(source_md5(wal_db), wal_hash) &&
      file.exists(paste0(wal_db, ".wal")),
    "Adjacent WAL rejection must not alter the source database or WAL."
  )

  normalized_wal_db <- fixture_copy("normalized-wal-target")
  normalized_wal_link <- file.path(
    scratch_root, "normalized-wal-link.duckdb"
  )
  assert_true(
    isTRUE(file.symlink(normalized_wal_db, normalized_wal_link)) &&
      file.exists(normalized_wal_link),
    "Could not create symlink for normalized WAL check."
  )
  assert_true(
    file.create(paste0(normalized_wal_db, ".wal")),
    "Could not create normalized fixture WAL file."
  )
  normalized_wal_hash <- source_md5(normalized_wal_db)
  expect_pre_callback_error(
    graph, normalized_wal_link, "write-ahead|\\.wal|WAL",
    "A WAL next to the normalized source path must be rejected."
  )
  assert_true(
    identical(source_md5(normalized_wal_db), normalized_wal_hash),
    "Normalized WAL rejection must leave the source database unchanged."
  )

  sql_case <- function(name, sql, pattern, message) {
    list(name = name, sql = sql, pattern = pattern, message = message)
  }
  invalid_sql_cases <- list(
    sql_case(
      "missing-cohort", "DROP TABLE results.cohort",
      "results\\.cohort|missing|do not exist",
      "Missing results.cohort must be rejected."
    ),
    sql_case(
      "missing-cohort-column",
      "ALTER TABLE results.cohort DROP COLUMN cohort_end_date",
      "cohort_end_date|column|missing",
      "results.cohort missing a required column must be rejected."
    ),
    sql_case(
      "missing-person", "DROP TABLE main.person",
      "main\\.person|missing|do not exist",
      "Missing main.person must be rejected."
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
      paste(
        "UPDATE results.cohort SET cohort_end_date = DATE '2019-01-01'",
        "WHERE subject_id = '105'"
      ),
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
      "table-collision-inclusion",
      "CREATE TABLE results.dag_baseline_events_inclusion (dummy INTEGER)",
      "collision|already exist|dag_baseline_events_inclusion",
      "An existing companion table must abort before generation."
    ),
    sql_case(
      "table-collision-main",
      "CREATE TABLE results.dag_baseline_events (dummy INTEGER)",
      "collision|already exist|dag_baseline_events",
      "An existing baseline events table must abort before generation."
    )
  )
  for (case in invalid_sql_cases) {
    case_db <- fixture_copy(case$name, case$sql)
    hash_before <- source_md5(case_db)
    tables_before <- read_results_tables(case_db)
    expect_pre_callback_error(
      graph, case_db, case$pattern, case$message
    )
    assert_true(
      identical(source_md5(case_db), hash_before),
      paste0(case$message, " Source database must remain unchanged.")
    )
    assert_true(
      identical(read_results_tables(case_db), tables_before) &&
        !file.exists(paste0(case_db, ".wal")),
      paste0(case$message, " Source tables and WAL must remain unchanged.")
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
  interval_db <- fixture_copy("non-point-ulcer")
  interval_hash <- source_md5(interval_db)
  expect_pre_callback_error(
    interval_graph, interval_db, "point-event|point event|non-point",
    "A non-point ulcer alternative must fail before the callback.",
    mentions = c(ulcer_node, "ulcerLongStay")
  )
  assert_true(
    identical(source_md5(interval_db), interval_hash) &&
      identical(read_results_tables(interval_db), "cohort") &&
      !file.exists(paste0(interval_db, ".wal")),
    "Non-point ulcer rejection must preserve the source database."
  )

  cad_node <- dag_condition_specs$node[[3L]]
  cad_interval_graph <- graph$clone(deep = TRUE)
  cad_interval_graph <- CausalGraph::bindPhenotype(
    causalGraph = cad_interval_graph, node = cad_node, type = "capr",
    definition = make_capr_cohort(
      cad_concept_id, "Synthetic CAD interval", offset_days = 30L
    ),
    alias = "cadLongStay"
  )
  cad_interval_graph <- CausalGraph::setActiveBinding(
    causalGraph = cad_interval_graph,
    node = cad_node, alias = "cadLongStay"
  )
  cad_interval_db <- fixture_copy("non-point-cad")
  cad_interval_hash <- source_md5(cad_interval_db)
  expect_pre_callback_error(
    cad_interval_graph, cad_interval_db, "point-event|point event|non-point",
    "A non-point CAD alternative must fail before the callback.",
    mentions = c(cad_node, "cadLongStay")
  )
  assert_true(
    identical(source_md5(cad_interval_db), cad_interval_hash) &&
      identical(read_results_tables(cad_interval_db), "cohort") &&
      !file.exists(paste0(cad_interval_db, ".wal")),
    "Non-point CAD rejection must preserve the source database."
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
    paste0(
      "A failing callback must leave no dag_baseline_events tables ",
      "in the source."
    )
  )

  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_dag_baseline_covariate_checks()
  cat("DAG baseline covariate checks passed.\n")
}
