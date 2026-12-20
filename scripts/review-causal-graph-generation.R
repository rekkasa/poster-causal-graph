#!/usr/bin/env Rscript
#
# Review CausalGraph cohort generation against the simulated OMOP DuckDB
# database and write per-cohort diagnostics.
#
# Run from the project root:
#   Rscript scripts/review-causal-graph-generation.R [db_path] [out_csv]

stop_with <- function(message) {
  stop(message, call. = FALSE)
}

check_review_dependencies <- function(packages) {
  if (!is.character(packages) ||
      length(packages) == 0L ||
      anyNA(packages)) {
    stop_with(
      "packages must be a nonempty character vector without NA values."
    )
  }
  installed <- vapply(
    packages,
    function(package_name) {
      requireNamespace(package_name, quietly = TRUE)
    },
    logical(1)
  )
  missing_packages <- packages[!installed]
  if (length(missing_packages) > 0L) {
    stop_with(
      paste0(
        "Missing required package(s): ",
        paste(missing_packages, collapse = ", "),
        ". Install CRAN packages with install.packages() and OHDSI ",
        "packages from GitHub (for example, ",
        "remotes::install_github(\"OHDSI/Capr\"))."
      )
    )
  }
  invisible(TRUE)
}

validate_sql_identifier <- function(value, arg_name) {
  if (!is.character(arg_name) ||
      length(arg_name) != 1L ||
      is.na(arg_name) ||
      !nzchar(arg_name)) {
    stop_with("arg_name must be a nonempty character scalar.")
  }
  if (!is.character(value) ||
      length(value) != 1L ||
      is.na(value) ||
      !grepl("^[A-Za-z_][A-Za-z0-9_]*$", value)) {
    stop_with(
      sprintf(
        paste0(
          "%s must be a single SQL identifier matching ",
          "^[A-Za-z_][A-Za-z0-9_]*$."
        ),
        arg_name
      )
    )
  }
  value
}

parse_review_args <- function(cli_args) {
  if (!is.character(cli_args)) {
    stop_with("cli_args must be a character vector.")
  }
  usage_message <- paste0(
    "Usage: Rscript scripts/review-causal-graph-generation.R ",
    "[db_path] [out_csv]"
  )
  if (length(cli_args) > 2L) {
    stop_with(usage_message)
  }
  if (anyNA(cli_args) ||
      any(!nzchar(trimws(cli_args)))) {
    stop_with(
      paste0(
        usage_message,
        "\nCLI arguments must be nonempty strings."
      )
    )
  }
  list(
    db_path = if (length(cli_args) >= 1L) {
      cli_args[[1L]]
    } else {
      "simulation-output/gp-50000-20261217/omopsim.duckdb"
    },
    out_csv = if (length(cli_args) >= 2L) {
      cli_args[[2L]]
    } else {
      NULL
    }
  )
}

build_review_causal_graph <- function() {
  check_review_dependencies(c("CausalGraph", "Capr"))

  graph <- tryCatch(
    {
      node_names <- c(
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
      graph <- CausalGraph::emptyCausalGraph(
        name = "Simplified clinical NSAID GI-bleed DAG",
        description = paste0(
          "Clinical initiation, recorded baseline confounders, and incident ",
          "GI bleeding during follow-up with competing death."
        )
      )
      for (node_name in node_names) {
        graph <- CausalGraph::addNode(
          causalGraph = graph,
          name = node_name
        )
      }
      graph |>
        CausalGraph::addCausal(
          cause = "Age at initiation",
          effect = c(
            "NSAID initiation choice",
            "Recorded active PPI exposure",
            "GI bleed during follow-up"
          )
        ) |>
        CausalGraph::addCausal(
          cause = "Recorded prior peptic ulcer disease",
          effect = c(
            "NSAID initiation choice",
            "Recorded active PPI exposure",
            "GI bleed during follow-up"
          )
        ) |>
        CausalGraph::addCausal(
          cause = "Recorded prior hypertension",
          effect = c(
            "NSAID initiation choice",
            "Recorded prior CAD",
            "GI bleed during follow-up"
          )
        ) |>
        CausalGraph::addCausal(
          cause = "Recorded prior CAD",
          effect = c(
            "NSAID initiation choice",
            "GI bleed during follow-up"
          )
        ) |>
        CausalGraph::addCausal(
          cause = "Recorded prior GI bleeding",
          effect = c(
            "NSAID initiation choice",
            "GI bleed during follow-up"
          )
        ) |>
        CausalGraph::addCausal(
          cause = "NSAID initiation choice",
          effect = "Recorded active NSAID exposure"
        ) |>
        CausalGraph::addCausal(
          cause = c(
            "Recorded active NSAID exposure",
            "Recorded active PPI exposure"
          ),
          effect = "GI bleed during follow-up"
        ) |>
        CausalGraph::setExposure(
          node = "NSAID initiation choice"
        ) |>
        CausalGraph::setOutcome(
          node = "GI bleed during follow-up"
        )
    },
    error = function(error) {
      stop_with(
        paste0("Failed to construct causal graph: ", conditionMessage(error))
      )
    }
  )

  graph <- tryCatch(
    CausalGraph::setAdjustmentSet(
      causalGraph = graph,
      exposure = "NSAID initiation choice",
      outcome = "GI bleed during follow-up",
      type = "backdoor"
    ),
    error = function(error) {
      stop_with(
        paste0(
          "Failed to record the baseline backdoor adjustment set: ",
          conditionMessage(error)
        )
      )
    }
  )

  osteoarthritis_concepts <- Capr::cs(
    80180L,
    name = "Osteoarthritis"
  )
  study_nsaid_concepts <- Capr::cs(
    Capr::descendants(
      1118084L,
      1124300L,
      1115008L,
      1177480L
    ),
    name = "Study NSAIDs"
  )
  prior_oa_and_washout <- Capr::withAll(
    Capr::atLeast(
      x = 1L,
      query = Capr::conditionOccurrence(
        conceptSet = osteoarthritis_concepts
      ),
      aperture = Capr::duringInterval(
        startWindow = Capr::eventStarts(
          a = -Inf,
          b = -1L
        ),
        ignoreObservationPeriod = TRUE
      )
    ),
    Capr::exactly(
      x = 0L,
      query = Capr::drugExposure(
        conceptSet = study_nsaid_concepts
      ),
      aperture = Capr::duringInterval(
        startWindow = Capr::eventStarts(
          a = -Inf,
          b = -1L
        ),
        endWindow = Capr::eventEnds(
          a = -365L,
          b = Inf
        ),
        ignoreObservationPeriod = TRUE
      )
    )
  )

  .point_event_condition_cohort <- function(concept_id, concept_name) {
    Capr::cohort(
      entry = Capr::entry(
        Capr::conditionOccurrence(
          conceptSet = Capr::cs(
            concept_id,
            name = concept_name
          )
        ),
        primaryCriteriaLimit = "All",
        qualifiedLimit = "All"
      ),
      exit = Capr::exit(
        endStrategy = Capr::fixedExit(
          index = "startDate",
          offsetDays = 0L
        )
      ),
      era = Capr::era(
        eraDays = 0L
      ),
      attrition = Capr::attrition(
        expressionLimit = "All"
      )
    )
  }

  ulcer_cohort <- .point_event_condition_cohort(
    concept_id = 4027663L,
    concept_name = "Simulated peptic ulcer"
  )
  hypertension_cohort <- .point_event_condition_cohort(
    concept_id = 320128L,
    concept_name = "Simulated hypertension"
  )
  cad_cohort <- .point_event_condition_cohort(
    concept_id = 317576L,
    concept_name = "Simulated coronary artery disease"
  )
  gi_bleed_cohort <- .point_event_condition_cohort(
    concept_id = 192671L,
    concept_name = "Simulated gastrointestinal hemorrhage"
  )
  celecoxib_cohort <- Capr::cohort(
    entry = Capr::entry(
      Capr::drugExposure(
        conceptSet = Capr::cs(
          Capr::descendants(
            1118084L
          ),
          name = "Celecoxib"
        )
      ),
      primaryCriteriaLimit = "All",
      additionalCriteria = prior_oa_and_washout,
      qualifiedLimit = "All"
    ),
    exit = Capr::exit(
      endStrategy = Capr::fixedExit(
        index = "startDate",
        offsetDays = 0L
      )
    ),
    era = Capr::era(
      eraDays = 0L
    ),
    attrition = Capr::attrition(
      expressionLimit = "All"
    )
  )
  non_selective_nsaid_cohort <- Capr::cohort(
    entry = Capr::entry(
      Capr::drugExposure(
        conceptSet = Capr::cs(
          Capr::descendants(
            1124300L,
            1115008L,
            1177480L
          ),
          name = "Diclofenac, naproxen and ibuprofen"
        )
      ),
      primaryCriteriaLimit = "All",
      additionalCriteria = prior_oa_and_washout,
      qualifiedLimit = "All"
    ),
    exit = Capr::exit(
      endStrategy = Capr::fixedExit(
        index = "startDate",
        offsetDays = 0L
      )
    ),
    era = Capr::era(
      eraDays = 0L
    ),
    attrition = Capr::attrition(
      expressionLimit = "All"
    )
  )
  ppi_cohort <- Capr::cohort(
    entry = Capr::entry(
      Capr::drugExposure(
        conceptSet = Capr::cs(
          Capr::descendants(
            923645L,
            948078L
          ),
          name = "PPI: omeprazole and pantoprazole"
        )
      ),
      primaryCriteriaLimit = "All",
      qualifiedLimit = "All"
    ),
    exit = Capr::exit(
      endStrategy = Capr::fixedExit(
        index = "startDate",
        offsetDays = 0L
      )
    ),
    era = Capr::era(
      eraDays = 0L
    ),
    attrition = Capr::attrition(
      expressionLimit = "All"
    )
  )

  graph <- tryCatch(
    {
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "Age at initiation",
        type = "demographics",
        definition = "year_of_birth",
        alias = "yearOfBirth"
      )
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "Recorded prior peptic ulcer disease",
        type = "capr",
        definition = ulcer_cohort,
        alias = "ulcerStarts"
      )
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "Recorded prior hypertension",
        type = "capr",
        definition = hypertension_cohort,
        alias = "hypertensionStarts"
      )
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "Recorded prior CAD",
        type = "capr",
        definition = cad_cohort,
        alias = "cadStarts"
      )
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "Recorded prior GI bleeding",
        type = "capr",
        definition = gi_bleed_cohort,
        alias = "giBleedStarts"
      )
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "NSAID initiation choice",
        type = "capr",
        definition = celecoxib_cohort,
        alias = "celecoxibStarts"
      )
      graph <- CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "NSAID initiation choice",
        type = "capr",
        definition = non_selective_nsaid_cohort,
        alias = "nonSelectiveNsaidStarts"
      )
      CausalGraph::bindPhenotype(
        causalGraph = graph,
        node = "Recorded active PPI exposure",
        type = "capr",
        definition = ppi_cohort,
        alias = "ppiStarts"
      )
    },
    error = function(error) {
      stop_with(
        paste0("Failed to bind phenotype definitions: ", conditionMessage(error))
      )
    }
  )

  graph
}

summarise_generated_cohorts <- function(
    con,
    generation_result,
    results_schema,
    cohort_table) {
  if (!inherits(con, "DBIConnection") || !DBI::dbIsValid(con)) {
    stop_with("summarise_generated_cohorts() requires an open connection.")
  }
  results_schema <- validate_sql_identifier(
    value = results_schema,
    arg_name = "results_schema"
  )
  cohort_table <- validate_sql_identifier(
    value = cohort_table,
    arg_name = "cohort_table"
  )
  required_columns <- c(
    "node",
    "cohortId",
    "binding_type",
    "row_count",
    "alias"
  )
  if (!is.data.frame(generation_result) ||
      !all(required_columns %in% names(generation_result))) {
    stop_with(
      paste0(
        "generation_result must be a data.frame with columns: ",
        paste(required_columns, collapse = ", "),
        "."
      )
    )
  }
  if (nrow(generation_result) == 0L) {
    return(
      data.frame(
        cohort_id = integer(0),
        node = character(0),
        alias = character(0),
        binding_type = character(0),
        n_distinct_patients = integer(0),
        n_episodes = integer(0),
        stringsAsFactors = FALSE
      )
    )
  }

  is_whole_number <- function(x, minimum) {
    is.numeric(x) &&
      !anyNA(x) &&
      all(is.finite(x)) &&
      all(x >= minimum) &&
      all(x == floor(x)) &&
      all(x <= .Machine$integer.max)
  }
  if (!is.numeric(generation_result$cohortId) ||
      !is_whole_number(generation_result$cohortId, minimum = 1)) {
    stop_with(
      paste0(
        "generation_result$cohortId must contain finite positive whole ",
        "numbers within integer range."
      )
    )
  }
  cohort_id <- as.integer(generation_result$cohortId)
  if (anyDuplicated(cohort_id) > 0L) {
    stop_with("generation_result contains duplicate cohortId values.")
  }
  if (!is_whole_number(generation_result$row_count, minimum = 0)) {
    stop_with(
      paste0(
        "generation_result$row_count must contain finite nonnegative whole ",
        "numbers within integer range."
      )
    )
  }
  expected_episodes <- as.numeric(generation_result$row_count)

  table_check <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM information_schema.tables
    WHERE lower(table_schema) = lower(?)
      AND lower(table_name) = lower(?)
    ",
    params = list(results_schema, cohort_table)
  )
  if (as.numeric(table_check$n[[1L]]) == 0) {
    stop_with(
      sprintf(
        "Cohort table %s.%s does not exist.",
        results_schema,
        cohort_table
      )
    )
  }

  counts <- DBI::dbGetQuery(
    con,
    sprintf(
      "
      SELECT
        cohort_definition_id,
        COUNT(DISTINCT subject_id) AS n_distinct_patients,
        COUNT(*) AS n_episodes
      FROM %s.%s
      GROUP BY cohort_definition_id
      ORDER BY cohort_definition_id
      ",
      results_schema,
      cohort_table
    )
  )
  if (anyNA(counts$cohort_definition_id)) {
    stop_with(
      "Cohort table contains rows with a NULL cohort_definition_id."
    )
  }
  if (length(counts$cohort_definition_id) > 0L &&
      (!is.numeric(counts$cohort_definition_id) ||
       !is_whole_number(counts$cohort_definition_id, minimum = 1))) {
    stop_with(
      "Cohort table cohort_definition_id values must be finite positive integers in range."
    )
  }
  count_ids <- as.integer(counts$cohort_definition_id)
  unexpected_ids <- setdiff(count_ids, cohort_id)
  if (length(unexpected_ids) > 0L) {
    stop_with(
      sprintf(
        paste0(
          "Cohort table contains unexpected cohort_definition_id ",
          "value(s): %s."
        ),
        paste(unexpected_ids, collapse = ", ")
      )
    )
  }
  if (!is_whole_number(counts$n_distinct_patients, minimum = 0) ||
      !is_whole_number(counts$n_episodes, minimum = 0)) {
    stop_with(
      "Cohort table counts must be finite nonnegative integers in range."
    )
  }
  matched <- match(cohort_id, count_ids)
  n_distinct_patients <- integer(length(cohort_id))
  n_episodes <- integer(length(cohort_id))
  found <- which(!is.na(matched))
  if (length(found) > 0L) {
    n_distinct_patients[found] <- as.integer(
      counts$n_distinct_patients[matched[found]]
    )
    n_episodes[found] <- as.integer(
      counts$n_episodes[matched[found]]
    )
  }

  mismatched <- which(as.numeric(n_episodes) != expected_episodes)
  if (length(mismatched) > 0L) {
    stop_with(
      sprintf(
        paste0(
          "Episode count mismatch between row_count and cohort table ",
          "for cohort(s): %s."
        ),
        paste(cohort_id[mismatched], collapse = ", ")
      )
    )
  }
  invalid <- which(
    n_distinct_patients < 0L |
      n_distinct_patients > n_episodes
  )
  if (length(invalid) > 0L) {
    stop_with(
      sprintf(
        "Invalid distinct-patient counts for cohort(s): %s.",
        paste(cohort_id[invalid], collapse = ", ")
      )
    )
  }

  diagnostics <- data.frame(
    cohort_id = cohort_id,
    node = as.character(generation_result$node),
    alias = as.character(generation_result$alias),
    binding_type = as.character(generation_result$binding_type),
    n_distinct_patients = n_distinct_patients,
    n_episodes = n_episodes,
    stringsAsFactors = FALSE
  )
  diagnostics <- diagnostics[order(diagnostics$cohort_id), , drop = FALSE]
  rownames(diagnostics) <- NULL
  diagnostics
}

run_causal_graph_generation_review <- function(
    db_path = "simulation-output/gp-50000-20261217/omopsim.duckdb",
    out_csv = NULL,
    cdm_schema = "main",
    results_schema = "results",
    cohort_table = "cg_review_cohort",
    expected_persons = 50000L,
    use_temp_copy = TRUE) {
  check_review_dependencies(
    c(
      "CausalGraph",
      "Capr",
      "DatabaseConnector",
      "CohortGenerator",
      "CirceR",
      "DBI",
      "duckdb",
      "readr"
    )
  )

  if (!is.character(db_path) ||
      length(db_path) != 1L ||
      is.na(db_path) ||
      !nzchar(trimws(db_path))) {
    stop_with("db_path must be a nonempty character scalar path.")
  }
  if (!file.exists(db_path) || dir.exists(db_path)) {
    stop_with(
      sprintf("Database file does not exist: %s.", db_path)
    )
  }
  if (file.access(db_path, mode = 4L) != 0L) {
    stop_with(
      sprintf("Database file is not readable: %s.", db_path)
    )
  }
  normalized_db_path <- normalizePath(db_path, mustWork = TRUE)

  if (is.null(out_csv)) {
    out_csv <- file.path(
      dirname(normalized_db_path),
      "causal_graph_cohort_diagnostics.csv"
    )
  } else if (!is.character(out_csv) ||
             length(out_csv) != 1L ||
             is.na(out_csv) ||
             !nzchar(trimws(out_csv))) {
    stop_with(
      "out_csv must be NULL or a nonempty character scalar path."
    )
  }
  if (dir.exists(out_csv)) {
    stop_with(
      sprintf("out_csv must be a file path, not a directory: %s.", out_csv)
    )
  }

  cdm_schema <- validate_sql_identifier(
    value = cdm_schema,
    arg_name = "cdm_schema"
  )
  results_schema <- validate_sql_identifier(
    value = results_schema,
    arg_name = "results_schema"
  )
  cohort_table <- validate_sql_identifier(
    value = cohort_table,
    arg_name = "cohort_table"
  )

  if (!is.null(expected_persons)) {
    if (!is.numeric(expected_persons) ||
        length(expected_persons) != 1L ||
        is.na(expected_persons) ||
        !is.finite(expected_persons) ||
        expected_persons <= 0 ||
        expected_persons != floor(expected_persons) ||
        expected_persons > .Machine$integer.max) {
      stop_with(
        "expected_persons must be a positive whole number or NULL."
      )
    }
    expected_persons <- as.integer(expected_persons)
  }
  if (!is.logical(use_temp_copy) ||
      length(use_temp_copy) != 1L ||
      is.na(use_temp_copy)) {
    stop_with("use_temp_copy must be a single non-missing logical value.")
  }

  if (isTRUE(use_temp_copy) &&
      file.exists(paste0(normalized_db_path, ".wal"))) {
    stop_with(
      paste0(
        "Found an uncheckpointed write-ahead log next to ",
        normalized_db_path,
        ". Checkpoint the database or close active writers before ",
        "running with use_temp_copy = TRUE."
      )
    )
  }

  validation_con <- tryCatch(
    DBI::dbConnect(
      drv = duckdb::duckdb(shared_home = FALSE),
      dbdir = normalized_db_path,
      read_only = TRUE
    ),
    error = function(error) {
      stop_with(
        paste0(
          "Could not open database ",
          normalized_db_path,
          ": ",
          conditionMessage(error)
        )
      )
    }
  )
  on.exit(
    {
      if (!is.null(validation_con) &&
          DBI::dbIsValid(validation_con)) {
        try(
          DBI::dbDisconnect(validation_con, shutdown = TRUE),
          silent = TRUE
        )
      }
    },
    add = TRUE
  )

  person_table_check <- DBI::dbGetQuery(
    validation_con,
    "
    SELECT COUNT(*) AS n
    FROM information_schema.tables
    WHERE lower(table_schema) = lower(?)
      AND lower(table_name) = lower(?)
    ",
    params = list(cdm_schema, "person")
  )
  if (as.numeric(person_table_check$n[[1L]]) == 0) {
    stop_with(
      sprintf(
        "Required table %s.person does not exist in %s.",
        cdm_schema,
        normalized_db_path
      )
    )
  }
  person_count_row <- DBI::dbGetQuery(
    validation_con,
    sprintf("SELECT COUNT(*) AS n FROM %s.person", cdm_schema)
  )
  person_count <- as.numeric(person_count_row$n[[1L]])
  if (is.na(person_count)) {
    stop_with(sprintf("Could not count rows in %s.person.", cdm_schema))
  }
  if (!is.null(expected_persons) &&
      person_count != as.numeric(expected_persons)) {
    stop_with(
      sprintf(
        "Expected %d person(s) in %s.person, found %s.",
        expected_persons,
        cdm_schema,
        format(person_count, scientific = FALSE, trim = TRUE)
      )
    )
  }
  DBI::dbDisconnect(validation_con, shutdown = TRUE)
  validation_con <- NULL

  working_db_path <- normalized_db_path
  if (isTRUE(use_temp_copy)) {
    temp_db_path <- tempfile(
      pattern = "cg-review-",
      fileext = ".duckdb"
    )
    on.exit(
      unlink(
        c(temp_db_path, paste0(temp_db_path, ".wal")),
        force = TRUE
      ),
      add = TRUE
    )
    copied <- tryCatch(
      file.copy(
        from = normalized_db_path,
        to = temp_db_path,
        overwrite = FALSE,
        copy.mode = TRUE,
        copy.date = TRUE
      ),
      error = function(error) {
        stop_with(
          paste0(
            "Failed to copy database ",
            normalized_db_path,
            " to temporary path ",
            temp_db_path,
            ": ",
            conditionMessage(error)
          )
        )
      },
      warning = function(warning) {
        stop_with(
          paste0(
            "Failed to copy database ",
            normalized_db_path,
            " to temporary path ",
            temp_db_path,
            ": ",
            conditionMessage(warning)
          )
        )
      }
    )
    if (!isTRUE(copied) || !file.exists(temp_db_path)) {
      stop_with(
        paste0(
          "Failed to copy database ",
          normalized_db_path,
          " to temporary path ",
          temp_db_path,
          "."
        )
      )
    }
    working_db_path <- temp_db_path
  }

  graph <- build_review_causal_graph()
  connection_details <- DatabaseConnector::createConnectionDetails(
    dbms = "duckdb",
    server = working_db_path
  )
  generation_result <- CausalGraph::executeCausalGraphPhenotypes(
    causalGraph = graph,
    connectionDetails = connection_details,
    cdmSchema = cdm_schema,
    resultsSchema = results_schema,
    cohortTable = cohort_table,
    allowIncomplete = FALSE,
    nodeScope = "allBound",
    generateAllBindings = TRUE,
    allowPartialPhenotypes = TRUE
  )
  phenotype_diagnostics <- attr(
    generation_result,
    "phenotypeDiagnostics"
  )

  summary_con <- tryCatch(
    DBI::dbConnect(
      drv = duckdb::duckdb(shared_home = FALSE),
      dbdir = working_db_path,
      read_only = TRUE
    ),
    error = function(error) {
      stop_with(
        paste0(
          "Could not open working database ",
          working_db_path,
          ": ",
          conditionMessage(error)
        )
      )
    }
  )
  on.exit(
    {
      if (!is.null(summary_con) &&
          DBI::dbIsValid(summary_con)) {
        try(
          DBI::dbDisconnect(summary_con, shutdown = TRUE),
          silent = TRUE
        )
      }
    },
    add = TRUE
  )
  diagnostics <- summarise_generated_cohorts(
    con = summary_con,
    generation_result = generation_result,
    results_schema = results_schema,
    cohort_table = cohort_table
  )
  DBI::dbDisconnect(summary_con, shutdown = TRUE)
  summary_con <- NULL

  out_dir <- dirname(out_csv)
  if (!dir.exists(out_dir)) {
    created <- dir.create(
      path = out_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
    if (!isTRUE(created) && !dir.exists(out_dir)) {
      stop_with(
        sprintf("Could not create output directory: %s.", out_dir)
      )
    }
  }
  written <- tryCatch(
    {
      readr::write_csv(
        x = diagnostics,
        file = out_csv,
        na = ""
      )
      TRUE
    },
    error = function(error) {
      stop_with(
        paste0(
          "Could not write diagnostics CSV ",
          out_csv,
          ": ",
          conditionMessage(error)
        )
      )
    }
  )
  if (!isTRUE(written) || !file.exists(out_csv)) {
    stop_with(sprintf("Diagnostics CSV was not written: %s.", out_csv))
  }
  normalized_out_csv <- normalizePath(out_csv, mustWork = TRUE)

  cat("CausalGraph cohort generation review\n")
  cat("Database: ", normalized_db_path, "\n", sep = "")
  if (isTRUE(use_temp_copy)) {
    cat("Temporary working copy: ", working_db_path, "\n", sep = "")
  }
  cat(
    "Person count in ",
    cdm_schema,
    ".person: ",
    format(person_count, scientific = FALSE, trim = TRUE),
    "\n",
    sep = ""
  )
  cat("Cohort diagnostics:\n")
  print(diagnostics, row.names = FALSE)
  cat("Phenotype diagnostics:\n")
  if (is.null(phenotype_diagnostics)) {
    cat("  unavailable\n")
  } else {
    cat(
      "  Partial generation: ",
      if (isTRUE(phenotype_diagnostics$partial)) "yes" else "no",
      "\n",
      sep = ""
    )
    cat("  Skipped bindings:\n")
    skipped_bindings <- phenotype_diagnostics$skippedBindings
    if (is.data.frame(skipped_bindings) &&
        nrow(skipped_bindings) > 0L) {
      print(skipped_bindings, row.names = FALSE)
    } else {
      cat("    none\n")
    }
    cat("  Missing required nodes:\n")
    missing_required <- phenotype_diagnostics$missingRequired
    if (is.data.frame(missing_required) &&
        nrow(missing_required) > 0L) {
      print(missing_required, row.names = FALSE)
    } else {
      cat("    none\n")
    }
  }
  cat("Output CSV: ", normalized_out_csv, "\n", sep = "")

  invisible(
    list(
      diagnostics = diagnostics,
      generation_result = generation_result,
      phenotype_diagnostics = phenotype_diagnostics,
      db_path = normalized_db_path,
      out_csv = normalized_out_csv
    )
  )
}

if (sys.nframe() == 0L) {
  review_args <- parse_review_args(
    commandArgs(trailingOnly = TRUE)
  )
  run_causal_graph_generation_review(
    db_path = review_args$db_path,
    out_csv = review_args$out_csv
  )
}
