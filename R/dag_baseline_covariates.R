# Resolve DAG baseline covariates, stage the ulcer phenotype in a private
# DuckDB copy, and hand extraction settings to a synchronous callback.
#
# Sourcing this file has no execution side effects.

.dag_abort <- function(format, ...) {
  stop(sprintf(format, ...), call. = FALSE)
}

resolve_dag_baseline_covariates <- function(graph) {
  exposure_node <- "NSAID initiation choice"
  outcome_node <- "GI bleed within 365 days"
  age_node <- "Age at initiation"
  ulcer_node <- "Recorded prior peptic ulcer disease"
  study_pair <- paste0("'", exposure_node, "' -> '", outcome_node, "'")
  pair_key <- paste0(exposure_node, "__", outcome_node)
  supported_nodes <- c(age_node, ulcer_node)

  if (!inherits(graph, "CausalGraph")) {
    .dag_abort("graph must be a CausalGraph object for study pair %s.", study_pair)
  }
  roles <- graph$roles()
  exposures <- roles$node[roles$role == "exposure"]
  outcomes <- roles$node[roles$role == "outcome"]
  if (!identical(exposures, exposure_node) || !identical(outcomes, outcome_node)) {
    .dag_abort(
      "Graph must have study pair %s with exposure '%s' and outcome '%s'.",
      study_pair, exposure_node, outcome_node
    )
  }

  saved_set <- graph$adjustmentSets()[[pair_key]]
  if (is.null(saved_set)) {
    .dag_abort("Saved adjustment set for study pair %s is missing.", study_pair)
  }
  if (!identical(saved_set$index, 3L)) {
    .dag_abort(
      "Saved adjustment set for study pair %s must be the stored backdoor strategy index 3.",
      study_pair
    )
  }
  saved_nodes <- saved_set$nodes
  if (!is.character(saved_nodes) || length(saved_nodes) != 2L || anyNA(saved_nodes) ||
      anyDuplicated(saved_nodes) > 0L || !setequal(saved_nodes, supported_nodes)) {
    .dag_abort(
      "Saved adjustment set for study pair %s must contain exactly the two supported nodes (%s).",
      study_pair, paste(supported_nodes, collapse = ", ")
    )
  }

  bindings <- graph$bindings()
  get_active_binding <- function(node, expected_type) {
    node_binding <- bindings[[node]]
    if (is.null(node_binding) || !is.list(node_binding)) {
      .dag_abort("Binding for node '%s' is missing (active alias '<missing>').", node)
    }
    alias <- node_binding$active
    if (!is.character(alias) || length(alias) != 1L || is.na(alias) ||
        !nzchar(trimws(alias))) {
      .dag_abort("Binding for node '%s' has a missing or invalid active alias.", node)
    }
    alternatives <- node_binding$alternatives
    if (!is.list(alternatives) || !alias %in% names(alternatives) ||
        !is.list(alternatives[[alias]])) {
      .dag_abort(
        "Binding alternative for node '%s' and active alias '%s' is missing or invalid.",
        node, alias
      )
    }
    alternative <- alternatives[[alias]]
    if (!identical(alternative$type, expected_type)) {
      found_type <- if (is.null(alternative$type)) "<missing>" else
        paste(alternative$type, collapse = ", ")
      .dag_abort(
        "Unsupported binding for node '%s' and active alias '%s': expected type '%s', found '%s'.",
        node, alias, expected_type, found_type
      )
    }
    list(alias = alias, alternative = alternative)
  }

  age_binding <- get_active_binding(age_node, "demographics")
  age_alias <- age_binding$alias
  if (!identical(age_binding$alternative$column, "year_of_birth")) {
    .dag_abort(
      "Unsupported demographics binding for node '%s' and active alias '%s': expected column 'year_of_birth'.",
      age_node, age_alias
    )
  }

  ulcer_binding <- get_active_binding(ulcer_node, "capr")
  ulcer_alias <- ulcer_binding$alias
  ulcer_alternative <- ulcer_binding$alternative
  ulcer_json <- ulcer_alternative$json
  if (!is.character(ulcer_json) || length(ulcer_json) != 1L || is.na(ulcer_json) ||
      !nzchar(trimws(ulcer_json))) {
    .dag_abort(
      "Binding for node '%s' and active alias '%s' must contain nonempty embedded Circe JSON.",
      ulcer_node, ulcer_alias
    )
  }
  recorded_sha <- ulcer_alternative$sha256
  if (!is.character(recorded_sha) || length(recorded_sha) != 1L || is.na(recorded_sha) ||
      !nzchar(recorded_sha)) {
    .dag_abort(
      "Binding for node '%s' and active alias '%s' has a missing or invalid SHA-256 for its JSON.",
      ulcer_node, ulcer_alias
    )
  }
  computed_sha <- paste0(openssl::sha256(charToRaw(enc2utf8(ulcer_json))))
  if (!identical(recorded_sha, computed_sha)) {
    .dag_abort(
      "Binding for node '%s' and active alias '%s' has a JSON SHA-256 mismatch: recorded %s, computed %s.",
      ulcer_node, ulcer_alias, recorded_sha, computed_sha
    )
  }
  parsed_json <- tryCatch(
    jsonlite::fromJSON(ulcer_json, simplifyVector = FALSE),
    error = function(error) error
  )
  if (inherits(parsed_json, "error") || !is.list(parsed_json) ||
      is.null(names(parsed_json))) {
    detail <- if (inherits(parsed_json, "error")) conditionMessage(parsed_json) else
      "expected a JSON object."
    .dag_abort(
      "Binding for node '%s' and active alias '%s' contains malformed embedded Circe JSON: %s",
      ulcer_node, ulcer_alias, detail
    )
  }

  covariate_map <- data.frame(
    node = c(age_node, ulcer_node),
    alias = c(age_alias, ulcer_alias),
    binding_type = c("demographics", "capr"),
    source_column = c("year_of_birth", NA_character_),
    binding_sha256 = c(NA_character_, recorded_sha),
    analysis_id = c(2L, 990L),
    covariate_id = c(1002L, 1990L),
    source_cohort_id = c(NA_integer_, 1L),
    start_day = c(NA_integer_, -365L),
    end_day = c(NA_integer_, -1L),
    value_type = c("continuous", "binary"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  list(covariate_map = covariate_map, ulcer_json = ulcer_json)
}

.validate_dag_baseline_inputs <- function(connection) {
  found_tables <- DBI::dbGetQuery(connection, "
    SELECT lower(table_schema) || '.' || lower(table_name) AS table_name
    FROM information_schema.tables
    WHERE (lower(table_schema) = 'results' AND lower(table_name) = 'cohort')
       OR (lower(table_schema) = 'main' AND lower(table_name) = 'person')
  ")$table_name
  missing_tables <- setdiff(c("results.cohort", "main.person"), found_tables)
  if (length(missing_tables) > 0L) {
    .dag_abort(
      "Required input table(s) are missing (do not exist): %s.",
      paste(missing_tables, collapse = ", ")
    )
  }

  columns <- DBI::dbGetQuery(connection, "
    SELECT lower(table_schema) AS table_schema,
           lower(table_name) AS table_name,
           lower(column_name) AS column_name,
           upper(data_type) AS data_type
    FROM information_schema.columns
    WHERE (lower(table_schema) = 'results' AND lower(table_name) = 'cohort')
       OR (lower(table_schema) = 'main' AND lower(table_name) = 'person')
  ")
  check_columns <- function(schema, table, required) {
    info <- columns[
      columns$table_schema == schema & columns$table_name == table, ,
      drop = FALSE
    ]
    missing <- setdiff(required, info$column_name)
    if (length(missing) > 0L) {
      .dag_abort(
        "Required column(s) missing from %s.%s: %s.",
        schema, table, paste(missing, collapse = ", ")
      )
    }
    info
  }
  cohort_info <- check_columns("results", "cohort", c(
    "cohort_definition_id", "subject_id", "cohort_start_date", "cohort_end_date"
  ))
  person_info <- check_columns(
    "main", "person", c("person_id", "year_of_birth")
  )

  integer_types <- c(
    "TINYINT", "SMALLINT", "INTEGER", "BIGINT", "HUGEINT",
    "UTINYINT", "USMALLINT", "UINTEGER", "UBIGINT", "UHUGEINT"
  )
  check_integer <- function(info, schema, table, column) {
    column_type <- info$data_type[info$column_name == column]
    if (length(column_type) != 1L || !column_type %in% integer_types) {
      .dag_abort(
        "%s.%s %s must have an integer SQL type.",
        schema, table, column
      )
    }
  }
  check_integer(cohort_info, "results", "cohort", "cohort_definition_id")
  check_integer(cohort_info, "results", "cohort", "subject_id")
  check_integer(person_info, "main", "person", "person_id")

  date_types <- cohort_info$data_type[
    cohort_info$column_name %in% c("cohort_start_date", "cohort_end_date")
  ]
  if (length(date_types) != 2L || any(date_types != "DATE")) {
    .dag_abort(
      "results.cohort cohort_start_date and cohort_end_date must be valid DATE values."
    )
  }
  birth_type <- person_info$data_type[person_info$column_name == "year_of_birth"]
  if (length(birth_type) != 1L || !grepl(
    "^(TINYINT|SMALLINT|INTEGER|BIGINT|HUGEINT|UTINYINT|USMALLINT|UINTEGER|UBIGINT|UHUGEINT|DOUBLE|FLOAT|REAL|DECIMAL)",
    birth_type
  )) {
    .dag_abort("main.person year_of_birth must be numeric.")
  }

  row_count <- DBI::dbGetQuery(
    connection, "SELECT COUNT(*) AS n FROM results.cohort"
  )$n[[1L]]
  if (as.numeric(row_count) == 0) {
    .dag_abort("results.cohort contains no prepared study index rows.")
  }

  bad_arm <- DBI::dbGetQuery(connection, "
    SELECT COALESCE(CAST(cohort_definition_id AS VARCHAR), 'NULL') AS value
    FROM results.cohort
    WHERE cohort_definition_id IS NULL OR cohort_definition_id NOT IN (1, 2)
    ORDER BY cohort_definition_id
    LIMIT 1
  ")
  if (nrow(bad_arm) > 0L) {
    .dag_abort(
      "results.cohort contains unsupported cohort_definition_id value %s; only arm IDs 1 and 2 are allowed.",
      bad_arm$value[[1L]]
    )
  }
  has_null_subject <- DBI::dbGetQuery(connection, "
    SELECT 1 FROM results.cohort WHERE subject_id IS NULL LIMIT 1
  ")
  if (nrow(has_null_subject) > 0L) {
    .dag_abort("results.cohort contains missing (NULL) subject_id values.")
  }
  duplicate_subject <- DBI::dbGetQuery(connection, "
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM results.cohort
    GROUP BY subject_id
    HAVING COUNT(*) > 1
    ORDER BY subject_id
    LIMIT 1
  ")
  if (nrow(duplicate_subject) > 0L) {
    .dag_abort(
      "results.cohort contains duplicate subject_id row(s) across arms: %s; each subject must appear exactly once.",
      duplicate_subject$subject_id[[1L]]
    )
  }
  bad_date <- DBI::dbGetQuery(connection, "
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM results.cohort
    WHERE cohort_start_date IS NULL
       OR cohort_end_date IS NULL
       OR NOT isfinite(cohort_start_date)
       OR NOT isfinite(cohort_end_date)
    ORDER BY subject_id
    LIMIT 1
  ")
  if (nrow(bad_date) > 0L) {
    .dag_abort(
      "results.cohort contains missing or invalid cohort_start_date or cohort_end_date values for subject %s.",
      bad_date$subject_id[[1L]]
    )
  }
  bad_order <- DBI::dbGetQuery(connection, "
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM results.cohort
    WHERE cohort_end_date < cohort_start_date
    ORDER BY subject_id
    LIMIT 1
  ")
  if (nrow(bad_order) > 0L) {
    .dag_abort(
      "results.cohort has cohort_end_date before cohort_start_date for subject %s.",
      bad_order$subject_id[[1L]]
    )
  }

  bad_match <- DBI::dbGetQuery(connection, "
    SELECT CAST(c.subject_id AS VARCHAR) AS subject_id,
           COUNT(p.person_id) AS match_count
    FROM results.cohort c
    LEFT JOIN main.person p ON p.person_id = c.subject_id
    GROUP BY c.subject_id
    HAVING COUNT(p.person_id) <> 1
    ORDER BY c.subject_id
    LIMIT 1
  ")
  if (nrow(bad_match) > 0L) {
    if (as.numeric(bad_match$match_count[[1L]]) == 0) {
      .dag_abort(
        "main.person has no matching row for study subject %s.",
        bad_match$subject_id[[1L]]
      )
    }
    .dag_abort(
      "main.person contains duplicate matching rows for study subject %s.",
      bad_match$subject_id[[1L]]
    )
  }
  bad_birth <- DBI::dbGetQuery(connection, "
    SELECT CAST(c.subject_id AS VARCHAR) AS subject_id
    FROM results.cohort c
    JOIN main.person p ON p.person_id = c.subject_id
    WHERE p.year_of_birth IS NULL
       OR NOT isfinite(p.year_of_birth)
       OR p.year_of_birth != FLOOR(p.year_of_birth)
       OR p.year_of_birth <= 0
    ORDER BY c.subject_id
    LIMIT 1
  ")
  if (nrow(bad_birth) > 0L) {
    .dag_abort(
      "main.person has a missing or invalid year_of_birth for study subject %s.",
      bad_birth$subject_id[[1L]]
    )
  }
  bad_age <- DBI::dbGetQuery(connection, "
    SELECT CAST(c.subject_id AS VARCHAR) AS subject_id
    FROM results.cohort c
    JOIN main.person p ON p.person_id = c.subject_id
    WHERE EXTRACT(YEAR FROM c.cohort_start_date) - p.year_of_birth <= 0
    ORDER BY c.subject_id
    LIMIT 1
  ")
  if (nrow(bad_age) > 0L) {
    .dag_abort(
      "Study subject %s has a non-positive index-year age (calendar year at index minus year_of_birth).",
      bad_age$subject_id[[1L]]
    )
  }
  invisible(NULL)
}

materialize_dag_ulcer_events <- function(connection, ulcer_json, ulcer_spec) {
  if (!is.data.frame(ulcer_spec) || nrow(ulcer_spec) != 1L ||
      !all(c("node", "alias") %in% names(ulcer_spec))) {
    .dag_abort("ulcer_spec must be the one-row Capr slice of covariate_map with columns node and alias.")
  }
  ulcer_node <- ulcer_spec$node[[1L]]
  ulcer_alias <- ulcer_spec$alias[[1L]]
  if (!is.character(ulcer_node) || length(ulcer_node) != 1L ||
      !nzchar(trimws(ulcer_node)) || !is.character(ulcer_alias) ||
      length(ulcer_alias) != 1L || !nzchar(trimws(ulcer_alias))) {
    .dag_abort("ulcer_spec node and alias must be nonempty character scalars.")
  }
  if (!is.character(ulcer_json) || length(ulcer_json) != 1L ||
      is.na(ulcer_json) || !nzchar(trimws(ulcer_json))) {
    .dag_abort(
      "Cannot materialize phenotype '%s' (active alias '%s'): ulcer_json must be a nonempty character scalar.",
      ulcer_node, ulcer_alias
    )
  }
  connection_valid <- tryCatch(
    isTRUE(DBI::dbIsValid(connection)),
    error = function(error) FALSE
  )
  if (!connection_valid) {
    .dag_abort(
      "Cannot materialize phenotype '%s' (active alias '%s'): connection is not open.",
      ulcer_node, ulcer_alias
    )
  }

  compiled_query <- tryCatch(
    {
      expression <- CirceR::cohortExpressionFromJson(expressionJson = ulcer_json)
      CirceR::buildCohortQuery(
        expression = expression,
        options = CirceR::createGenerateOptions(generateStats = FALSE)
      )
    },
    error = function(error) error
  )
  if (inherits(compiled_query, "error")) {
    .dag_abort(
      "Failed to compile Circe JSON for phenotype '%s' (active alias '%s'): %s",
      ulcer_node, ulcer_alias, conditionMessage(compiled_query)
    )
  }
  if (!is.character(compiled_query) || length(compiled_query) < 1L ||
      anyNA(compiled_query) || !nzchar(trimws(paste(compiled_query, collapse = "\n")))) {
    .dag_abort(
      "Failed to compile Circe JSON for phenotype '%s' (active alias '%s'): no SQL query returned.",
      ulcer_node, ulcer_alias
    )
  }
  compiled_sql <- paste(compiled_query, collapse = "\n")

  cohort_definition_set <- data.frame(
    cohortId = 1,
    cohortName = ulcer_alias,
    sql = compiled_sql,
    json = ulcer_json,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  cohort_table_names <- CohortGenerator::getCohortTableNames(
    cohortTable = "dag_ulcer_events"
  )
  expected_tables <- unique(
    as.character(unlist(cohort_table_names, use.names = FALSE))
  )
  expected_tables <- expected_tables[!is.na(expected_tables) & nzchar(expected_tables)]
  existing_tables <- DBI::dbGetQuery(connection, "
    SELECT table_name
    FROM information_schema.tables
    WHERE lower(table_schema) = 'results'
  ")$table_name
  collisions <- unique(
    expected_tables[tolower(expected_tables) %in% tolower(existing_tables)]
  )
  if (length(collisions) > 0L) {
    .dag_abort(
      "Cannot generate phenotype '%s' (active alias '%s'): table collision in schema 'results'; table(s) already exist: %s.",
      ulcer_node, ulcer_alias, paste(collisions, collapse = ", ")
    )
  }

  generation_result <- tryCatch(
    {
      CohortGenerator::createCohortTables(
        connection = connection,
        cohortDatabaseSchema = "results",
        cohortTableNames = cohort_table_names
      )
      CohortGenerator::generateCohortSet(
        connection = connection,
        cdmDatabaseSchema = "main",
        cohortDatabaseSchema = "results",
        cohortTableNames = cohort_table_names,
        cohortDefinitionSet = cohort_definition_set,
        stopOnError = TRUE
      )
    },
    error = function(error) error
  )
  if (inherits(generation_result, "error")) {
    .dag_abort(
      "Failed to generate phenotype '%s' (active alias '%s') in schema 'results': %s",
      ulcer_node, ulcer_alias, conditionMessage(generation_result)
    )
  }
  status_ok <- is.data.frame(generation_result) &&
    all(c("cohortId", "generationStatus") %in% names(generation_result)) &&
    nrow(generation_result) == 1L &&
    identical(as.character(generation_result$cohortId[[1L]]), "1") &&
    identical(as.character(generation_result$generationStatus[[1L]]), "COMPLETE")
  if (!status_ok) {
    found_statuses <- if (is.data.frame(generation_result) &&
        "generationStatus" %in% names(generation_result)) {
      paste(as.character(generation_result$generationStatus), collapse = ", ")
    } else {
      "<missing>"
    }
    .dag_abort(
      "Cohort generation for phenotype '%s' (active alias '%s') did not complete: expected one status row for cohortId 1 with generationStatus 'COMPLETE'; found %s.",
      ulcer_node, ulcer_alias, found_statuses
    )
  }

  bad_cohort <- DBI::dbGetQuery(connection, "
    SELECT COALESCE(CAST(cohort_definition_id AS VARCHAR), 'NULL') AS value
    FROM results.dag_ulcer_events
    WHERE cohort_definition_id IS NULL OR cohort_definition_id <> 1
    LIMIT 1
  ")
  if (nrow(bad_cohort) > 0L) {
    .dag_abort(
      "Phenotype '%s' (active alias '%s') produced unexpected cohort_definition_id value %s in results.dag_ulcer_events; expected only cohort ID 1.",
      ulcer_node, ulcer_alias, bad_cohort$value[[1L]]
    )
  }
  bad_row <- DBI::dbGetQuery(connection, "
    SELECT 1 AS bad
    FROM results.dag_ulcer_events
    WHERE subject_id IS NULL
       OR cohort_start_date IS NULL
       OR cohort_end_date IS NULL
       OR NOT isfinite(cohort_start_date)
       OR NOT isfinite(cohort_end_date)
    LIMIT 1
  ")
  if (nrow(bad_row) > 0L) {
    .dag_abort(
      "Phenotype '%s' (active alias '%s') produced rows with NULL or invalid subject_id, cohort_start_date, or cohort_end_date in results.dag_ulcer_events.",
      ulcer_node, ulcer_alias
    )
  }
  non_point <- DBI::dbGetQuery(connection, "
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM results.dag_ulcer_events
    WHERE cohort_start_date <> cohort_end_date
    ORDER BY subject_id
    LIMIT 1
  ")
  if (nrow(non_point) > 0L) {
    .dag_abort(
      "Phenotype '%s' (active alias '%s') violates the point-event contract in results.dag_ulcer_events: cohort_start_date differs from cohort_end_date for subject %s.",
      ulcer_node, ulcer_alias, non_point$subject_id[[1L]]
    )
  }
  invisible(NULL)
}

with_dag_baseline_covariates <- function(graph, db_path, run) {
  resolved <- resolve_dag_baseline_covariates(graph = graph)
  if (!is.function(run)) {
    .dag_abort("run must be a function accepting the baseline list.")
  }
  if (!is.character(db_path) || length(db_path) != 1L || is.na(db_path) ||
      !nzchar(trimws(db_path))) {
    .dag_abort("db_path must be a nonempty character scalar path.")
  }
  if (!file.exists(db_path)) {
    .dag_abort("Database file does not exist: %s.", db_path)
  }
  if (!isTRUE(fs::is_file(db_path, follow = TRUE))) {
    .dag_abort("Database path is not a readable regular file: %s.", db_path)
  }
  if (file.access(db_path, mode = 4L) != 0L) {
    .dag_abort("Database file is not readable: %s.", db_path)
  }
  normalized_db_path <- normalizePath(db_path, mustWork = TRUE)
  wal_paths <- unique(c(paste0(normalized_db_path, ".wal"), paste0(db_path, ".wal")))
  if (any(file.exists(wal_paths))) {
    .dag_abort(
      "Found an uncheckpointed write-ahead log (.wal) next to database %s; checkpoint or close active writers before copying.",
      normalized_db_path
    )
  }

  scratch_dir <- tempfile(pattern = "dag-baseline-covariates-")
  if (!dir.create(
    scratch_dir,
    recursive = TRUE,
    showWarnings = FALSE,
    mode = "0700"
  )) {
    .dag_abort("Could not create a private temporary directory for the DuckDB copy.")
  }
  on.exit(unlink(scratch_dir, recursive = TRUE, force = TRUE), add = TRUE)
  working_db_path <- file.path(scratch_dir, "dag_baseline_covariates.duckdb")
  copied <- tryCatch(
    suppressWarnings(file.copy(
      from = normalized_db_path,
      to = working_db_path,
      overwrite = FALSE,
      copy.mode = FALSE,
      copy.date = TRUE
    )),
    error = function(error) FALSE
  )
  if (!isTRUE(copied) || !file.exists(working_db_path)) {
    .dag_abort(
      "Failed to copy database %s to a private working copy.",
      normalized_db_path
    )
  }
  if (file.access(working_db_path, mode = 2L) != 0L) {
    .dag_abort("Private DuckDB copy is not writable: %s.", working_db_path)
  }

  ulcer_spec <- resolved$covariate_map[
    resolved$covariate_map$binding_type == "capr", ,
    drop = FALSE
  ]
  if (nrow(ulcer_spec) != 1L) {
    .dag_abort("Resolved covariate map must contain exactly one Capr phenotype.")
  }
  connection_details <- DatabaseConnector::createConnectionDetails(
    dbms = "duckdb",
    server = working_db_path
  )

  stage_database <- function() {
    old_options <- options(errorReportFileLocation = scratch_dir)
    on.exit(options(old_options), add = TRUE)
    connection <- tryCatch(
      DatabaseConnector::connect(connectionDetails = connection_details),
      error = function(error) {
        .dag_abort(
          "Could not connect to private DuckDB copy of database %s: %s",
          normalized_db_path, conditionMessage(error)
        )
      }
    )
    on.exit(
      DatabaseConnector::disconnect(connection = connection),
      add = TRUE,
      after = FALSE
    )
    .validate_dag_baseline_inputs(connection = connection)
    materialize_dag_ulcer_events(
      connection = connection,
      ulcer_json = resolved$ulcer_json,
      ulcer_spec = ulcer_spec
    )
    invisible(NULL)
  }
  stage_database()

  age_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsAge = TRUE
  )
  prior_ulcer_settings <- FeatureExtraction::createCohortBasedCovariateSettings(
    analysisId = ulcer_spec$analysis_id[[1L]],
    covariateCohortDatabaseSchema = "results",
    covariateCohortTable = "dag_ulcer_events",
    covariateCohorts = data.frame(
      cohortId = ulcer_spec$source_cohort_id[[1L]],
      cohortName = ulcer_spec$alias[[1L]],
      stringsAsFactors = FALSE
    ),
    valueType = ulcer_spec$value_type[[1L]],
    startDay = ulcer_spec$start_day[[1L]],
    endDay = ulcer_spec$end_day[[1L]]
  )
  baseline <- list(
    connection_details = connection_details,
    covariate_settings = list(
      age = age_settings,
      prior_ulcer = prior_ulcer_settings
    ),
    covariate_map = resolved$covariate_map
  )

  run(baseline)
}
