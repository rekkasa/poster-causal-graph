# Resolve DAG baseline covariates, stage the four recorded condition
# phenotypes in a private DuckDB copy, and hand extraction settings to a
# synchronous callback.
#
# Sourcing this file has no execution side effects.

.dag_abort <- function(format, ...) {
  stop(sprintf(format, ...), call. = FALSE)
}

resolve_dag_baseline_covariates <- function(graph) {
  exposure_node <- "NSAID initiation choice"
  outcome_node <- "GI bleed during follow-up"
  age_node <- "Age at initiation"
  capr_nodes <- c(
    "Recorded prior peptic ulcer disease",
    "Recorded prior hypertension",
    "Recorded prior CAD",
    "Recorded prior GI bleeding"
  )
  study_pair <- paste0("'", exposure_node, "' -> '", outcome_node, "'")
  pair_key <- paste0(exposure_node, "__", outcome_node)
  supported_nodes <- c(age_node, capr_nodes)
  baseline_analysis_id <- 990L
  baseline_start_day <- -99999L
  baseline_end_day <- -1L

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
  if (!is.character(saved_nodes) || length(saved_nodes) != length(supported_nodes) ||
      anyNA(saved_nodes) || anyDuplicated(saved_nodes) > 0L ||
      !setequal(saved_nodes, supported_nodes)) {
    .dag_abort(
      "Saved adjustment set for study pair %s must contain exactly the five supported baseline nodes (%s).",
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

  capr_aliases <- character(length(capr_nodes))
  capr_jsons <- character(length(capr_nodes))
  capr_sha256 <- character(length(capr_nodes))
  for (i in seq_along(capr_nodes)) {
    node <- capr_nodes[[i]]
    node_binding <- get_active_binding(node, "capr")
    alias <- node_binding$alias
    alternative <- node_binding$alternative
    json <- alternative$json
    if (!is.character(json) || length(json) != 1L || is.na(json) ||
        !nzchar(trimws(json))) {
      .dag_abort(
        "Binding for node '%s' and active alias '%s' must contain nonempty embedded Circe JSON.",
        node, alias
      )
    }
    recorded_sha <- alternative$sha256
    if (!is.character(recorded_sha) || length(recorded_sha) != 1L ||
        is.na(recorded_sha) || !nzchar(trimws(recorded_sha))) {
      .dag_abort(
        "Binding for node '%s' and active alias '%s' has a missing or invalid SHA-256 for its JSON.",
        node, alias
      )
    }
    computed_sha <- paste0(openssl::sha256(charToRaw(enc2utf8(json))))
    if (!identical(recorded_sha, computed_sha)) {
      .dag_abort(
        "Binding for node '%s' and active alias '%s' has a JSON SHA-256 mismatch: recorded %s, computed %s.",
        node, alias, recorded_sha, computed_sha
      )
    }
    parsed_json <- tryCatch(
      jsonlite::fromJSON(json, simplifyVector = FALSE),
      error = function(error) error
    )
    if (inherits(parsed_json, "error") || !is.list(parsed_json) ||
        is.null(names(parsed_json))) {
      detail <- if (inherits(parsed_json, "error")) conditionMessage(parsed_json) else
        "expected a JSON object."
      .dag_abort(
        "Binding for node '%s' and active alias '%s' contains malformed embedded Circe JSON: %s",
        node, alias, detail
      )
    }
    capr_aliases[[i]] <- alias
    capr_jsons[[i]] <- json
    capr_sha256[[i]] <- recorded_sha
  }

  if (anyDuplicated(capr_aliases) > 0L) {
    duplicate_alias <- capr_aliases[[anyDuplicated(capr_aliases)]]
    conflicting_nodes <- capr_nodes[capr_aliases == duplicate_alias]
    .dag_abort(
      "Duplicate active alias '%s' across Capr baseline nodes (%s); active aliases must be unique.",
      duplicate_alias, paste(conflicting_nodes, collapse = ", ")
    )
  }

  covariate_map <- data.frame(
    node = c(age_node, capr_nodes),
    alias = c(age_alias, capr_aliases),
    binding_type = c("demographics", rep("capr", length(capr_nodes))),
    source_column = c("year_of_birth", rep(NA_character_, length(capr_nodes))),
    binding_sha256 = c(NA_character_, capr_sha256),
    analysis_id = c(2L, rep(baseline_analysis_id, length(capr_nodes))),
    covariate_id = c(1002L, as.integer(seq_along(capr_nodes) * 1000L + baseline_analysis_id)),
    source_cohort_id = c(NA_integer_, seq_along(capr_nodes)),
    start_day = c(NA_integer_, rep(baseline_start_day, length(capr_nodes))),
    end_day = c(NA_integer_, rep(baseline_end_day, length(capr_nodes))),
    value_type = c("continuous", rep("binary", length(capr_nodes))),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  capr_bindings <- data.frame(
    source_cohort_id = seq_along(capr_nodes),
    node = capr_nodes,
    alias = capr_aliases,
    json = capr_jsons,
    sha256 = capr_sha256,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  list(covariate_map = covariate_map, capr_bindings = capr_bindings)
}

.validate_dag_cohort_table <- function(cohort_table) {
  allowed_tables <- c("cohort", "cohort_on_treatment")
  if (!is.character(cohort_table) || length(cohort_table) != 1L ||
      is.na(cohort_table) || !(cohort_table %in% allowed_tables)) {
    found <- if (is.character(cohort_table) && length(cohort_table) == 1L &&
        !is.na(cohort_table)) {
      sprintf("'%s'", cohort_table)
    } else {
      "<invalid>"
    }
    .dag_abort(
      "Invalid cohort_table %s: cohort_table must be exactly one of 'cohort' or 'cohort_on_treatment'.",
      found
    )
  }
  cohort_table
}

.validate_dag_baseline_inputs <- function(connection, cohort_table = "cohort") {
  cohort_table <- .validate_dag_cohort_table(cohort_table)
  cohort_table_ref <- paste0("results.", cohort_table)

  found_tables <- DBI::dbGetQuery(connection, sprintf("
    SELECT lower(table_schema) || '.' || lower(table_name) AS table_name
    FROM information_schema.tables
    WHERE (lower(table_schema) = 'results' AND lower(table_name) = '%s')
       OR (lower(table_schema) = 'main' AND lower(table_name) = 'person')
  ", cohort_table))$table_name
  expected_tables <- c(cohort_table_ref, "main.person")
  missing_tables <- setdiff(expected_tables, found_tables)
  if (length(missing_tables) > 0L) {
    .dag_abort(
      "Required input table(s) are missing (do not exist): %s.",
      paste(missing_tables, collapse = ", ")
    )
  }

  columns <- DBI::dbGetQuery(connection, sprintf("
    SELECT lower(table_schema) AS table_schema,
           lower(table_name) AS table_name,
           lower(column_name) AS column_name,
           upper(data_type) AS data_type
    FROM information_schema.columns
    WHERE (lower(table_schema) = 'results' AND lower(table_name) = '%s')
       OR (lower(table_schema) = 'main' AND lower(table_name) = 'person')
  ", cohort_table))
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
  cohort_info <- check_columns("results", cohort_table, c(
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
  check_integer(cohort_info, "results", cohort_table, "cohort_definition_id")
  check_integer(cohort_info, "results", cohort_table, "subject_id")
  check_integer(person_info, "main", "person", "person_id")

  date_types <- cohort_info$data_type[
    cohort_info$column_name %in% c("cohort_start_date", "cohort_end_date")
  ]
  if (length(date_types) != 2L || any(date_types != "DATE")) {
    .dag_abort(
      "%s cohort_start_date and cohort_end_date must be valid DATE values.",
      cohort_table_ref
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
    connection, sprintf("SELECT COUNT(*) AS n FROM %s", cohort_table_ref)
  )$n[[1L]]
  if (as.numeric(row_count) == 0) {
    .dag_abort("%s contains no prepared study index rows.", cohort_table_ref)
  }

  bad_arm <- DBI::dbGetQuery(connection, sprintf("
    SELECT COALESCE(CAST(cohort_definition_id AS VARCHAR), 'NULL') AS value
    FROM %s
    WHERE cohort_definition_id IS NULL OR cohort_definition_id NOT IN (1, 2)
    ORDER BY cohort_definition_id
    LIMIT 1
  ", cohort_table_ref))
  if (nrow(bad_arm) > 0L) {
    .dag_abort(
      "%s contains unsupported cohort_definition_id value %s; only arm IDs 1 and 2 are allowed.",
      cohort_table_ref, bad_arm$value[[1L]]
    )
  }
  has_null_subject <- DBI::dbGetQuery(connection, sprintf("
    SELECT 1 FROM %s WHERE subject_id IS NULL LIMIT 1
  ", cohort_table_ref))
  if (nrow(has_null_subject) > 0L) {
    .dag_abort("%s contains missing (NULL) subject_id values.", cohort_table_ref)
  }
  duplicate_subject <- DBI::dbGetQuery(connection, sprintf("
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM %s
    GROUP BY subject_id
    HAVING COUNT(*) > 1
    ORDER BY subject_id
    LIMIT 1
  ", cohort_table_ref))
  if (nrow(duplicate_subject) > 0L) {
    .dag_abort(
      "%s contains duplicate subject_id row(s) across arms: %s; each subject must appear exactly once.",
      cohort_table_ref, duplicate_subject$subject_id[[1L]]
    )
  }
  bad_date <- DBI::dbGetQuery(connection, sprintf("
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM %s
    WHERE cohort_start_date IS NULL
       OR cohort_end_date IS NULL
       OR NOT isfinite(cohort_start_date)
       OR NOT isfinite(cohort_end_date)
    ORDER BY subject_id
    LIMIT 1
  ", cohort_table_ref))
  if (nrow(bad_date) > 0L) {
    .dag_abort(
      "%s contains missing or invalid cohort_start_date or cohort_end_date values for subject %s.",
      cohort_table_ref, bad_date$subject_id[[1L]]
    )
  }
  bad_order <- DBI::dbGetQuery(connection, sprintf("
    SELECT CAST(subject_id AS VARCHAR) AS subject_id
    FROM %s
    WHERE cohort_end_date < cohort_start_date
    ORDER BY subject_id
    LIMIT 1
  ", cohort_table_ref))
  if (nrow(bad_order) > 0L) {
    .dag_abort(
      "%s has cohort_end_date before cohort_start_date for subject %s.",
      cohort_table_ref, bad_order$subject_id[[1L]]
    )
  }

  bad_match <- DBI::dbGetQuery(connection, sprintf("
    SELECT CAST(c.subject_id AS VARCHAR) AS subject_id,
           COUNT(p.person_id) AS match_count
    FROM %s c
    LEFT JOIN main.person p ON p.person_id = c.subject_id
    GROUP BY c.subject_id
    HAVING COUNT(p.person_id) <> 1
    ORDER BY c.subject_id
    LIMIT 1
  ", cohort_table_ref))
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
  bad_birth <- DBI::dbGetQuery(connection, sprintf("
    SELECT CAST(c.subject_id AS VARCHAR) AS subject_id
    FROM %s c
    JOIN main.person p ON p.person_id = c.subject_id
    WHERE p.year_of_birth IS NULL
       OR NOT isfinite(p.year_of_birth)
       OR p.year_of_birth != FLOOR(p.year_of_birth)
       OR p.year_of_birth <= 0
    ORDER BY c.subject_id
    LIMIT 1
  ", cohort_table_ref))
  if (nrow(bad_birth) > 0L) {
    .dag_abort(
      "main.person has a missing or invalid year_of_birth for study subject %s.",
      bad_birth$subject_id[[1L]]
    )
  }
  bad_age <- DBI::dbGetQuery(connection, sprintf("
    SELECT CAST(c.subject_id AS VARCHAR) AS subject_id
    FROM %s c
    JOIN main.person p ON p.person_id = c.subject_id
    WHERE EXTRACT(YEAR FROM c.cohort_start_date) - p.year_of_birth <= 0
    ORDER BY c.subject_id
    LIMIT 1
  ", cohort_table_ref))
  if (nrow(bad_age) > 0L) {
    .dag_abort(
      "Study subject %s has a non-positive index-year age (calendar year at index minus year_of_birth).",
      bad_age$subject_id[[1L]]
    )
  }
  invisible(NULL)
}

materialize_dag_baseline_events <- function(connection, capr_bindings) {
  required_columns <- c("source_cohort_id", "node", "alias", "json", "sha256")
  if (!is.data.frame(capr_bindings)) {
    .dag_abort(
      "capr_bindings must be a nonempty data.frame with columns %s.",
      paste(required_columns, collapse = ", ")
    )
  }
  missing_columns <- setdiff(required_columns, names(capr_bindings))
  if (length(missing_columns) > 0L) {
    .dag_abort(
      "capr_bindings is missing required column(s): %s.",
      paste(missing_columns, collapse = ", ")
    )
  }
  if (nrow(capr_bindings) < 1L) {
    .dag_abort(
      "capr_bindings must be nonempty and contain at least one baseline phenotype row."
    )
  }

  source_cohort_ids <- capr_bindings$source_cohort_id
  if (!is.numeric(source_cohort_ids) || anyNA(source_cohort_ids) ||
      any(!is.finite(source_cohort_ids)) || any(source_cohort_ids <= 0) ||
      any(source_cohort_ids != floor(source_cohort_ids)) ||
      any(source_cohort_ids > .Machine$integer.max)) {
    .dag_abort(
      "capr_bindings source_cohort_id values must be finite positive whole numbers within integer range."
    )
  }
  if (anyDuplicated(source_cohort_ids) > 0L) {
    duplicate_id <- source_cohort_ids[[anyDuplicated(source_cohort_ids)]]
    duplicate_nodes <- capr_bindings$node[source_cohort_ids == duplicate_id]
    .dag_abort(
      "capr_bindings contains duplicate source_cohort_id %d for phenotype(s) %s.",
      as.integer(duplicate_id),
      paste(as.character(duplicate_nodes), collapse = ", ")
    )
  }
  source_cohort_ids <- as.integer(source_cohort_ids)

  for (column in c("node", "alias", "json", "sha256")) {
    values <- capr_bindings[[column]]
    if (!is.character(values)) {
      .dag_abort(
        "capr_bindings column '%s' must contain character values.",
        column
      )
    }
    for (i in seq_len(nrow(capr_bindings))) {
      value <- values[[i]]
      if (is.na(value) || !nzchar(trimws(value))) {
        .dag_abort(
          "capr_bindings column '%s' has a missing, blank, or empty value in row %d.",
          column, i
        )
      }
    }
  }

  capr_aliases <- capr_bindings$alias
  if (anyDuplicated(capr_aliases) > 0L) {
    duplicate_alias <- capr_aliases[[anyDuplicated(capr_aliases)]]
    conflicting_nodes <- capr_bindings$node[capr_aliases == duplicate_alias]
    .dag_abort(
      "capr_bindings contains duplicate alias '%s' for phenotype(s) %s; aliases must be unique.",
      duplicate_alias, paste(conflicting_nodes, collapse = ", ")
    )
  }

  for (i in seq_len(nrow(capr_bindings))) {
    node <- capr_bindings$node[[i]]
    alias <- capr_bindings$alias[[i]]
    cohort_id <- source_cohort_ids[[i]]
    json <- capr_bindings$json[[i]]
    recorded_sha <- capr_bindings$sha256[[i]]
    computed_sha <- paste0(openssl::sha256(charToRaw(enc2utf8(json))))
    if (!identical(recorded_sha, computed_sha)) {
      .dag_abort(
        "capr_bindings has a JSON SHA-256 mismatch for phenotype '%s' (active alias '%s', source_cohort_id %d): recorded %s, computed %s.",
        node, alias, cohort_id, recorded_sha, computed_sha
      )
    }
  }

  connection_valid <- tryCatch(
    isTRUE(DBI::dbIsValid(connection)),
    error = function(error) FALSE
  )
  if (!connection_valid) {
    .dag_abort(
      "Cannot materialize DAG baseline phenotypes: connection is not open or valid."
    )
  }

  compiled_sql <- character(nrow(capr_bindings))
  for (i in seq_len(nrow(capr_bindings))) {
    node <- capr_bindings$node[[i]]
    alias <- capr_bindings$alias[[i]]
    cohort_id <- source_cohort_ids[[i]]
    json <- capr_bindings$json[[i]]
    compiled_query <- tryCatch(
      {
        expression <- CirceR::cohortExpressionFromJson(expressionJson = json)
        CirceR::buildCohortQuery(
          expression = expression,
          options = CirceR::createGenerateOptions(generateStats = FALSE)
        )
      },
      error = function(error) error
    )
    if (inherits(compiled_query, "error")) {
      .dag_abort(
        "Failed to compile Circe JSON for phenotype '%s' (active alias '%s', source_cohort_id %d): %s",
        node, alias, cohort_id, conditionMessage(compiled_query)
      )
    }
    if (!is.character(compiled_query) || length(compiled_query) < 1L ||
        anyNA(compiled_query) ||
        !nzchar(trimws(paste(compiled_query, collapse = "\n")))) {
      .dag_abort(
        "Failed to compile Circe JSON for phenotype '%s' (active alias '%s', source_cohort_id %d): no SQL query returned.",
        node, alias, cohort_id
      )
    }
    compiled_sql[[i]] <- paste(compiled_query, collapse = "\n")
  }

  cohort_definition_set <- data.frame(
    cohortId = as.numeric(source_cohort_ids),
    cohortName = capr_bindings$alias,
    sql = compiled_sql,
    json = capr_bindings$json,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  cohort_table_names <- CohortGenerator::getCohortTableNames(
    cohortTable = "dag_baseline_events"
  )
  expected_tables <- unique(
    as.character(unlist(cohort_table_names, use.names = FALSE))
  )
  expected_tables <- expected_tables[
    !is.na(expected_tables) & nzchar(expected_tables)
  ]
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
      "Cannot generate baseline phenotypes in results.dag_baseline_events: table collision in schema 'results'; table(s) already exist: %s.",
      paste(collisions, collapse = ", ")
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
      "Failed to generate baseline phenotypes in results.dag_baseline_events: %s",
      conditionMessage(generation_result)
    )
  }

  generation_structure_ok <- is.data.frame(generation_result) &&
    all(c("cohortId", "generationStatus") %in% names(generation_result)) &&
    nrow(generation_result) == nrow(capr_bindings)
  found_cohort_ids <- if (is.data.frame(generation_result) &&
      "cohortId" %in% names(generation_result)) {
    suppressWarnings(as.numeric(as.character(generation_result$cohortId)))
  } else {
    numeric(0)
  }
  found_statuses <- if (is.data.frame(generation_result) &&
      "generationStatus" %in% names(generation_result)) {
    as.character(generation_result$generationStatus)
  } else {
    character(0)
  }
  status_ok <- generation_structure_ok &&
    length(found_cohort_ids) == nrow(capr_bindings) &&
    !anyNA(found_cohort_ids) &&
    !anyDuplicated(found_cohort_ids) &&
    setequal(found_cohort_ids, as.numeric(source_cohort_ids)) &&
    length(found_statuses) == nrow(capr_bindings) &&
    !anyNA(found_statuses) &&
    all(found_statuses == "COMPLETE")
  if (!status_ok) {
    found_statuses_text <- if (length(found_statuses) > 0L) {
      paste(found_statuses, collapse = ", ")
    } else {
      "<missing>"
    }
    expected_text <- paste(
      sprintf(
        "%d (%s / %s)",
        source_cohort_ids, capr_bindings$node, capr_bindings$alias
      ),
      collapse = ", "
    )
    .dag_abort(
      "Baseline phenotype cohort generation did not complete: expected exactly one 'COMPLETE' generationStatus row per expected cohort ID (%s); found statuses: %s.",
      expected_text, found_statuses_text
    )
  }

  phenotype_label <- function(cohort_definition_id) {
    id_text <- as.character(cohort_definition_id)
    match_index <- match(id_text, as.character(source_cohort_ids))
    if (is.na(match_index)) {
      list(node = "<unknown>", alias = "<unknown>")
    } else {
      list(
        node = capr_bindings$node[[match_index]],
        alias = capr_bindings$alias[[match_index]]
      )
    }
  }

  bad_cohort <- DBI::dbGetQuery(connection, sprintf("
    SELECT COALESCE(CAST(cohort_definition_id AS VARCHAR), 'NULL') AS cohort_definition_id,
           COALESCE(CAST(subject_id AS VARCHAR), 'NULL') AS subject_id
    FROM results.dag_baseline_events
    WHERE cohort_definition_id IS NULL
       OR cohort_definition_id NOT IN (%s)
    ORDER BY CAST(cohort_definition_id AS VARCHAR), CAST(subject_id AS VARCHAR)
    LIMIT 1
  ", paste(source_cohort_ids, collapse = ", ")))
  if (nrow(bad_cohort) > 0L) {
    phenotype <- phenotype_label(bad_cohort$cohort_definition_id[[1L]])
    .dag_abort(
      "Unexpected cohort_definition_id %s in results.dag_baseline_events for phenotype '%s' (active alias '%s', subject_id %s); expected only cohort IDs %s.",
      bad_cohort$cohort_definition_id[[1L]], phenotype$node, phenotype$alias,
      bad_cohort$subject_id[[1L]],
      paste(source_cohort_ids, collapse = ", ")
    )
  }
  bad_row <- DBI::dbGetQuery(connection, "
    SELECT COALESCE(CAST(cohort_definition_id AS VARCHAR), 'NULL') AS cohort_definition_id,
           COALESCE(CAST(subject_id AS VARCHAR), 'NULL') AS subject_id
    FROM results.dag_baseline_events
    WHERE subject_id IS NULL
       OR NOT isfinite(subject_id)
       OR cohort_start_date IS NULL
       OR cohort_end_date IS NULL
       OR NOT isfinite(cohort_start_date)
       OR NOT isfinite(cohort_end_date)
    ORDER BY CAST(cohort_definition_id AS VARCHAR), CAST(subject_id AS VARCHAR)
    LIMIT 1
  ")
  if (nrow(bad_row) > 0L) {
    phenotype <- phenotype_label(bad_row$cohort_definition_id[[1L]])
    .dag_abort(
      "Baseline phenotype '%s' (active alias '%s', cohort_definition_id %s, subject_id %s) produced rows with NULL or invalid subject_id, cohort_start_date, or cohort_end_date in results.dag_baseline_events.",
      phenotype$node, phenotype$alias,
      bad_row$cohort_definition_id[[1L]], bad_row$subject_id[[1L]]
    )
  }
  non_point <- DBI::dbGetQuery(connection, "
    SELECT COALESCE(CAST(cohort_definition_id AS VARCHAR), 'NULL') AS cohort_definition_id,
           COALESCE(CAST(subject_id AS VARCHAR), 'NULL') AS subject_id
    FROM results.dag_baseline_events
    WHERE cohort_start_date <> cohort_end_date
    ORDER BY cohort_definition_id, CAST(subject_id AS VARCHAR)
    LIMIT 1
  ")
  if (nrow(non_point) > 0L) {
    phenotype <- phenotype_label(non_point$cohort_definition_id[[1L]])
    .dag_abort(
      "Baseline phenotype '%s' (active alias '%s', cohort_definition_id %s, subject_id %s) violates the point-event contract in results.dag_baseline_events: cohort_start_date differs from cohort_end_date.",
      phenotype$node, phenotype$alias,
      non_point$cohort_definition_id[[1L]], non_point$subject_id[[1L]]
    )
  }
  invisible(NULL)
}

with_dag_baseline_covariates <- function(
    graph, db_path, run, cohort_table = "cohort") {
  cohort_table <- .validate_dag_cohort_table(cohort_table)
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

  capr_specs <- resolved$covariate_map[
    resolved$covariate_map$binding_type == "capr", ,
    drop = FALSE
  ]
  if (nrow(capr_specs) < 1L ||
      nrow(capr_specs) != nrow(resolved$capr_bindings)) {
    .dag_abort(
      "Resolved covariate map must contain one Capr phenotype per resolved binding."
    )
  }
  shared_settings_ok <- isTRUE(all(capr_specs$analysis_id == 990L)) &&
    isTRUE(all(capr_specs$start_day == -99999L)) &&
    isTRUE(all(capr_specs$end_day == -1L)) &&
    isTRUE(all(capr_specs$value_type == "binary"))
  if (!shared_settings_ok) {
    .dag_abort(
      "Resolved Capr baseline covariate settings must share analysis_id 990, window [-99999, -1], and binary value_type."
    )
  }
  if (!identical(
    as.integer(capr_specs$source_cohort_id),
    as.integer(resolved$capr_bindings$source_cohort_id)
  )) {
    .dag_abort(
      "Resolved Capr covariate map source_cohort_id values must match capr_bindings."
    )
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
    .validate_dag_baseline_inputs(
      connection = connection,
      cohort_table = cohort_table
    )
    materialize_dag_baseline_events(
      connection = connection,
      capr_bindings = resolved$capr_bindings
    )
    invisible(NULL)
  }
  stage_database()

  age_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsAge = TRUE
  )
  baseline_condition_settings <- FeatureExtraction::createCohortBasedCovariateSettings(
    analysisId = capr_specs$analysis_id[[1L]],
    covariateCohortDatabaseSchema = "results",
    covariateCohortTable = "dag_baseline_events",
    covariateCohorts = data.frame(
      cohortId = capr_specs$source_cohort_id,
      cohortName = capr_specs$alias,
      stringsAsFactors = FALSE
    ),
    valueType = capr_specs$value_type[[1L]],
    startDay = capr_specs$start_day[[1L]],
    endDay = capr_specs$end_day[[1L]]
  )
  baseline <- list(
    connection_details = connection_details,
    covariate_settings = list(
      age = age_settings,
      baseline_conditions = baseline_condition_settings
    ),
    covariate_map = resolved$covariate_map
  )

  run(baseline)
}
