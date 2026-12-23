#!/usr/bin/env Rscript
#
# Acceptance checks for the Stage 7 integrated NSAID analysis CLI.
# Run from the restored project root with:
#   Rscript tests/check-fit-nsaid-outcome-models.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")
source("R/nsaid_outcome_models.R")
source("R/nsaid_ps_proxies.R")
source("R/nsaid_negative_controls.R")

cli_env <- new.env(parent = globalenv())
sys.source("scripts/fit-nsaid-outcome-models.R", envir = cli_env)

fixture_env <- new.env(parent = globalenv())
sys.source("tests/check-nsaid-negative-controls.R", envir = fixture_env)
build_nco_fixture_db <- get("build_nco_fixture_db", envir = fixture_env)
ps_fixture_env <- get("ps_fixture_env", envir = fixture_env)
build_ps_proxy_fixture_db <- get(
  "build_ps_proxy_fixture_db",
  envir = ps_fixture_env
)

default_cli_db_path <- paste0(
  "simulation-output/gp-50000-20261217-v2/omopsim.duckdb"
)

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  invisible(TRUE)
}

capture_error <- function(expression) {
  tryCatch(
    {
      force(expression)
      NULL
    },
    error = function(error) error
  )
}

condition_text <- function(error) {
  as.character(conditionMessage(error))
}

expect_error_matching <- function(
    expression, pattern, message, mentions = character(0)) {
  error <- capture_error(expression)
  if (is.null(error)) stop(message, call. = FALSE)
  observed <- condition_text(error)
  missing_mentions <- mentions[
    !vapply(
      mentions,
      function(token) {
        grepl(tolower(token), tolower(observed), fixed = TRUE)
      },
      logical(1)
    )
  ]
  if (!grepl(pattern, observed, ignore.case = TRUE) ||
      length(missing_mentions) > 0L) {
    stop(
      paste0(
        message,
        " Missing mention(s): [",
        paste(missing_mentions, collapse = ", "),
        "]. Observed error: ",
        observed
      ),
      call. = FALSE
    )
  }
  invisible(observed)
}

expect_rethrown <- function(expression, expected_message, label) {
  error <- capture_error(expression)
  assert_true(
    !is.null(error),
    paste0(label, ": expected an error to be rethrown but none was raised.")
  )
  observed <- condition_text(error)
  assert_true(
    grepl(expected_message, observed, fixed = TRUE),
    paste0(
      label,
      ": integrity error must be rethrown. Expected message fragment [",
      expected_message,
      "], observed [",
      observed,
      "]."
    )
  )
  invisible(error)
}

source_md5 <- function(path) {
  unname(tools::md5sum(path))
}

sha256_file <- function(path) {
  as.character(openssl::sha256(file(path)))[[1L]]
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
      columns <- DBI::dbGetQuery(
        connection,
        paste(
          "SELECT lower(table_schema) || '.' || lower(table_name) AS table_name,",
          "  lower(column_name) AS column_name,",
          "  upper(data_type) AS data_type",
          "FROM information_schema.columns",
          "ORDER BY table_name, column_name"
        )
      )
      list(schemas = schemas, tables = tables, columns = columns)
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
}

list_dag_scratch_dirs <- function() {
  sort(list.files(
    tempdir(),
    pattern = "^dag-baseline-covariates-",
    full.names = TRUE
  ))
}

fingerprint_tree <- function(root, recursive = TRUE) {
  root <- normalizePath(root, mustWork = TRUE)
  entries <- sort(list.files(
    root,
    recursive = recursive,
    all.files = TRUE,
    include.dirs = TRUE,
    no.. = TRUE,
    full.names = TRUE
  ))
  if (length(entries) == 0L) {
    return(data.frame(
      relative = character(0),
      type = character(0),
      size = numeric(0),
      mode = character(0),
      md5 = character(0),
      stringsAsFactors = FALSE
    ))
  }
  is_directory <- dir.exists(entries)
  info <- file.info(entries)
  md5 <- vapply(
    entries,
    function(path) {
      if (dir.exists(path)) {
        return(NA_character_)
      }
      as.character(unname(tools::md5sum(path)))
    },
    character(1)
  )
  data.frame(
    relative = substring(entries, nchar(root) + 2L),
    type = ifelse(is_directory, "directory", "file"),
    size = ifelse(
      is_directory,
      NA_real_,
      as.numeric(info$size)
    ),
    mode = as.character(info$mode),
    md5 = md5,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

contains_live_handle <- function(object) {
  if (inherits(object, c(
      "Andromeda", "CohortMethodData", "OutcomeModel", "DBIConnection",
      "duckdb_connection"
    ))) {
    return(TRUE)
  }
  if (is.environment(object)) {
    return(TRUE)
  }
  if (is.list(object)) {
    for (element in object) {
      if (contains_live_handle(element)) return(TRUE)
    }
  }
  if (!is.null(attributes(object))) {
    for (attribute in attributes(object)) {
      if (is.list(attribute) && contains_live_handle(attribute)) return(TRUE)
    }
  }
  FALSE
}

assert_source_mode_read_only <- function(db_path, label) {
  mode_value <- file.info(db_path)$mode[[1L]]
  mode_bits <- suppressWarnings(as.integer(mode_value))
  assert_true(
    !is.na(mode_value) && !is.na(mode_bits) &&
      bitwAnd(mode_bits, 511L) == as.integer(strtoi("0444", base = 8L)),
    paste0(
      label,
      " source fixture database must have read-only mode 0444; observed ",
      as.character(mode_value),
      "."
    )
  )
  invisible(TRUE)
}

assert_source_db_unchanged <- function(
    db_path, hash_before, snapshot_before, label) {
  assert_true(
    identical(source_md5(db_path), hash_before) &&
      identical(read_source_snapshot(db_path), snapshot_before) &&
      !file.exists(paste0(db_path, ".wal")),
    paste0(
      label,
      " database bytes, schema/table/column snapshot and no-WAL state ",
      "must remain unchanged."
    )
  )
  assert_source_mode_read_only(db_path, label)
  invisible(TRUE)
}

assert_single_file_unchanged <- function(path, hash_before, label) {
  assert_true(
    file.exists(path) && identical(source_md5(path), hash_before) &&
      !file.exists(paste0(path, ".wal")),
    paste0(label, " file bytes and no-WAL state must remain unchanged.")
  )
  invisible(TRUE)
}

expected_estimates_columns <- function() {
  c(
    "analysis", "follow_up_mode", "risk_window_start", "model",
    "estimator_type", "status", "status_reason", "hazard_ratio",
    "ci_95_lower", "ci_95_upper", "log_hr", "se_log_hr", "p_value",
    "celecoxib_n", "celecoxib_events", "comparator_n", "comparator_events",
    "max_abs_smd_before", "max_abs_smd_after", "equipoise_fraction",
    "ps_auc", "n_nco_total", "n_nco_estimable", "n_nco_skipped",
    "null_mean", "null_sd"
  )
}

expected_nco_audit_columns <- function() {
  c(
    "calibration_method", "follow_up_mode", "risk_window_start", "outcome_id",
    "concept_id", "concept_name", "status", "skip_reason", "skip_detail",
    "celecoxib_n", "celecoxib_events", "comparator_n", "comparator_events",
    "log_hr", "se_log_hr", "hazard_ratio", "ci_95_lower", "ci_95_upper"
  )
}

estimates_csv_col_types <- function() {
  readr::cols(
    analysis = readr::col_character(),
    follow_up_mode = readr::col_character(),
    risk_window_start = readr::col_integer(),
    model = readr::col_character(),
    estimator_type = readr::col_character(),
    status = readr::col_character(),
    status_reason = readr::col_character(),
    hazard_ratio = readr::col_double(),
    ci_95_lower = readr::col_double(),
    ci_95_upper = readr::col_double(),
    log_hr = readr::col_double(),
    se_log_hr = readr::col_double(),
    p_value = readr::col_double(),
    celecoxib_n = readr::col_integer(),
    celecoxib_events = readr::col_integer(),
    comparator_n = readr::col_integer(),
    comparator_events = readr::col_integer(),
    max_abs_smd_before = readr::col_double(),
    max_abs_smd_after = readr::col_double(),
    equipoise_fraction = readr::col_double(),
    ps_auc = readr::col_double(),
    n_nco_total = readr::col_integer(),
    n_nco_estimable = readr::col_integer(),
    n_nco_skipped = readr::col_integer(),
    null_mean = readr::col_double(),
    null_sd = readr::col_double()
  )
}

nco_audit_csv_col_types <- function() {
  readr::cols(
    calibration_method = readr::col_character(),
    follow_up_mode = readr::col_character(),
    risk_window_start = readr::col_integer(),
    outcome_id = readr::col_integer(),
    concept_id = readr::col_integer(),
    concept_name = readr::col_character(),
    status = readr::col_character(),
    skip_reason = readr::col_character(),
    skip_detail = readr::col_character(),
    celecoxib_n = readr::col_integer(),
    celecoxib_events = readr::col_integer(),
    comparator_n = readr::col_integer(),
    comparator_events = readr::col_integer(),
    log_hr = readr::col_double(),
    se_log_hr = readr::col_double(),
    hazard_ratio = readr::col_double(),
    ci_95_lower = readr::col_double(),
    ci_95_upper = readr::col_double()
  )
}

read_cli_estimates <- function(path, label) {
  assert_true(
    file.exists(path) && file.info(path)$size[[1L]] > 0L,
    paste0(label, ": estimates CSV must exist and be non-empty: ", path, ".")
  )
  data <- readr::read_csv(
    file = path,
    col_types = estimates_csv_col_types(),
    show_col_types = FALSE
  )
  as.data.frame(data)
}

read_cli_nco_audit <- function(path, label) {
  assert_true(
    file.exists(path) && file.info(path)$size[[1L]] > 0L,
    paste0(label, ": NCO audit CSV must exist and be non-empty: ", path, ".")
  )
  data <- readr::read_csv(
    file = path,
    col_types = nco_audit_csv_col_types(),
    show_col_types = FALSE
  )
  as.data.frame(data)
}

assert_scalar_close <- function(
    actual, expected, label, tolerance = 1e-10) {
  assert_true(
    length(actual) == 1L,
    paste0(label, ": expected a scalar value.")
  )
  if (is.na(expected)) {
    assert_true(
      is.na(actual),
      paste0(label, ": expected NA but observed ", as.character(actual), ".")
    )
    return(invisible(TRUE))
  }
  assert_true(
    !is.na(actual) && is.numeric(actual) && is.finite(actual),
    paste0(
      label,
      ": expected finite numeric value ",
      format(expected, digits = 17),
      ", observed ",
      as.character(actual),
      "."
    )
  )
  difference <- abs(as.double(actual) - as.double(expected))
  assert_true(
    difference <= tolerance,
    paste0(
      label,
      ": expected ",
      format(expected, digits = 17),
      " within ",
      format(tolerance, scientific = TRUE),
      ", observed ",
      format(actual, digits = 17),
      " (difference ",
      format(difference, scientific = TRUE),
      ")."
    )
  )
  invisible(TRUE)
}

assert_scalar_count <- function(actual, expected, label) {
  assert_true(
    length(actual) == 1L && !is.na(actual) && is.numeric(actual) &&
      actual == as.integer(actual) &&
      as.integer(actual) == as.integer(expected),
    paste0(
      label,
      ": expected integer count ",
      as.character(expected),
      ", observed ",
      as.character(actual),
      "."
    )
  )
  invisible(TRUE)
}

assert_scalar_character <- function(actual, expected, label) {
  if (is.na(expected)) {
    assert_true(
      length(actual) == 1L && is.na(actual),
      paste0(label, ": expected NA character value, observed ", actual, ".")
    )
    return(invisible(TRUE))
  }
  assert_true(
    length(actual) == 1L && !is.na(actual) &&
      identical(as.character(actual), as.character(expected)),
    paste0(
      label,
      ": expected [",
      as.character(expected),
      "], observed [",
      as.character(actual),
      "]."
    )
  )
  invisible(TRUE)
}

assert_scalar_na_real <- function(actual, label) {
  assert_true(
    length(actual) == 1L && is.na(actual),
    paste0(label, ": expected NA, observed ", as.character(actual), ".")
  )
  invisible(TRUE)
}

format_cli_estimate <- function(value) {
  fixed <- sprintf("%.4f", value)
  if (is.finite(value) && value > 0 && grepl("^0\\.0+$", fixed)) {
    return(sprintf("%.4e", value))
  }
  fixed
}

format_cli_pvalue <- function(value) {
  if (is.na(value) || !is.finite(value)) return("NA")
  if (value == 0) return("<1e-16")
  if (value >= 0.0001) return(sprintf("%.4f", value))
  sprintf("%.2e", value)
}

format_cli_count <- function(value) {
  format(value, big.mark = ",", scientific = FALSE, trim = TRUE)
}

run_fit_cli <- function(args, scratch_root, label) {
  project_root <- normalizePath(getwd(), mustWork = TRUE)
  script_path <- file.path(
    project_root,
    "scripts",
    "fit-nsaid-outcome-models.R"
  )
  stdout_file <- tempfile(
    pattern = paste0("cli-stdout-", label, "-"),
    tmpdir = scratch_root,
    fileext = ".txt"
  )
  stderr_file <- tempfile(
    pattern = paste0("cli-stderr-", label, "-"),
    tmpdir = scratch_root,
    fileext = ".txt"
  )
  cli_temp_root <- file.path(scratch_root, paste0("cli-temp-", label))
  dir.create(cli_temp_root, mode = "0700")
  Sys.chmod(cli_temp_root, mode = "0700")
  quoted_args <- vapply(
    c(script_path, args),
    shQuote,
    character(1)
  )
  status <- system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = quoted_args,
    stdout = stdout_file,
    stderr = stderr_file,
    env = c(
      paste0("TMPDIR=", cli_temp_root),
      paste0("TMP=", cli_temp_root),
      paste0("TEMP=", cli_temp_root)
    )
  )
  stdout <- paste(readLines(stdout_file, warn = FALSE), collapse = "\n")
  stderr <- paste(readLines(stderr_file, warn = FALSE), collapse = "\n")
  list(
    status = status,
    stdout = stdout,
    stderr = stderr,
    temp_root = cli_temp_root,
    stdout_file = stdout_file,
    stderr_file = stderr_file,
    script_path = script_path
  )
}

assert_cli_temp_clean <- function(temp_root, label) {
  remnants <- list.files(
    temp_root,
    recursive = TRUE,
    all.files = TRUE,
    include.dirs = TRUE,
    no.. = TRUE
  )
  assert_true(
    !any(grepl(
      "dag-baseline-covariates-|\\.wal$|\\.duckdb$",
      remnants
    )),
    paste0(
      label,
      ": isolated CLI temp root must not retain DAG scratch directories, ",
      "DuckDB copies, or WAL files; observed: ",
      paste(remnants, collapse = ", "),
      "."
    )
  )
  invisible(TRUE)
}

assert_cli_success <- function(result, label) {
  assert_true(
    isTRUE(result$status == 0L),
    paste0(
      label,
      ": CLI exited with status ",
      as.character(result$status),
      ". stdout: ",
      result$stdout,
      " stderr: ",
      result$stderr
    )
  )
  invisible(TRUE)
}

extract_cli_estimates <- function(result, label) {
  if (is.data.frame(result)) return(result)
  if (is.list(result)) {
    for (candidate in c("estimates", "direct_estimates", "ps_estimates")) {
      if (is.data.frame(result[[candidate]])) return(result[[candidate]])
    }
    for (element in result) {
      if (is.data.frame(element) &&
          all(c("model", "status", "status_reason") %in% names(element))) {
        return(element)
      }
    }
  }
  stop(
    paste0(
      label,
      ": CLI helper result must contain an estimates data.frame; observed ",
      paste(class(result), collapse = ", "),
      " with names [",
      paste(names(result), collapse = ", "),
      "]."
    ),
    call. = FALSE
  )
}

find_single_row <- function(data, condition, label) {
  rows <- data[condition, , drop = FALSE]
  assert_true(
    nrow(rows) == 1L,
    paste0(
      label,
      ": expected exactly one row, observed ",
      nrow(rows),
      "."
    )
  )
  rows
}

parse_expected_model_row <- function(
    trimmed_line, expected_models, label) {
  matched_model <- NULL
  for (model in expected_models) {
    if (grepl(paste0("^", model, "[[:space:]]+"), trimmed_line, perl = TRUE)) {
      matched_model <- model
      break
    }
  }
  if (is.null(matched_model)) return(NULL)
  tokens <- strsplit(trimmed_line, "[[:space:]]+")[[1L]]
  if (length(tokens) < 2L ||
      !(tokens[[2L]] %in% c("OK", "UNESTIMABLE"))) {
    return(NULL)
  }
  if (length(tokens) != 12L ||
      !identical(tokens[[5L]], "to") ||
      !identical(tokens[[8L]], "/") ||
      !identical(tokens[[11L]], "/") ||
      !identical(tokens[[1L]], matched_model)) {
    stop(
      paste0(
        label,
        ": unexpected CLI model row format [",
        trimmed_line,
        "]; expected 12 tokens <Model> <Status> <HR> <lo> to <hi> ",
        "<cel_ev> / <cel_n> <comp_ev> / <comp_n>."
      ),
      call. = FALSE
    )
  }
  data.frame(
    model = tokens[[1L]],
    status = tokens[[2L]],
    hazard_ratio = tokens[[3L]],
    ci_95_lower = tokens[[4L]],
    ci_95_upper = tokens[[6L]],
    celecoxib_events = tokens[[7L]],
    celecoxib_n = tokens[[9L]],
    comparator_events = tokens[[10L]],
    comparator_n = tokens[[12L]],
    stringsAsFactors = FALSE
  )
}

extract_report_sections <- function(stdout, label) {
  banners <- c(
    primary_on_treatment = paste0(
      "=== Primary analysis: On-treatment follow-up ",
      "(days 1+, 60-day refill persistence gap) ==="
    ),
    day46_sensitivity = paste0(
      "=== Sensitivity analysis: On-treatment day-46 landmark ",
      "(days 46+, GP discharge coding lag) ==="
    ),
    itt_365_reference = paste0(
      "=== Reference analysis: 365-day ITT follow-up (days 1-365) ==="
    )
  )
  lines <- strsplit(stdout, "\n", fixed = TRUE)[[1L]]
  trimmed <- trimws(lines)
  positions <- vapply(
    banners,
    function(banner) {
      hits <- which(trimmed == banner)
      assert_true(
        length(hits) == 1L,
        paste0(
          label,
          ": stdout must contain exactly one section banner [",
          banner,
          "]; observed ",
          length(hits),
          "."
        )
      )
      hits[[1L]]
    },
    integer(1)
  )
  assert_true(
    identical(order(positions), seq_along(positions)),
    paste0(
      label,
      ": section banners must appear in Primary, Day-46, ITT order; observed ",
      paste(positions, collapse = ", "),
      "."
    )
  )
  section_ranges <- list(
    primary_on_treatment = seq.int(
      positions[["primary_on_treatment"]] + 1L,
      positions[["day46_sensitivity"]] - 1L
    ),
    day46_sensitivity = seq.int(
      positions[["day46_sensitivity"]] + 1L,
      positions[["itt_365_reference"]] - 1L
    ),
    itt_365_reference = seq.int(
      positions[["itt_365_reference"]] + 1L,
      length(lines)
    )
  )
  list(
    lines = lines,
    banners = banners,
    sections = lapply(section_ranges, function(index) lines[index])
  )
}

assert_section_ps_diagnostics <- function(section_lines, label) {
  text <- paste(section_lines, collapse = "\n")
  assert_true(
    grepl("max[^\\n]*SMD", text, ignore.case = TRUE, perl = TRUE),
    paste0(label, ": report must include max |SMD| balance diagnostics.")
  )
  assert_true(
    grepl("equipoise", text, ignore.case = TRUE),
    paste0(label, ": report must include equipoise diagnostics.")
  )
  assert_true(
    grepl("AUC", text, ignore.case = TRUE),
    paste0(label, ": report must include PS AUC diagnostics.")
  )
  assert_true(
    any(grepl("max[^\\n]*SMD", section_lines, ignore.case = TRUE,
              perl = TRUE) & grepl("[0-9]", section_lines)),
    paste0(label, ": max |SMD| diagnostic must include numeric values.")
  )
  assert_true(
    any(grepl("equipoise", section_lines, ignore.case = TRUE) &
        grepl("[0-9]", section_lines)),
    paste0(label, ": equipoise diagnostic must include numeric values.")
  )
  assert_true(
    any(grepl("AUC", section_lines, ignore.case = TRUE) &
        grepl("[0-9]", section_lines)),
    paste0(label, ": PS AUC diagnostic must include numeric values.")
  )
  assert_true(
    grepl("zero|excluded", text, ignore.case = TRUE) &&
      grepl("at[ -]risk|n_at_risk", text, ignore.case = TRUE),
    paste0(label, ": report must include arm exclusion accounting.")
  )
  invisible(TRUE)
}

assert_section_has_caveat <- function(primary_lines, label) {
  caveat <- primary_lines[
    grepl("EmpiricalCalibration", primary_lines, fixed = TRUE) &
      grepl("\\bnot\\b|never", primary_lines, ignore.case = TRUE,
            perl = TRUE) &
      grepl("unmeasured|causal", primary_lines, ignore.case = TRUE) &
      grepl("confound|identification", primary_lines, ignore.case = TRUE)
  ]
  assert_true(
    length(caveat) >= 1L,
    paste0(
      label,
      ": report must state the explicit empirical-calibration ",
      "interpretation caveat (selected synthetic NCOs under ",
      "EmpiricalCalibration assumptions; not directly measuring an ",
      "individual unmeasured confounder or proving causal identification)."
    )
  )
  invisible(TRUE)
}

assert_no_live_handles <- function(object, label) {
  assert_true(
    !contains_live_handle(object),
    paste0(label, ": object must contain zero live/native handles.")
  )
  invisible(TRUE)
}

run_independent_pass <- function(
    graph, db_path, proxy_settings, follow_up_mode, risk_window_start,
    calibrate = FALSE, label = "independent pass") {
  capture <- new.env(parent = emptyenv())
  with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      direct <- fit_nsaid_outcome_models(study)
      ps_result <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      )
      result <- list(
        arm_summary = study$arm_summary,
        direct = direct$estimates,
        ps = ps_result$estimates,
        adjusted_coefficients = direct$adjusted_model$outcomeModelCoefficients,
        adjusted_treatment = as.character(
          direct$adjusted_model$outcomeModelTreatmentVarId
        ),
        ps_coefficients = attr(ps_result$ps, "metaData")$psModelCoef,
        ps_diagnostics = ps_result$ps_diagnostics,
        matched_diagnostics = ps_result$matched_diagnostics
      )
      if (isTRUE(calibrate)) {
        primary_ps <- ps_result$estimates[
          ps_result$estimates$model == "PS-stratified",
          ,
          drop = FALSE
        ]
        rownames(primary_ps) <- NULL
        primary_dag <- direct$estimates[
          direct$estimates$model == "Adjusted",
          ,
          drop = FALSE
        ]
        rownames(primary_dag) <- NULL
        result$cal_ps <- run_nsaid_negative_control_calibration(
          study = study,
          primary_estimate = primary_ps,
          method = "ps_stratified",
          stratum_assignments = ps_result$stratum_assignments,
          min_estimable = 5L
        )
        result$cal_dag <- run_nsaid_negative_control_calibration(
          study = study,
          primary_estimate = primary_dag,
          method = "dag_adjusted",
          min_estimable = 5L
        )
      }
      capture$result <- result
      invisible(NULL)
    }
  )
  result <- capture$result
  assert_true(
    is.list(result) && nrow(result$direct) == 2L && nrow(result$ps) == 2L,
    paste0(label, ": independent reference call must return two direct and ",
           "two PS estimator rows.")
  )
  result
}

verify_cli_model_rows <- function(
    section_lines, pass_name, independent, expected_models, label) {
  parsed <- list()
  for (line in section_lines) {
    row <- parse_expected_model_row(
      trimmed_line = trimws(line),
      expected_models = expected_models,
      label = paste(label, pass_name)
    )
    if (!is.null(row)) {
      parsed[[length(parsed) + 1L]] <- row
    }
  }
  assert_true(
    length(parsed) == length(expected_models),
    paste0(
      label,
      " ",
      pass_name,
      ": expected exactly ",
      length(expected_models),
      " model rows, observed ",
      length(parsed),
      "."
    )
  )
  parsed <- do.call(rbind, parsed)
  assert_true(
    setequal(parsed$model, expected_models) &&
      !anyDuplicated(parsed$model),
    paste0(
      label,
      " ",
      pass_name,
      ": model rows must be exactly [",
      paste(expected_models, collapse = ", "),
      "]; observed [",
      paste(parsed$model, collapse = ", "),
      "]."
    )
  )
  for (model in c("Adjusted", "Crude")) {
    expected_row <- find_single_row(
      independent$direct,
      independent$direct$model == model,
      paste(label, pass_name, model)
    )
    observed <- parsed[parsed$model == model, , drop = FALSE]
    assert_true(
      identical(observed$status[[1L]], "OK"),
      paste0(label, " ", pass_name, " ", model,
             ": stdout status must be OK.")
    )
    assert_scalar_character(
      observed$hazard_ratio[[1L]],
      format_cli_estimate(expected_row$hazard_ratio[[1L]]),
      paste(label, pass_name, model, "stdout HR")
    )
    assert_scalar_character(
      observed$ci_95_lower[[1L]],
      format_cli_estimate(expected_row$ci_95_lower[[1L]]),
      paste(label, pass_name, model, "stdout CI lower")
    )
    assert_scalar_character(
      observed$ci_95_upper[[1L]],
      format_cli_estimate(expected_row$ci_95_upper[[1L]]),
      paste(label, pass_name, model, "stdout CI upper")
    )
    assert_scalar_character(
      observed$celecoxib_events[[1L]],
      format_cli_count(expected_row$celecoxib_events[[1L]]),
      paste(label, pass_name, model, "stdout celecoxib events")
    )
    assert_scalar_character(
      observed$celecoxib_n[[1L]],
      format_cli_count(expected_row$celecoxib_n[[1L]]),
      paste(label, pass_name, model, "stdout celecoxib n")
    )
    assert_scalar_character(
      observed$comparator_events[[1L]],
      format_cli_count(expected_row$comparator_events[[1L]]),
      paste(label, pass_name, model, "stdout comparator events")
    )
    assert_scalar_character(
      observed$comparator_n[[1L]],
      format_cli_count(expected_row$comparator_n[[1L]]),
      paste(label, pass_name, model, "stdout comparator n")
    )
  }
  for (model in c("PS-stratified", "PS-matched")) {
    expected_row <- find_single_row(
      independent$ps,
      independent$ps$model == model,
      paste(label, pass_name, model)
    )
    observed <- parsed[parsed$model == model, , drop = FALSE]
    expected_status <- expected_row$status[[1L]]
    assert_scalar_character(
      observed$status[[1L]],
      expected_status,
      paste(label, pass_name, model, "stdout status")
    )
    assert_scalar_character(
      observed$celecoxib_events[[1L]],
      format_cli_count(expected_row$celecoxib_events[[1L]]),
      paste(label, pass_name, model, "stdout celecoxib events")
    )
    assert_scalar_character(
      observed$celecoxib_n[[1L]],
      format_cli_count(expected_row$celecoxib_n[[1L]]),
      paste(label, pass_name, model, "stdout celecoxib n")
    )
    assert_scalar_character(
      observed$comparator_events[[1L]],
      format_cli_count(expected_row$comparator_events[[1L]]),
      paste(label, pass_name, model, "stdout comparator events")
    )
    assert_scalar_character(
      observed$comparator_n[[1L]],
      format_cli_count(expected_row$comparator_n[[1L]]),
      paste(label, pass_name, model, "stdout comparator n")
    )
    if (identical(expected_status, "OK")) {
      assert_scalar_character(
        observed$hazard_ratio[[1L]],
        format_cli_estimate(expected_row$hazard_ratio[[1L]]),
        paste(label, pass_name, model, "stdout HR")
      )
      assert_scalar_character(
        observed$ci_95_lower[[1L]],
        format_cli_estimate(expected_row$ci_95_lower[[1L]]),
        paste(label, pass_name, model, "stdout CI lower")
      )
      assert_scalar_character(
        observed$ci_95_upper[[1L]],
        format_cli_estimate(expected_row$ci_95_upper[[1L]]),
        paste(label, pass_name, model, "stdout CI upper")
      )
    } else {
      assert_true(
        identical(observed$status[[1L]], "UNESTIMABLE") &&
          identical(observed$hazard_ratio[[1L]], "NA") &&
          identical(observed$ci_95_lower[[1L]], "NA") &&
          identical(observed$ci_95_upper[[1L]], "NA"),
        paste0(
          label,
          " ",
          pass_name,
          " ",
          model,
          ": UNESTIMABLE row must print UNESTIMABLE, NA HR, and NA CI."
        )
      )
      reason_line <- paste0("Reason (", model, "): ", expected_row$status_reason[[1L]])
      assert_true(
        any(grepl(trimws(reason_line), section_lines, fixed = TRUE)),
        paste0(
          label,
          " ",
          pass_name,
          " ",
          model,
          ": stdout must print the explicit UNESTIMABLE reason line [",
          trimws(reason_line),
          "]."
        )
      )
    }
  }
  invisible(parsed)
}

verify_cli_estimates_csv <- function(
    estimates, independent, label) {
  assert_true(
    identical(names(estimates), expected_estimates_columns()),
    paste0(
      label,
      ": estimates CSV must have exactly 26 planned columns in order; observed [",
      paste(names(estimates), collapse = ", "),
      "]."
    )
  )
  assert_true(
    nrow(estimates) == 14L,
    paste0(label, ": estimates CSV must have 14 rows, observed ",
           nrow(estimates), ".")
  )
  assert_true(
    setequal(
      unique(estimates$analysis),
      c("primary_on_treatment", "day46_sensitivity", "itt_365_reference")
    ),
    paste0(
      label,
      ": estimates CSV must cover all three analysis passes; observed [",
      paste(unique(estimates$analysis), collapse = ", "),
      "]."
    )
  )
  pass_specs <- list(
    primary_on_treatment = list(
      independent = independent$primary_on_treatment,
      follow_up_mode = "on_treatment",
      risk_window_start = 1L,
      expected_models = c(
        "Adjusted", "Crude", "PS-stratified", "PS-matched",
        "PS-stratified (calibrated)", "Adjusted (calibrated)"
      )
    ),
    day46_sensitivity = list(
      independent = independent$day46_sensitivity,
      follow_up_mode = "on_treatment",
      risk_window_start = 46L,
      expected_models = c(
        "Adjusted", "Crude", "PS-stratified", "PS-matched"
      )
    ),
    itt_365_reference = list(
      independent = independent$itt_365_reference,
      follow_up_mode = "itt_365",
      risk_window_start = 1L,
      expected_models = c(
        "Adjusted", "Crude", "PS-stratified", "PS-matched"
      )
    )
  )
  for (pass_name in names(pass_specs)) {
    spec <- pass_specs[[pass_name]]
    pass_rows <- estimates[
      estimates$analysis == pass_name,
      ,
      drop = FALSE
    ]
    assert_true(
      nrow(pass_rows) == length(spec$expected_models) &&
        setequal(pass_rows$model, spec$expected_models) &&
        !anyDuplicated(pass_rows$model),
      paste0(
        label,
        " ",
        pass_name,
        ": expected exactly models [",
        paste(spec$expected_models, collapse = ", "),
        "], observed [",
        paste(pass_rows$model, collapse = ", "),
        "]."
      )
    )
    assert_true(
      all(pass_rows$follow_up_mode == spec$follow_up_mode) &&
        all(pass_rows$risk_window_start == spec$risk_window_start),
      paste0(
        label,
        " ",
        pass_name,
        ": follow_up_mode/risk_window_start must be preserved for every row."
      )
    )
    for (model in c("Adjusted", "Crude")) {
      csv_row <- find_single_row(
        pass_rows,
        pass_rows$model == model,
        paste(label, pass_name, model)
      )
      ref_row <- find_single_row(
        spec$independent$direct,
        spec$independent$direct$model == model,
        paste(label, pass_name, model, "reference")
      )
      assert_scalar_character(
        csv_row$estimator_type[[1L]], "direct",
        paste(label, pass_name, model, "estimator_type")
      )
      assert_scalar_character(
        csv_row$status[[1L]], "OK",
        paste(label, pass_name, model, "status")
      )
      assert_scalar_character(
        csv_row$status_reason[[1L]], NA_character_,
        paste(label, pass_name, model, "status_reason")
      )
      for (column in c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper",
          "log_hr", "se_log_hr")) {
        assert_scalar_close(
          csv_row[[column]][[1L]],
          ref_row[[column]][[1L]],
          paste(label, pass_name, model, column)
        )
      }
      for (column in c(
          "celecoxib_n", "celecoxib_events", "comparator_n",
          "comparator_events")) {
        assert_scalar_count(
          csv_row[[column]][[1L]],
          ref_row[[column]][[1L]],
          paste(label, pass_name, model, column)
        )
      }
      expected_p <- 2 * stats::pnorm(-abs(
        csv_row$log_hr[[1L]] / csv_row$se_log_hr[[1L]]
      ))
      assert_scalar_close(
        csv_row$p_value[[1L]],
        expected_p,
        paste(label, pass_name, model, "p_value")
      )
      for (column in c(
          "max_abs_smd_before", "max_abs_smd_after",
          "equipoise_fraction", "ps_auc")) {
        assert_scalar_na_real(
          csv_row[[column]][[1L]],
          paste(label, pass_name, model, column, "direct balance NA")
        )
      }
      for (column in c(
          "n_nco_total", "n_nco_estimable", "n_nco_skipped",
          "null_mean", "null_sd")) {
        assert_true(
          is.na(csv_row[[column]][[1L]]),
          paste0(
            label, " ", pass_name, " ", model, " ", column,
            ": uncalibrated direct row must leave calibration fields NA."
          )
        )
      }
    }
    for (model in c("PS-stratified", "PS-matched")) {
      csv_row <- find_single_row(
        pass_rows,
        pass_rows$model == model,
        paste(label, pass_name, model)
      )
      ref_row <- find_single_row(
        spec$independent$ps,
        spec$independent$ps$model == model,
        paste(label, pass_name, model, "reference")
      )
      assert_scalar_character(
        csv_row$estimator_type[[1L]], "ps_proxy",
        paste(label, pass_name, model, "estimator_type")
      )
      assert_scalar_character(
        csv_row$status[[1L]],
        ref_row$status[[1L]],
        paste(label, pass_name, model, "status")
      )
      assert_scalar_character(
        csv_row$status_reason[[1L]],
        ref_row$status_reason[[1L]],
        paste(label, pass_name, model, "status_reason")
      )
      if (identical(csv_row$status[[1L]], "OK")) {
        for (column in c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper",
            "log_hr", "se_log_hr")) {
          assert_scalar_close(
            csv_row[[column]][[1L]],
            ref_row[[column]][[1L]],
            paste(label, pass_name, model, column)
          )
        }
        expected_p <- 2 * stats::pnorm(-abs(
          csv_row$log_hr[[1L]] / csv_row$se_log_hr[[1L]]
        ))
        assert_scalar_close(
          csv_row$p_value[[1L]],
          expected_p,
          paste(label, pass_name, model, "p_value")
        )
      } else {
        assert_true(
          identical(csv_row$status[[1L]], "UNESTIMABLE") &&
            nzchar(trimws(csv_row$status_reason[[1L]])),
          paste0(
            label, " ", pass_name, " ", model,
            ": UNESTIMABLE row must carry an explicit status_reason."
          )
        )
        for (column in c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper",
            "log_hr", "se_log_hr", "p_value")) {
          assert_scalar_na_real(
            csv_row[[column]][[1L]],
            paste(label, pass_name, model, column)
          )
        }
      }
      for (column in c(
          "celecoxib_n", "celecoxib_events", "comparator_n",
          "comparator_events")) {
        assert_scalar_count(
          csv_row[[column]][[1L]],
          ref_row[[column]][[1L]],
          paste(label, pass_name, model, column)
        )
      }
      for (column in c(
          "max_abs_smd_before", "max_abs_smd_after",
          "equipoise_fraction")) {
        assert_scalar_close(
          csv_row[[column]][[1L]],
          ref_row[[column]][[1L]],
          paste(label, pass_name, model, column)
        )
      }
      assert_scalar_close(
        csv_row$ps_auc[[1L]],
        spec$independent$ps_diagnostics$ps_auc,
        paste(label, pass_name, model, "ps_auc")
      )
      for (column in c(
          "n_nco_total", "n_nco_estimable", "n_nco_skipped",
          "null_mean", "null_sd")) {
        assert_true(
          is.na(csv_row[[column]][[1L]]),
          paste0(
            label, " ", pass_name, " ", model, " ", column,
            ": uncalibrated PS row must leave calibration fields NA."
          )
        )
      }
    }
  }
  primary_rows <- estimates[
    estimates$analysis == "primary_on_treatment",
    ,
    drop = FALSE
  ]
  primary_ref <- independent$primary_on_treatment
  calibration_specs <- list(
    list(
      method = "ps_stratified",
      model = "PS-stratified (calibrated)",
      primary_model = "PS-stratified",
      reference = primary_ref$cal_ps$calibrated
    ),
    list(
      method = "dag_adjusted",
      model = "Adjusted (calibrated)",
      primary_model = "Adjusted",
      reference = primary_ref$cal_dag$calibrated
    )
  )
  for (spec in calibration_specs) {
    csv_row <- find_single_row(
      primary_rows,
      primary_rows$model == spec$model,
      paste(label, spec$method, spec$model)
    )
    ref_row <- spec$reference
    primary_row <- find_single_row(
      primary_rows,
      primary_rows$model == spec$primary_model,
      paste(label, spec$method, spec$primary_model)
    )
    assert_true(
      nrow(ref_row) == 1L,
      paste0(label, " ", spec$method,
             ": independent calibration must return one calibrated row.")
    )
    assert_scalar_character(
      csv_row$estimator_type[[1L]], "calibrated",
      paste(label, spec$method, "estimator_type")
    )
    assert_scalar_character(
      csv_row$status[[1L]],
      ref_row$status[[1L]],
      paste(label, spec$method, "status")
    )
    assert_scalar_character(
      csv_row$status_reason[[1L]],
      ref_row$status_reason[[1L]],
      paste(label, spec$method, "status_reason")
    )
    if (identical(ref_row$status[[1L]], "OK")) {
      for (pair in list(
          c("hazard_ratio", "calibrated_hr"),
          c("ci_95_lower", "calibrated_ci_lower"),
          c("ci_95_upper", "calibrated_ci_upper"),
          c("log_hr", "calibrated_log_hr"),
          c("se_log_hr", "calibrated_se_log_hr"),
          c("p_value", "calibrated_p"),
          c("null_mean", "null_mean"),
          c("null_sd", "null_sd"))) {
        assert_scalar_close(
          csv_row[[pair[[1L]]]][[1L]],
          ref_row[[pair[[2L]]]][[1L]],
          paste(label, spec$method, pair[[1L]])
        )
      }
      assert_true(
        all(is.finite(c(
          csv_row$null_mean[[1L]],
          csv_row$null_sd[[1L]],
          csv_row$hazard_ratio[[1L]],
          csv_row$ci_95_lower[[1L]],
          csv_row$ci_95_upper[[1L]],
          csv_row$p_value[[1L]]
        ))),
        paste0(
          label, " ", spec$method,
          ": OK calibrated row must report finite null mean/SD and ",
          "calibrated HR/CI/p-value."
        )
      )
    } else {
      for (column in c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper",
          "log_hr", "se_log_hr", "p_value")) {
        assert_scalar_na_real(
          csv_row[[column]][[1L]],
          paste(label, spec$method, column)
        )
      }
    }
    for (column in c(
        "celecoxib_n", "celecoxib_events", "comparator_n",
        "comparator_events")) {
      assert_scalar_count(
        csv_row[[column]][[1L]],
        primary_row[[column]][[1L]],
        paste(label, spec$method, column, "copied from primary")
      )
    }
    for (column in c(
        "max_abs_smd_before", "max_abs_smd_after",
        "equipoise_fraction")) {
      assert_scalar_close(
        csv_row[[column]][[1L]],
        primary_row[[column]][[1L]],
        paste(label, spec$method, column, "copied from primary")
      )
    }
    if (identical(spec$method, "ps_stratified")) {
      assert_scalar_close(
        csv_row$ps_auc[[1L]],
        primary_ref$ps_diagnostics$ps_auc,
        paste(label, spec$method, "ps_auc")
      )
    } else {
      assert_scalar_na_real(
        csv_row$ps_auc[[1L]],
        paste(label, spec$method, "ps_auc")
      )
    }
    assert_scalar_count(
      csv_row$n_nco_total[[1L]],
      ref_row$n_nco_total[[1L]],
      paste(label, spec$method, "n_nco_total")
    )
    assert_scalar_count(
      csv_row$n_nco_estimable[[1L]],
      ref_row$n_nco_estimable[[1L]],
      paste(label, spec$method, "n_nco_estimable")
    )
    assert_scalar_count(
      csv_row$n_nco_skipped[[1L]],
      ref_row$n_nco_skipped[[1L]],
      paste(label, spec$method, "n_nco_skipped")
    )
  }
  invisible(TRUE)
}

verify_cli_nco_audit_csv <- function(audit, independent, label) {
  assert_true(
    identical(names(audit), expected_nco_audit_columns()),
    paste0(
      label,
      ": NCO audit CSV must have exactly 18 planned columns in order; ",
      "observed [",
      paste(names(audit), collapse = ", "),
      "]."
    )
  )
  assert_true(
    identical(
      unique(audit$calibration_method),
      c("ps_stratified", "dag_adjusted")
    ),
    paste0(
      label,
      ": NCO audit CSV must stack ps_stratified then dag_adjusted rows; ",
      "observed [",
      paste(unique(audit$calibration_method), collapse = ", "),
      "]."
    )
  )
  references <- list(
    ps_stratified = independent$primary_on_treatment$cal_ps$nco_estimates,
    dag_adjusted = independent$primary_on_treatment$cal_dag$nco_estimates
  )
  for (method in names(references)) {
    ref <- references[[method]]
    method_rows <- audit[
      audit$calibration_method == method,
      ,
      drop = FALSE
    ]
    assert_true(
      nrow(ref) == 10L && nrow(method_rows) == nrow(ref),
      paste0(
        label,
        " ",
        method,
        ": rich fixture NCO audit must have ten rows per method, observed ",
        nrow(method_rows),
        "."
      )
    )
    assert_true(
      all(method_rows$follow_up_mode == "on_treatment") &&
        all(method_rows$risk_window_start == 1L),
      paste0(
        label, " ", method,
        ": NCO audit metadata must preserve primary follow-up and risk start."
      )
    )
    assert_true(
      all(c("OK", "SKIPPED") %in% method_rows$status),
      paste0(
        label, " ", method,
        ": rich fixture NCO audit must include both OK and SKIPPED controls."
      )
    )
    skipped <- method_rows[method_rows$status == "SKIPPED", , drop = FALSE]
    assert_true(
      nrow(skipped) > 0L &&
        all(!is.na(skipped$skip_reason) & nzchar(skipped$skip_reason)) &&
        all(!is.na(skipped$skip_detail) & nzchar(skipped$skip_detail)),
      paste0(
        label, " ", method,
        ": SKIPPED controls must retain explicit skip_reason and skip_detail."
      )
    )
    for (outcome_id in ref$outcome_id) {
      csv_row <- find_single_row(
        method_rows,
        method_rows$outcome_id == outcome_id,
        paste(label, method, "outcome", outcome_id)
      )
      ref_row <- find_single_row(
        ref,
        ref$outcome_id == outcome_id,
        paste(label, method, "reference outcome", outcome_id)
      )
      assert_scalar_count(
        csv_row$concept_id[[1L]], ref_row$concept_id[[1L]],
        paste(label, method, outcome_id, "concept_id")
      )
      assert_scalar_character(
        csv_row$concept_name[[1L]], ref_row$concept_name[[1L]],
        paste(label, method, outcome_id, "concept_name")
      )
      assert_scalar_character(
        csv_row$status[[1L]], ref_row$status[[1L]],
        paste(label, method, outcome_id, "status")
      )
      assert_scalar_character(
        csv_row$skip_reason[[1L]], ref_row$skip_reason[[1L]],
        paste(label, method, outcome_id, "skip_reason")
      )
      assert_scalar_character(
        trimws(csv_row$skip_detail[[1L]]),
        trimws(ref_row$skip_detail[[1L]]),
        paste(label, method, outcome_id, "skip_detail")
      )
      for (column in c(
          "celecoxib_n", "celecoxib_events", "comparator_n",
          "comparator_events")) {
        assert_scalar_count(
          csv_row[[column]][[1L]],
          ref_row[[column]][[1L]],
          paste(label, method, outcome_id, column)
        )
      }
      for (column in c(
          "log_hr", "se_log_hr", "hazard_ratio",
          "ci_95_lower", "ci_95_upper")) {
        assert_scalar_close(
          csv_row[[column]][[1L]],
          ref_row[[column]][[1L]],
          paste(label, method, outcome_id, column)
        )
      }
    }
  }
  invisible(TRUE)
}

verify_primary_calibration_report <- function(
    primary_lines, independent, label) {
  assert_section_has_caveat(primary_lines, label)
  primary_text <- paste(primary_lines, collapse = "\n")
  assert_true(
    grepl("INSUFFICIENT_CONTROLS", primary_text, fixed = TRUE) ||
      grepl("PRIMARY_UNESTIMABLE", primary_text, fixed = TRUE) ||
      grepl("\\bOK\\b", primary_text, perl = TRUE),
    paste0(label, ": primary calibration report must print explicit statuses.")
  )
  calibration_specs <- list(
    list(
      method = "ps_stratified",
      reference = independent$primary_on_treatment$cal_ps
    ),
    list(
      method = "dag_adjusted",
      reference = independent$primary_on_treatment$cal_dag
    )
  )
  for (spec in calibration_specs) {
    method <- spec$method
    cal <- spec$reference$calibrated
    diagnostics <- spec$reference$calibration_diagnostics
    assert_true(
      nrow(cal) == 1L,
      paste0(label, " ", method, ": reference calibration must have one row.")
    )
    method_lines <- primary_lines[grepl(method, primary_lines, fixed = TRUE)]
    assert_true(
      length(method_lines) >= 1L,
      paste0(label, " ", method,
             ": primary report must include calibration diagnostics for ",
             method, ".")
    )
    row_lines <- method_lines[
      grepl("\\bOK\\b", method_lines, perl = TRUE) &
        !grepl("NCO audit", method_lines, fixed = TRUE) &
        !grepl("Calibration reason", method_lines, fixed = TRUE)
    ]
    assert_true(
      length(row_lines) == 1L,
      paste0(
        label,
        " ",
        method,
        ": primary report must include exactly one calibration row with ",
        "status OK; observed ",
        length(row_lines),
        "."
      )
    )
    row_line <- row_lines[[1L]]
    fields <- trimws(strsplit(
      row_line,
      "\\|",
      perl = TRUE
    )[[1L]])
    assert_true(
      length(fields) == 6L,
      paste0(
        label,
        " ",
        method,
        ": calibration row must contain six pipe-delimited fields ",
        "(Method | Status | NCOs | Null mean (SD) | Uncalibrated | ",
        "Calibrated); observed [",
        row_line,
        "]."
      )
    )
    expected_hr_block <- function(hr, lo, hi, p_value) {
      sprintf(
        "%s (%s to %s, p=%s)",
        format_cli_estimate(hr),
        format_cli_estimate(lo),
        format_cli_estimate(hi),
        format_cli_pvalue(p_value)
      )
    }
    expected_fields <- c(
      method = method,
      status = as.character(cal$status[[1L]]),
      ncos = sprintf(
        "%s/%s",
        format_cli_count(cal$n_nco_estimable[[1L]]),
        format_cli_count(cal$n_nco_total[[1L]])
      ),
      null = sprintf(
        "%s (%s)",
        format_cli_estimate(cal$null_mean[[1L]]),
        format_cli_estimate(cal$null_sd[[1L]])
      ),
      uncalibrated = expected_hr_block(
        cal$uncalibrated_hr[[1L]],
        cal$uncalibrated_ci_lower[[1L]],
        cal$uncalibrated_ci_upper[[1L]],
        cal$uncalibrated_p[[1L]]
      ),
      calibrated = expected_hr_block(
        cal$calibrated_hr[[1L]],
        cal$calibrated_ci_lower[[1L]],
        cal$calibrated_ci_upper[[1L]],
        cal$calibrated_p[[1L]]
      )
    )
    assert_true(
      identical(
        fields,
        unname(expected_fields)
      ),
      paste0(
        label,
        " ",
        method,
        ": calibration row fields must match in exact positions. ",
        "Expected [",
        paste(expected_fields, collapse = " | "),
        "]; observed [",
        paste(fields, collapse = " | "),
        "]."
      )
    )
    assert_true(
      all(is.finite(c(
        cal$null_mean[[1L]],
        cal$null_sd[[1L]],
        cal$calibrated_hr[[1L]],
        cal$calibrated_ci_lower[[1L]],
        cal$calibrated_ci_upper[[1L]],
        cal$calibrated_p[[1L]]
      ))),
      paste0(
        label,
        " ",
        method,
        ": OK calibration reference null mean/SD and calibrated HR/CI/p ",
        "must be finite."
      )
    )
    audit_prefix <- sprintf(
      "NCO audit (%s): %d/%d estimable, %d skipped",
      method,
      cal$n_nco_estimable[[1L]],
      cal$n_nco_total[[1L]],
      cal$n_nco_skipped[[1L]]
    )
    audit_lines <- primary_lines[
      grepl(audit_prefix, primary_lines, fixed = TRUE)
    ]
    assert_true(
      length(audit_lines) == 1L,
      paste0(
        label,
        " ",
        method,
        ": primary report must contain exactly one NCO audit line [",
        audit_prefix,
        "]; observed ",
        length(audit_lines),
        "."
      )
    )
    skip_counts <- diagnostics$skip_reason_counts
    if (nrow(skip_counts) > 0L) {
      assert_true(
        grepl("\\(", audit_lines[[1L]], perl = TRUE) &&
          grepl("\\)", audit_lines[[1L]], perl = TRUE),
        paste0(
          label, " ", method,
          ": NCO audit line must list skip-reason counts in parentheses."
        )
      )
      for (index in seq_len(nrow(skip_counts))) {
        token <- sprintf(
          "%s=%d",
          skip_counts$skip_reason[[index]],
          skip_counts$n[[index]]
        )
        assert_true(
          grepl(token, audit_lines[[1L]], fixed = TRUE),
          paste0(
            label,
            " ",
            method,
            ": NCO audit line must include skip-reason count [",
            token,
            "]; observed [",
            audit_lines[[1L]],
            "]."
          )
        )
      }
    }
  }
  invisible(TRUE)
}

assert_primary_unestimable_estimates_table <- function(
    table, direct_message, ps_message, arm_summary, label) {
  assert_true(
    identical(names(table), expected_estimates_columns()) &&
      nrow(table) == 14L,
    paste0(
      label,
      ": unestimable report estimates table must have 26 columns and 14 rows."
    )
  )
  expected_celeb_n <- arm_summary$n_at_risk[
    arm_summary$cohort_definition_id == 1L
  ]
  expected_celeb_ev <- arm_summary$n_events[
    arm_summary$cohort_definition_id == 1L
  ]
  expected_comp_n <- arm_summary$n_at_risk[
    arm_summary$cohort_definition_id == 2L
  ]
  expected_comp_ev <- arm_summary$n_events[
    arm_summary$cohort_definition_id == 2L
  ]
  for (model in c("Adjusted", "Crude")) {
    rows <- table[table$analysis == "primary_on_treatment" &
                     table$model == model, , drop = FALSE]
    assert_true(
      nrow(rows) == 1L &&
        identical(rows$status[[1L]], "UNESTIMABLE") &&
        identical(rows$status_reason[[1L]], direct_message),
      paste0(
        label, " ", model,
        ": direct statistical unestimability must retain UNESTIMABLE status ",
        "and exact status_reason."
      )
    )
    for (column in c(
        "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
        "se_log_hr", "p_value")) {
      assert_scalar_na_real(
        rows[[column]][[1L]],
        paste(label, model, column)
      )
    }
    assert_scalar_count(
      rows$celecoxib_n[[1L]], expected_celeb_n,
      paste(label, model, "celecoxib_n")
    )
    assert_scalar_count(
      rows$celecoxib_events[[1L]], expected_celeb_ev,
      paste(label, model, "celecoxib_events")
    )
    assert_scalar_count(
      rows$comparator_n[[1L]], expected_comp_n,
      paste(label, model, "comparator_n")
    )
    assert_scalar_count(
      rows$comparator_events[[1L]], expected_comp_ev,
      paste(label, model, "comparator_events")
    )
    for (column in c(
        "max_abs_smd_before", "max_abs_smd_after",
        "equipoise_fraction", "ps_auc")) {
      assert_scalar_na_real(
        rows[[column]][[1L]],
        paste(label, model, column, "unestimable balance NA")
      )
    }
  }
  ps_rows <- table[
    table$analysis == "primary_on_treatment" & table$model == "PS-stratified",
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(ps_rows) == 1L &&
      identical(ps_rows$status[[1L]], "UNESTIMABLE") &&
      identical(ps_rows$status_reason[[1L]], ps_message),
    paste0(
      label,
      ": PS-stratified statistical unestimability must retain UNESTIMABLE ",
      "status and exact status_reason."
    )
  )
  for (column in c(
      "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
      "se_log_hr", "p_value")) {
    assert_scalar_na_real(
      ps_rows[[column]][[1L]],
      paste(label, "PS-stratified", column)
    )
  }
  assert_scalar_count(
    ps_rows$celecoxib_n[[1L]], expected_celeb_n,
    paste(label, "PS-stratified celecoxib_n")
  )
  assert_scalar_count(
    ps_rows$celecoxib_events[[1L]], expected_celeb_ev,
    paste(label, "PS-stratified celecoxib_events")
  )
  assert_scalar_count(
    ps_rows$comparator_n[[1L]], expected_comp_n,
    paste(label, "PS-stratified comparator_n")
  )
  assert_scalar_count(
    ps_rows$comparator_events[[1L]], expected_comp_ev,
    paste(label, "PS-stratified comparator_events")
  )
  for (column in c(
      "max_abs_smd_before", "max_abs_smd_after",
      "equipoise_fraction", "ps_auc")) {
    assert_scalar_na_real(
      ps_rows[[column]][[1L]],
      paste(label, "PS-stratified", column, "unestimable balance NA")
    )
  }
  calibrated_rows <- table[
    table$analysis == "primary_on_treatment" &
      table$estimator_type == "calibrated",
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(calibrated_rows) == 2L &&
      setequal(
        calibrated_rows$model,
        c("PS-stratified (calibrated)", "Adjusted (calibrated)")
      ) &&
      all(calibrated_rows$status == "PRIMARY_UNESTIMABLE"),
    paste0(
      label,
      ": both dependent primary calibrations must be reported as ",
      "PRIMARY_UNESTIMABLE."
    )
  )
  expected_reasons <- c(
    "PS-stratified (calibrated)" = ps_message,
    "Adjusted (calibrated)" = direct_message
  )
  for (model in names(expected_reasons)) {
    row <- calibrated_rows[
      calibrated_rows$model == model,
      ,
      drop = FALSE
    ]
    assert_true(
      nrow(row) == 1L &&
        grepl(
          expected_reasons[[model]],
          row$status_reason[[1L]],
          fixed = TRUE
        ),
      paste0(
        label,
        " ",
        model,
        ": PRIMARY_UNESTIMABLE reason must cite the primary status_reason [",
        expected_reasons[[model]],
        "]; observed [",
        row$status_reason[[1L]],
        "]."
      )
    )
    for (column in c(
        "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
        "se_log_hr", "p_value", "null_mean", "null_sd")) {
      assert_scalar_na_real(
        row[[column]][[1L]],
        paste(label, model, column)
      )
    }
    for (column in c(
        "celecoxib_n", "celecoxib_events", "comparator_n",
        "comparator_events")) {
      expected_count <- switch(
        column,
        celecoxib_n = expected_celeb_n,
        celecoxib_events = expected_celeb_ev,
        comparator_n = expected_comp_n,
        comparator_events = expected_comp_ev
      )
      assert_scalar_count(
        row[[column]][[1L]],
        expected_count,
        paste(label, model, column, "copied from primary")
      )
    }
    for (column in c(
        "max_abs_smd_before", "max_abs_smd_after",
        "equipoise_fraction", "ps_auc")) {
      assert_scalar_na_real(
        row[[column]][[1L]],
        paste(label, model, column, "PRIMARY_UNESTIMABLE balance NA")
      )
    }
    for (column in c(
        "n_nco_total", "n_nco_estimable", "n_nco_skipped")) {
      assert_true(
        length(row[[column]]) == 1L && is.na(row[[column]][[1L]]),
        paste0(
          label,
          " ",
          model,
          " ",
          column,
          ": PRIMARY_UNESTIMABLE must record unknown NCO count as NA, ",
          "not a fabricated zero count; observed ",
          as.character(row[[column]][[1L]]),
          "."
        )
      )
    }
  }
  assert_true(
    all(table$status[table$analysis != "primary_on_treatment"] ==
          "UNESTIMABLE"),
    paste0(
      label,
      ": Day-46 and 365-day ITT passes must also report UNESTIMABLE rows ",
      "rather than omitting estimators."
    )
  )
  invisible(TRUE)
}

test_cli_argument_validation <- function(
    scratch_root, out_dir, example_db_path) {
  assert_true(
    exists("parse_fit_outcome_args", envir = cli_env, inherits = FALSE),
    "scripts/fit-nsaid-outcome-models.R must export parse_fit_outcome_args()."
  )
  parse_args <- get("parse_fit_outcome_args", envir = cli_env)
  assert_true(
    is.function(parse_args),
    "parse_fit_outcome_args must be a function."
  )

  if (file.exists(default_cli_db_path) &&
      !dir.exists(default_cli_db_path) &&
      file.access(default_cli_db_path, 4L) == 0L) {
    parsed_default <- parse_args(args = character(0))
    assert_true(
      is.list(parsed_default) &&
        identical(parsed_default$db_path, default_cli_db_path) &&
        is.null(parsed_default$out_csv) &&
        is.null(parsed_default$out_nco_csv) &&
        is.null(parsed_default$out_summary_json),
      "Zero-argument CLI parsing must default to the Stage 7 reference database with no exports."
    )
  } else {
    error <- capture_error(parse_args(args = character(0)))
    assert_true(
      !is.null(error),
      "Zero-argument CLI parsing must validate the missing default reference database."
    )
    observed <- condition_text(error)
    assert_true(
      grepl(default_cli_db_path, observed, fixed = TRUE) &&
        grepl("Usage:", observed, fixed = TRUE),
      paste0(
        "Missing default reference DB error must name the default path and usage; observed: ",
        observed
      )
    )
  }

  parsed_positional <- parse_args(args = example_db_path)
  default_coefficients <- file.path(
    dirname(example_db_path),
    paste0(
      tools::file_path_sans_ext(basename(example_db_path)),
      "-nsaid-model-coefficients.csv"
    )
  )
  assert_true(
    is.list(parsed_positional) &&
      identical(
        normalizePath(parsed_positional$db_path, mustWork = TRUE),
        normalizePath(example_db_path, mustWork = TRUE)
      ) &&
      is.null(parsed_positional$out_csv) &&
      is.null(parsed_positional$out_nco_csv) &&
      is.null(parsed_positional$out_summary_json) &&
      identical(parsed_positional$out_coefficients_csv, default_coefficients),
    "Single positional db_path must parse with all optional exports NULL."
  )
  for (bad_args in list(
      c(example_db_path, "--out-coefficients-csv"),
      c(example_db_path, "--out-coefficients-csv", example_db_path),
      c(example_db_path, "--out-csv", default_coefficients),
      c(
        example_db_path, "--out-coefficients-csv", default_coefficients,
        "--out-coefficients-csv", default_coefficients
      ))) {
    assert_true(
      !is.null(capture_error(parse_args(args = bad_args))),
      "Invalid or colliding coefficient output options must fail."
    )
  }

  flag_csv <- file.path(out_dir, "parse-est.csv")
  flag_nco <- file.path(out_dir, "parse-nco.csv")
  flag_json <- file.path(out_dir, "parse-summary.json")
  flag_csv_equals <- file.path(out_dir, "parse-est-eq.csv")
  flag_nco_equals <- file.path(out_dir, "parse-nco-eq.csv")
  flag_json_equals <- file.path(out_dir, "parse-summary-eq.json")
  flag_coefficients <- file.path(out_dir, "parse-coefficients.csv")
  flag_coefficients_equals <- file.path(out_dir, "parse-coefficients-eq.csv")

  parsed_flags_before <- parse_args(args = c(
    "--out-csv", flag_csv,
    "--out-nco-csv", flag_nco,
    "--out-summary-json", flag_json,
    "--out-coefficients-csv", flag_coefficients,
    example_db_path
  ))
  parsed_flags_after <- parse_args(args = c(
    example_db_path,
    paste0("--out-csv=", flag_csv_equals),
    paste0("--out-nco-csv=", flag_nco_equals),
    paste0("--out-summary-json=", flag_json_equals),
    paste0("--out-coefficients-csv=", flag_coefficients_equals)
  ))
  for (check in list(
      list(
        label = "flags before positional db_path",
        parsed = parsed_flags_before,
        expected_csv = flag_csv,
        expected_nco = flag_nco,
        expected_json = flag_json,
        expected_coefficients = flag_coefficients
      ),
      list(
        label = "equals-form flags after positional db_path",
        parsed = parsed_flags_after,
        expected_csv = flag_csv_equals,
        expected_nco = flag_nco_equals,
        expected_json = flag_json_equals,
        expected_coefficients = flag_coefficients_equals
      ))) {
    expected_db <- normalizePath(example_db_path, mustWork = TRUE)
    parsed <- check$parsed
    assert_true(
      identical(names(parsed), c(
        "db_path", "out_csv", "out_nco_csv", "out_summary_json",
        "out_coefficients_csv"
      )),
      paste0(
        check$label,
        ": parse result must contain db_path, out_csv, out_nco_csv, out_summary_json."
      )
    )
    assert_true(
      identical(normalizePath(parsed$db_path, mustWork = TRUE), expected_db),
      paste0(check$label, ": db_path must be preserved.")
    )
    for (pair in list(
        list(field = "out_csv", expected = check$expected_csv),
        list(field = "out_nco_csv", expected = check$expected_nco),
        list(field = "out_summary_json", expected = check$expected_json),
        list(
          field = "out_coefficients_csv",
          expected = check$expected_coefficients
        ))) {
      assert_true(
        identical(
          normalizePath(parsed[[pair$field]], mustWork = FALSE),
          normalizePath(pair$expected, mustWork = FALSE)
        ),
        paste0(
          check$label,
          ": ",
          pair$field,
          " must resolve to the requested export path."
        )
      )
    }
  }

  expect_cli_parse_error <- function(
      args, pattern, label, mentions = character(0)) {
    error <- capture_error(parse_args(args = args))
    assert_true(
      !is.null(error),
      paste0(label, ": expected argument validation to fail.")
    )
    observed <- condition_text(error)
    assert_true(
      grepl("Usage:", observed, fixed = TRUE),
      paste0(
        label,
        ": argument validation error must include the usage string; observed: ",
        observed
      )
    )
    assert_true(
      grepl(pattern, observed, ignore.case = TRUE, perl = TRUE) &&
        all(vapply(
          mentions,
          function(token) grepl(token, observed, ignore.case = TRUE),
          logical(1)
        )),
      paste0(
        label,
        ": error must match [",
        pattern,
        "]",
        if (length(mentions) > 0L) {
          paste0(" and mention [", paste(mentions, collapse = ", "), "]")
        } else {
          ""
        },
        "; observed: ",
        observed
      )
    )
    invisible(observed)
  }

  expect_cli_parse_error(
    args = 1L,
    pattern = "character",
    label = "non-character args"
  )
  expect_cli_parse_error(
    args = c(example_db_path, NA_character_),
    pattern = "NA|missing|character",
    label = "NA argument token"
  )
  expect_cli_parse_error(
    args = c(example_db_path, "   "),
    pattern = "blank|empty|whitespace",
    label = "blank argument token"
  )
  expect_cli_parse_error(
    args = c("--bogus", example_db_path),
    pattern = "unknown|unrecognized|bogus",
    label = "unknown flag"
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv", flag_csv, "--out-csv", flag_csv),
    pattern = "duplicate|repeated|multiple|only once",
    label = "duplicate --out-csv"
  )
  expect_cli_parse_error(
    args = c("--out-csv"),
    pattern = "missing|value",
    label = "missing flag value at end"
  )
  expect_cli_parse_error(
    args = c("--out-csv", "--out-nco-csv", flag_nco, example_db_path),
    pattern = "missing|value|dash|option|blank",
    label = "separate flag value starting with dash"
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv="),
    pattern = "blank|empty|value",
    label = "blank equals-form flag value"
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv", ""),
    pattern = "blank|empty|value",
    label = "blank separate flag value"
  )
  expect_cli_parse_error(
    args = c(example_db_path, example_db_path),
    pattern = "positional|more than one|expected zero or one|database path",
    label = "more than one positional path"
  )
  missing_db <- file.path(out_dir, "missing.duckdb")
  expect_cli_parse_error(
    args = missing_db,
    pattern = "exist|missing|not found",
    label = "nonexistent db_path",
    mentions = "missing.duckdb"
  )
  expect_cli_parse_error(
    args = out_dir,
    pattern = "directory|regular file",
    label = "directory db_path"
  )
  same_path_variant <- file.path(
    dirname(example_db_path),
    ".",
    basename(example_db_path)
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv", same_path_variant),
    pattern = "same|database|db_path|collid|conflict",
    label = "output path equal to db_path"
  )
  expect_cli_parse_error(
    args = c(
      example_db_path,
      "--out-csv", flag_csv,
      "--out-nco-csv", flag_csv
    ),
    pattern = "collid|same|conflict|duplicate|distinct",
    label = "colliding output paths"
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv", out_dir),
    pattern = "directory|regular file|output",
    label = "output path equal to existing directory"
  )
  missing_parent <- file.path(
    out_dir,
    "does-not-exist",
    "estimates.csv"
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv", missing_parent),
    pattern = "parent|directory|exist",
    label = "nonexistent output parent directory"
  )

  normalized_example_db <- normalizePath(
    example_db_path,
    mustWork = TRUE
  )
  symlink_db_specs <- list(
    list(flag = "--out-csv", name = "symlink-to-db-csv.csv"),
    list(flag = "--out-nco-csv", name = "symlink-to-db-nco.csv"),
    list(flag = "--out-summary-json", name = "symlink-to-db-summary.json"),
    list(flag = "--out-coefficients-csv", name = "symlink-to-db-coef.csv")
  )
  for (spec in symlink_db_specs) {
    link_path <- file.path(out_dir, spec$name)
    assert_true(
      isTRUE(file.symlink(normalized_example_db, link_path)),
      paste0(
        "Could not create output symlink fixture for ",
        spec$flag,
        "."
      )
    )
    expect_cli_parse_error(
      args = c(example_db_path, spec$flag, link_path),
      pattern = "symlink|resolve|same|database|db_path|collid|conflict",
      label = paste("output symlink resolving to db_path via", spec$flag)
    )
  }
  symlink_db_chain_parent <- file.path(
    out_dir,
    "symlink-to-db-chain-parent.duckdb"
  )
  symlink_db_chain_child <- file.path(
    out_dir,
    "symlink-to-db-chain-child.duckdb"
  )
  assert_true(
    isTRUE(file.symlink(
      normalized_example_db,
      symlink_db_chain_parent
    )) &&
      isTRUE(file.symlink(
        symlink_db_chain_parent,
        symlink_db_chain_child
      )),
    "Could not create chained output symlink fixtures to db_path."
  )
  expect_cli_parse_error(
    args = c(example_db_path, "--out-csv", symlink_db_chain_child),
    pattern = "symlink|resolve|same|database|db_path|collid|conflict",
    label = "chained output symlink resolving to db_path"
  )

  symlink_parent_root <- tempfile(
    pattern = "output-symlink-parent-",
    tmpdir = dirname(out_dir)
  )
  assert_true(
    isTRUE(file.symlink(out_dir, symlink_parent_root)),
    "Could not create symlinked output parent directory fixture."
  )
  parent_collision_name <- "symlinked-parent-collision.csv"
  expect_cli_parse_error(
    args = c(
      example_db_path,
      "--out-csv", file.path(out_dir, parent_collision_name),
      "--out-nco-csv", file.path(symlink_parent_root, parent_collision_name)
    ),
    pattern = "collid|conflict|same|distinct|duplicate|resolve",
    label = "output paths colliding through symlinked parent directory"
  )
  symlink_db_parent <- tempfile(
    pattern = "db-dir-symlink-",
    tmpdir = dirname(out_dir)
  )
  assert_true(
    isTRUE(file.symlink(
      normalizePath(dirname(example_db_path), mustWork = TRUE),
      symlink_db_parent
    )),
    "Could not create symlinked parent resolving to db_path."
  )
  expect_cli_parse_error(
    args = c(
      example_db_path,
      "--out-summary-json",
      file.path(symlink_db_parent, basename(example_db_path))
    ),
    pattern = "symlink|resolve|same|database|db_path|collid|conflict",
    label = "output path resolving to db_path through symlinked parent"
  )

  symlink_collision_target <- file.path(
    out_dir,
    "symlink-collision-target.csv"
  )
  writeLines("existing export target", symlink_collision_target)
  symlink_collision_link <- file.path(
    out_dir,
    "symlink-collision-link.csv"
  )
  assert_true(
    isTRUE(file.symlink(symlink_collision_target, symlink_collision_link)),
    "Could not create output symlink collision fixture."
  )
  expect_cli_parse_error(
    args = c(
      example_db_path,
      "--out-csv", symlink_collision_link,
      "--out-nco-csv", symlink_collision_target
    ),
    pattern = "collid|conflict|same|distinct|duplicate|resolve",
    label = "output symlink colliding with its target output path"
  )
  expect_cli_parse_error(
    args = c(
      example_db_path,
      "--out-csv", symlink_collision_target,
      "--out-summary-json", symlink_collision_link
    ),
    pattern = "collid|conflict|same|distinct|duplicate|resolve",
    label = "output path colliding with an earlier output symlink target"
  )

  read_only_dir <- file.path(out_dir, "read-only-parent")
  dir.create(read_only_dir, mode = "0555")
  Sys.chmod(read_only_dir, mode = "0555")
  if (file.access(read_only_dir, 2L) != 0L) {
    expect_cli_parse_error(
      args = c(
        example_db_path,
        "--out-csv", file.path(read_only_dir, "estimates.csv")
      ),
      pattern = "writ|permission|parent|directory",
      label = "unwritable output parent directory"
    )
  }
  Sys.chmod(read_only_dir, mode = "0755")

  if (file.access(example_db_path, 4L) == 0L) {
    unreadable_db <- file.path(out_dir, "unreadable.duckdb")
    file.copy(from = example_db_path, to = unreadable_db)
    Sys.chmod(unreadable_db, mode = "0000")
    if (file.access(unreadable_db, 4L) != 0L) {
      expect_cli_parse_error(
        args = unreadable_db,
        pattern = "read|permission",
        label = "unreadable db_path"
      )
    }
    Sys.chmod(unreadable_db, mode = "0644")
    unlink(unreadable_db)
  }

  invalid_flag <- run_fit_cli(
    args = c("--bogus", example_db_path),
    scratch_root = scratch_root,
    label = "invalid-unknown-flag"
  )
  assert_true(
    !isTRUE(invalid_flag$status == 0L),
    "CLI subprocess must exit non-zero for an unknown flag."
  )
  combined_invalid <- paste(invalid_flag$stdout, invalid_flag$stderr)
  assert_true(
    grepl("Usage:", combined_invalid, fixed = TRUE) &&
      grepl("bogus|unrecognized|unknown", combined_invalid,
            ignore.case = TRUE),
    paste0(
      "CLI subprocess unknown-flag error must show usage and identify the unknown option; observed: ",
      combined_invalid
    )
  )

  missing_value <- run_fit_cli(
    args = c(example_db_path, "--out-csv"),
    scratch_root = scratch_root,
    label = "invalid-missing-value"
  )
  assert_true(
    !isTRUE(missing_value$status == 0L),
    "CLI subprocess must exit non-zero when --out-csv lacks its value."
  )
  combined_missing <- paste(missing_value$stdout, missing_value$stderr)
  assert_true(
    grepl("Usage:", combined_missing, fixed = TRUE) &&
      grepl("out-csv|value|missing", combined_missing, ignore.case = TRUE),
    paste0(
      "CLI subprocess missing-value error must show usage and identify the flag; observed: ",
      combined_missing
    )
  )
  invisible(TRUE)
}

test_unestimability_and_integrity <- function(
    scratch_root, fixture_dir, rich_db_path, graph, proxy_settings) {
  real_analysis_env <- get(
    ".cli_load_analysis_env",
    envir = cli_env,
    inherits = FALSE
  )
  assert_true(
    is.function(real_analysis_env),
    "scripts/fit-nsaid-outcome-models.R must export .cli_load_analysis_env()."
  )
  analysis_env <- real_analysis_env()
  assert_true(
    is.environment(analysis_env),
    ".cli_load_analysis_env() must return an environment."
  )

  stat_direct_message <- paste0(
    "Binary Capr covariate for term 'prior_gi_bleed' ",
    "(node 'prior_gi_bleed', covariateId 4990) has no recorded GI bleeding ",
    "events in level 1; the adjustment term is unestimable ",
    "(monotone likelihood / separation)."
  )
  stat_ps_message <- paste0(
    "Arm 'non_selective_nsaid' (cohort_definition_id 2) has no recorded GI ",
    "bleeding events; the propensity-score and Cox models are unestimable."
  )
  forbidden_instrument_message <- paste0(
    "Forbidden care-site/provider instrument covariate detected in ",
    "cohort_method_data$covariateRef: covariateId 9001, analysisId 12, ",
    "conceptId 0, covariateName 'Care site' (analysisId 12 is the care-site ",
    "ID instrument analysis). Care-site/provider covariates are instruments ",
    "(analysisId 12) and are forbidden in the propensity-score model."
  )
  forbidden_exposure_message <- paste0(
    "Forbidden study NSAID exposure covariate detected in ",
    "cohort_method_data$covariateRef: covariateId 9002, analysisId 3, ",
    "conceptId 1112807, covariateName 'Celecoxib' (conceptId 1112807 is a ",
    "study NSAID ingredient or descendant). Study NSAIDs (celecoxib, ",
    "diclofenac, naproxen, ibuprofen) and their descendants are forbidden."
  )
  direct_reference_message <- paste0(
    "Adjusted Cox model Cyclops treatment log HR 0.5 disagrees with the ",
    "independent Breslow reference 0.6 (difference 0.1, tolerance 1e-6)."
  )
  ps_reference_message <- paste0(
    "PS-stratified Cox model treatment log HR 0.5 disagrees with the ",
    "independent stratified Breslow reference 0.6 (difference 0.1, ",
    "tolerance 1e-6)."
  )
  direct_verification_message <- paste0(
    "Adjusted Cox model outcomeModelLogLikelihood must be one finite numeric ",
    "value during reference verification."
  )
  structural_message <- paste0(
    "Arm 'celecoxib' (cohort_definition_id 1) has 64 population rows at risk ",
    "but arm_summary n_at_risk is 63."
  )
  missing_table_message <- paste0(
    "Required input table(s) are missing (do not exist): ",
    "results.cohort_on_treatment."
  )
  direct_arm_no_events_message <- paste0(
    "Arm 'celecoxib' (cohort_definition_id 1) has no recorded GI bleeding ",
    "events; the Cox model is unestimable."
  )
  direct_arm_no_at_risk_message <- paste0(
    "Arm 'celecoxib' (cohort_definition_id 1) has no subjects at risk; the ",
    "Cox model is unestimable."
  )
  direct_age_variation_message <- paste0(
    "Age covariate 1002 has no variation in the population; the age ",
    "adjustment term is degenerate and unestimable."
  )
  direct_breslow_failure_message <- paste0(
    "Adjusted Cox model failed independent Breslow finite-MLE validation: ",
    "risk-set separation / monotone likelihood / non-convergence / singular ",
    "information; the fit is unidentifiable or has no finite maximum. ",
    "Captured: warning."
  )
  direct_primary_stationarity_message <- paste0(
    "Adjusted Cox model failed independent Breslow stationarity check: ",
    "max |score| 1 exceeds tolerance 0.1 at beta (treatment=0.1); the fit ",
    "is unidentifiable or has no finite maximum."
  )
  ps_primary_stationarity_message <- paste0(
    "PS-stratified stratified Cox reference failed independent Breslow ",
    "stationarity check: |score| 1 exceeds tolerance 0.1 at treatment ",
    "coefficient 0.2."
  )
  direct_singular_info_message <- paste0(
    "Adjusted Cox model event risk-set information (beta = 0) is not ",
    "positive definite / is ill-conditioned in the event risk sets ",
    "(minimum eigenvalue 0, maximum eigenvalue 1, ratio 0; required ",
    "minimum > 1e-08 and ratio > 1e-08). Weakly identified or collinear ",
    "term(s): prior_gi_bleed."
  )
  direct_nonfinite_info_message <- paste0(
    "Adjusted Cox model event risk-set information (beta = 0) is non-finite; ",
    "the Cox model term(s) [treatment] are unidentifiable in the event ",
    "risk sets."
  )
  direct_nonfinite_loglik_message <- paste0(
    "Adjusted Cox model independent Breslow reference produced a ",
    "non-finite log-likelihood."
  )
  ps_collapsed_stratum_message <- paste0(
    "Propensity-score stratification collapsed to 1 stratum; at least 2 ",
    "strata are required for the primary PS-stratified analysis."
  )
  ps_error_message <- paste0(
    "Propensity-score fit did not succeed: attr(ps, 'metaData')$psError is ",
    "'1', expected 'OK'."
  )
  ps_no_informative_stratum_message <- paste0(
    "PS-stratified stratified Cox reference has no informative stratum ",
    "containing both treatment arms and at least one event; the model is ",
    "unestimable."
  )
  ps_separation_message <- paste0(
    "PS-stratified stratified Cox reference survival::coxph() failed or ",
    "emitted warning(s) (separation / monotone likelihood / ",
    "non-convergence / singular information); captured: warning."
  )
  ps_fisher_message <- paste0(
    "PS-stratified stratified Cox reference observed Fisher information 0 ",
    "must be finite and strictly greater than 1e-6 (separation / singular ",
    "information)."
  )
  ps_nonfinite_coxph_loglik_message <- paste0(
    "PS-stratified stratified Cox reference survival::coxph() produced a ",
    "non-finite log-likelihood."
  )
  ps_nonfinite_breslow_loglik_message <- paste0(
    "PS-stratified stratified Cox reference independent Breslow evaluation ",
    "produced non-finite log-likelihood, score, or observed Fisher ",
    "information."
  )
  matched_nonfinite_coxph_inner <- paste0(
    "PS-matched stratified Cox reference survival::coxph() produced a ",
    "non-finite log-likelihood."
  )
  matched_nonfinite_breslow_inner <- paste0(
    "PS-matched stratified Cox reference independent Breslow evaluation ",
    "produced non-finite log-likelihood, score, or observed Fisher ",
    "information."
  )
  hidden_matched_integrity_reason <- paste0(
    "matched_verification_failed: PS-matched Cox model treatment log HR ",
    "0.5 disagrees with the independent stratified Breslow reference 0.6 ",
    "(difference 0.1, tolerance 1e-6)."
  )
  ps_arm_no_events_message <- paste0(
    "Arm 'celecoxib' (cohort_definition_id 1) has no recorded GI bleeding ",
    "events; the propensity-score and Cox models are unestimable."
  )
  ps_arm_no_at_risk_message <- paste0(
    "Arm 'celecoxib' (cohort_definition_id 1) has no subjects at risk; the ",
    "propensity-score and Cox models are unestimable."
  )
  ps_wrapper_separation_message <- paste0(
    "PS-stratified Cox outcome model fitting failed: separation detected ",
    "in stratum 1."
  )
  ps_wrapper_status_message <- paste0(
    "PS-matched Cox model did not return status 'OK'; status was ",
    "'SEPARATED'."
  )
  direct_nuisance_profile_message <- paste0(
    "Adjusted lower 95% profile CI nuisance Cox model failed independent ",
    "Breslow finite-MLE validation: risk-set separation / monotone ",
    "likelihood / non-convergence / singular information; the fit is ",
    "unidentifiable or has no finite maximum. Captured: warning."
  )
  direct_nuisance_stationarity_message <- paste0(
    "Adjusted lower 95% profile CI nuisance Cox model failed independent ",
    "Breslow stationarity check: max |score| 1 exceeds tolerance 0.1 at ",
    "beta (treatment=0.1); the fit is unidentifiable or has no finite ",
    "maximum."
  )
  direct_nuisance_nonfinite_loglik_message <- paste0(
    "Adjusted lower 95% profile CI nuisance Cox model independent Breslow ",
    "reference produced a non-finite log-likelihood."
  )
  direct_cyclops_fisher_message <- paste0(
    "Adjusted Cyclops fit observed Fisher information is not positive ",
    "definite / is ill-conditioned in the event risk sets (minimum ",
    "eigenvalue 0, maximum eigenvalue 1, ratio 0; required minimum > ",
    "1e-06 and ratio > 1e-06). Weakly identified or collinear term(s): ",
    "prior_gi_bleed."
  )
  direct_profile_cutoff_message <- paste0(
    "Adjusted Cox model lower 95% profile-likelihood CI bound 0.1 failed ",
    "the independent Breslow profile-likelihood cutoff check: observed ",
    "log-likelihood drop 2.0, expected 1.9207 (tolerance 0.005)."
  )
  ps_profile_cutoff_message <- paste0(
    "PS-stratified Cox model lower 95% profile-likelihood CI bound 0.1 ",
    "failed the independent stratified Breslow cutoff check: observed ",
    "log-likelihood drop 2.0, expected 1.9207 (tolerance 0.005)."
  )
  cleanup_message <- paste0(
    "Ephemeral NCO staging table cleanup failed: could not drop table ",
    "results.dag_nco_outcomes_abc123."
  )
  parity_message <- paste0(
    "Population parity failed: duplicate person_id 1."
  )
  direct_wrapper_failure_message <- paste0(
    "Adjusted Cox outcome model fitting failed: unexpected internal error."
  )
  ps_wrapper_generic_message <- paste0(
    "PS-stratified Cox outcome model fitting failed: unexpected internal ",
    "error."
  )
  ps_createps_generic_message <- paste0(
    "Propensity-score fitting (CohortMethod::createPs) failed: unexpected ",
    "internal error."
  )
  ps_createps_connection_message <- paste0(
    "Propensity-score fitting (CohortMethod::createPs) failed: database ",
    "connection lost."
  )
  ps_poor_blr_step_message <- paste0(
    "Propensity-score fitting (CohortMethod::createPs) failed: ",
    "POOR_BLR_STEP"
  )
  ps_poor_blr_step_suffix_message <- paste0(
    ps_poor_blr_step_message,
    ": unexpected internal error"
  )
  ps_poor_blr_step_extra_token_message <- paste0(
    "Propensity-score fitting (CohortMethod::createPs) failed: ",
    "POOR_BLR_STEP_EXTRA"
  )
  ps_poor_blr_step_wrapped_message <- paste0(
    "Wrapped failure: ",
    ps_poor_blr_step_message
  )
  ps_poor_blr_step_with_db_message <- paste0(
    ps_poor_blr_step_message,
    "; database connection lost"
  )

  assert_true(
    exists(".cli_is_direct_unestimability_error", envir = cli_env,
           inherits = FALSE) &&
      exists(".cli_is_ps_unestimability_error", envir = cli_env,
             inherits = FALSE),
    "CLI must define .cli_is_direct_unestimability_error() and .cli_is_ps_unestimability_error()."
  )
  is_direct_unestimable <- get(
    ".cli_is_direct_unestimability_error",
    envir = cli_env
  )
  is_ps_unestimable <- get(
    ".cli_is_ps_unestimability_error",
    envir = cli_env
  )
  positive_direct_messages <- c(
    stat_direct_message,
    direct_arm_no_events_message,
    direct_arm_no_at_risk_message,
    direct_age_variation_message,
    direct_breslow_failure_message,
    direct_primary_stationarity_message,
    direct_singular_info_message,
    direct_nonfinite_info_message,
    direct_nonfinite_loglik_message
  )
  for (message in positive_direct_messages) {
    assert_true(
      isTRUE(is_direct_unestimable(message)),
      paste0(
        "Statistical direct unestimability message must be classified as ",
        "unestimable: ",
        message
      )
    )
  }
  positive_ps_messages <- c(
    stat_ps_message,
    ps_arm_no_events_message,
    ps_arm_no_at_risk_message,
    ps_error_message,
    ps_collapsed_stratum_message,
    ps_no_informative_stratum_message,
    ps_primary_stationarity_message,
    ps_separation_message,
    ps_fisher_message,
    ps_nonfinite_coxph_loglik_message,
    ps_nonfinite_breslow_loglik_message,
    ps_poor_blr_step_message
  )
  for (message in positive_ps_messages) {
    assert_true(
      isTRUE(is_ps_unestimable(message)),
      paste0(
        "Statistical PS unestimability message must be classified as ",
        "unestimable: ",
        message
      )
    )
  }
  integrity_messages <- c(
    forbidden_instrument_message,
    forbidden_exposure_message,
    direct_reference_message,
    ps_reference_message,
    direct_verification_message,
    direct_nuisance_profile_message,
    direct_nuisance_stationarity_message,
    direct_nuisance_nonfinite_loglik_message,
    direct_cyclops_fisher_message,
    direct_profile_cutoff_message,
    ps_profile_cutoff_message,
    direct_wrapper_failure_message,
    ps_wrapper_generic_message,
    ps_wrapper_separation_message,
    ps_wrapper_status_message,
    ps_createps_generic_message,
    ps_createps_connection_message,
    ps_poor_blr_step_suffix_message,
    ps_poor_blr_step_extra_token_message,
    ps_poor_blr_step_wrapped_message,
    ps_poor_blr_step_with_db_message,
    structural_message,
    parity_message,
    missing_table_message,
    cleanup_message
  )
  for (integrity_message in integrity_messages) {
    assert_true(
      !isTRUE(is_direct_unestimable(integrity_message)) &&
        !isTRUE(is_ps_unestimable(integrity_message)),
      paste0(
        "Fatal/integrity or non-statistical failure must never be ",
        "classified as statistical unestimability: ",
        integrity_message
      )
    )
  }
  assert_true(
    exists(".cli_is_genuine_matched_unestimable_reason", envir = cli_env,
           inherits = FALSE),
    "CLI must define .cli_is_genuine_matched_unestimable_reason()."
  )
  is_genuine_matched_unestimable <- get(
    ".cli_is_genuine_matched_unestimable_reason",
    envir = cli_env
  )
  for (matched_inner in c(
      matched_nonfinite_coxph_inner,
      matched_nonfinite_breslow_inner)) {
    matched_reason <- paste0(
      "matched_verification_failed: ",
      matched_inner
    )
    assert_true(
      isTRUE(is_genuine_matched_unestimable(
        matched_reason
      )),
      paste0(
        "Exact matched non-finite log-likelihood failure must classify as ",
        "genuine statistical matched unestimability: ",
        matched_reason
      )
    )
  }
  assert_true(
    !isTRUE(is_ps_unestimable(matched_nonfinite_coxph_inner)) &&
      !isTRUE(is_ps_unestimable(matched_nonfinite_breslow_inner)) &&
      !isTRUE(is_direct_unestimable(matched_nonfinite_breslow_inner)),
    paste0(
      "Matched non-finite log-likelihood messages must not be classified ",
      "as primary direct or primary PS-stratified unestimability."
    )
  )
  assert_true(
    !isTRUE(is_genuine_matched_unestimable(
      paste0("matched_verification_failed: ", ps_nonfinite_coxph_loglik_message)
    )),
    "Primary PS-stratified non-finite log-likelihood message must not classify as matched unestimability."
  )

  arm_summary <- data.frame(
    cohort_definition_id = c(1L, 2L),
    arm = c("celecoxib", "non_selective_nsaid"),
    n_prepared = c(70L, 70L),
    n_ingested = c(70L, 70L),
    n_zero_days_at_risk = c(2L, 2L),
    n_excluded_early_bleed = c(2L, 2L),
    n_excluded_short_follow_up = c(2L, 2L),
    n_at_risk = c(64L, 64L),
    n_events = c(31L, 20L),
    n_prior_gi_bleed_at_risk = c(10L, 10L),
    stringsAsFactors = FALSE
  )
  fake_population <- data.frame(
    rowId = seq_len(128L),
    treatment = c(rep(1L, 64L), rep(0L, 64L)),
    outcomeCount = c(
      rep(1L, 31L),
      rep(0L, 33L),
      rep(1L, 20L),
      rep(0L, 44L)
    ),
    survivalTime = rep(10, 128L),
    stringsAsFactors = FALSE
  )
  attr(fake_population, "metaData") <- list()
  fake_study <- list(
    arm_summary = arm_summary,
    population = fake_population,
    canonical = fake_population,
    zero_days_at_risk = data.frame(),
    excluded_before_risk_start = data.frame(),
    follow_up_mode = "on_treatment",
    risk_window_start = 1L
  )

  make_direct_analysis <- function(message) {
    environment <- new.env(parent = emptyenv())
    environment$fit_nsaid_outcome_models <- function(study) {
      stop(message, call. = FALSE)
    }
    environment
  }
  make_ps_analysis <- function(message) {
    environment <- new.env(parent = emptyenv())
    environment$fit_nsaid_ps_proxy_models <- function(
        study, number_of_strata = 5L, include_matched = TRUE, seed = 42L) {
      stop(message, call. = FALSE)
    }
    environment
  }

  assert_true(
    exists(".cli_run_direct_models", envir = cli_env, inherits = FALSE) &&
      exists(".cli_run_ps_models", envir = cli_env, inherits = FALSE),
    "CLI must define .cli_run_direct_models() and .cli_run_ps_models()."
  )
  run_direct <- get(".cli_run_direct_models", envir = cli_env)
  run_ps <- get(".cli_run_ps_models", envir = cli_env)

  direct_error_result <- run_direct(
    analysis = make_direct_analysis(stat_direct_message),
    study = fake_study
  )
  direct_error_estimates <- extract_cli_estimates(
    direct_error_result,
    "direct unestimability"
  )
  assert_true(
    nrow(direct_error_estimates) == 2L &&
      setequal(direct_error_estimates$model, c("Adjusted", "Crude")) &&
      all(direct_error_estimates$status == "UNESTIMABLE") &&
      all(direct_error_estimates$status_reason == stat_direct_message),
    paste0(
      ".cli_run_direct_models() must record both Adjusted and Crude as ",
      "UNESTIMABLE with the exact status_reason on statistical ",
      "unestimability."
    )
  )
  for (index in seq_len(nrow(direct_error_estimates))) {
    row <- direct_error_estimates[index, , drop = FALSE]
    for (column in c(
        "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
        "se_log_hr")) {
      assert_scalar_na_real(
        row[[column]][[1L]],
        paste("direct unestimable", row$model[[1L]], column)
      )
    }
    assert_scalar_count(
      row$celecoxib_n[[1L]], 64L,
      paste("direct unestimable", row$model[[1L]], "celecoxib_n")
    )
    assert_scalar_count(
      row$celecoxib_events[[1L]], 31L,
      paste("direct unestimable", row$model[[1L]], "celecoxib_events")
    )
    assert_scalar_count(
      row$comparator_n[[1L]], 64L,
      paste("direct unestimable", row$model[[1L]], "comparator_n")
    )
    assert_scalar_count(
      row$comparator_events[[1L]], 20L,
      paste("direct unestimable", row$model[[1L]], "comparator_events")
    )
  }
  assert_no_live_handles(
    direct_error_result,
    "direct unestimability helper result"
  )
  for (message in positive_direct_messages) {
    result <- run_direct(
      analysis = make_direct_analysis(message),
      study = fake_study
    )
    estimates <- extract_cli_estimates(result, "direct positive allowlist")
    assert_true(
      nrow(estimates) == 2L &&
        all(estimates$status == "UNESTIMABLE") &&
        all(estimates$status_reason == message),
      paste0(
        ".cli_run_direct_models() must convert allowlisted statistical ",
        "failure into Adjusted/Crude UNESTIMABLE rows with exact reason: ",
        message
      )
    )
  }

  ps_error_result <- run_ps(
    analysis = make_ps_analysis(stat_ps_message),
    study = fake_study,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L
  )
  ps_error_estimates <- extract_cli_estimates(
    ps_error_result,
    "PS unestimability"
  )
  assert_true(
    nrow(ps_error_estimates) == 2L &&
      setequal(
        ps_error_estimates$model,
        c("PS-stratified", "PS-matched")
      ) &&
      all(ps_error_estimates$status == "UNESTIMABLE") &&
      all(!is.na(ps_error_estimates$status_reason)) &&
      all(nzchar(trimws(ps_error_estimates$status_reason))),
    paste0(
      ".cli_run_ps_models() must record PS-stratified and PS-matched as ",
      "UNESTIMABLE with explicit status reasons on statistical ",
      "unestimability."
    )
  )
  ps_primary_row <- find_single_row(
    ps_error_estimates,
    ps_error_estimates$model == "PS-stratified",
    "PS unestimability PS-stratified"
  )
  assert_scalar_character(
    ps_primary_row$status_reason[[1L]], stat_ps_message,
    "PS unestimability exact status_reason"
  )
  for (column in c(
      "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
      "se_log_hr")) {
    assert_scalar_na_real(
      ps_primary_row[[column]][[1L]],
      paste("PS unestimable PS-stratified", column)
    )
  }
  assert_no_live_handles(ps_error_result, "PS unestimability helper result")
  for (message in positive_ps_messages) {
    result <- run_ps(
      analysis = make_ps_analysis(message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    )
    estimates <- extract_cli_estimates(result, "PS positive allowlist")
    assert_true(
      nrow(estimates) == 2L &&
        setequal(estimates$model, c("PS-stratified", "PS-matched")) &&
        all(estimates$status == "UNESTIMABLE") &&
        all(estimates$status_reason == message),
      paste0(
        ".cli_run_ps_models() must convert allowlisted statistical failure ",
        "into UNESTIMABLE rows with exact reason: ",
        message
      )
    )
  }

  poor_blr_step_result <- run_ps(
    analysis = make_ps_analysis(ps_poor_blr_step_message),
    study = fake_study,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L
  )
  poor_blr_step_estimates <- extract_cli_estimates(
    poor_blr_step_result,
    "POOR_BLR_STEP PS unestimability"
  )
  assert_true(
    nrow(poor_blr_step_estimates) == 2L &&
      setequal(
        poor_blr_step_estimates$model,
        c("PS-stratified", "PS-matched")
      ) &&
      all(poor_blr_step_estimates$status == "UNESTIMABLE") &&
      all(
        poor_blr_step_estimates$status_reason ==
          ps_poor_blr_step_message
      ),
    paste0(
      ".cli_run_ps_models() must preserve exact POOR_BLR_STEP reason ",
      "across PS-stratified and PS-matched UNESTIMABLE rows."
    )
  )
  for (index in seq_len(nrow(poor_blr_step_estimates))) {
    row <- poor_blr_step_estimates[index, , drop = FALSE]
    for (column in c(
        "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
        "se_log_hr")) {
      assert_scalar_na_real(
        row[[column]][[1L]],
        paste("POOR_BLR_STEP", row$model[[1L]], column)
      )
    }
    assert_scalar_count(
      row$celecoxib_n[[1L]], 64L,
      paste("POOR_BLR_STEP", row$model[[1L]], "celecoxib_n")
    )
    assert_scalar_count(
      row$celecoxib_events[[1L]], 31L,
      paste("POOR_BLR_STEP", row$model[[1L]], "celecoxib_events")
    )
    assert_scalar_count(
      row$comparator_n[[1L]], 64L,
      paste("POOR_BLR_STEP", row$model[[1L]], "comparator_n")
    )
    assert_scalar_count(
      row$comparator_events[[1L]], 20L,
      paste("POOR_BLR_STEP", row$model[[1L]], "comparator_events")
    )
  }
  assert_true(
    identical(
      poor_blr_step_result$ps_diagnostics$status,
      "UNESTIMABLE"
    ) &&
      identical(
        poor_blr_step_result$ps_diagnostics$status_reason,
        ps_poor_blr_step_message
      ) &&
      identical(
        poor_blr_step_result$matched_diagnostics$status,
        "UNESTIMABLE"
      ) &&
      identical(
        poor_blr_step_result$matched_diagnostics$reason,
        ps_poor_blr_step_message
      ),
    paste0(
      ".cli_run_ps_models() must preserve exact POOR_BLR_STEP failure ",
      "in PS and matched diagnostics."
    )
  )
  assert_no_live_handles(
    poor_blr_step_result,
    "POOR_BLR_STEP PS unestimability result"
  )

  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(forbidden_instrument_message),
      study = fake_study
    ),
    expected_message = "Forbidden care-site/provider instrument covariate",
    label = "Direct helper must rethrow forbidden care-site instrument error"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(forbidden_exposure_message),
      study = fake_study
    ),
    expected_message = "Forbidden study NSAID exposure covariate",
    label = "Direct helper must rethrow forbidden exposure error"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_reference_message),
      study = fake_study
    ),
    expected_message = "disagrees with the independent Breslow reference",
    label = "Direct helper must rethrow reference-verification disagreement"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(structural_message),
      study = fake_study
    ),
    expected_message = "arm_summary n_at_risk is 63",
    label = "Direct helper must rethrow structural/parity error"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(forbidden_exposure_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "Forbidden study NSAID exposure covariate",
    label = "PS helper must rethrow forbidden exposure error"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_reference_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "disagrees with the independent stratified Breslow reference",
    label = "PS helper must rethrow reference-verification disagreement"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_nuisance_profile_message),
      study = fake_study
    ),
    expected_message = "95% profile CI nuisance Cox model failed independent Breslow",
    label = "Direct helper must rethrow nuisance profile reference failure"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_nuisance_stationarity_message),
      study = fake_study
    ),
    expected_message = "nuisance Cox model failed independent Breslow stationarity",
    label = "Direct helper must rethrow nuisance profile stationarity failure"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_nuisance_nonfinite_loglik_message),
      study = fake_study
    ),
    expected_message = "nuisance Cox model independent Breslow reference produced a non-finite log-likelihood",
    label = "Direct helper must rethrow nuisance non-finite log-likelihood failure"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_cyclops_fisher_message),
      study = fake_study
    ),
    expected_message = "Adjusted Cyclops fit observed Fisher information",
    label = "Direct helper must rethrow Cyclops reference Fisher failure"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_profile_cutoff_message),
      study = fake_study
    ),
    expected_message = "profile-likelihood cutoff check",
    label = "Direct helper must rethrow profile-likelihood cutoff failure"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(cleanup_message),
      study = fake_study
    ),
    expected_message = "staging table cleanup failed",
    label = "Direct helper must rethrow staging cleanup failure"
  )
  expect_rethrown(
    expression = run_direct(
      analysis = make_direct_analysis(direct_wrapper_failure_message),
      study = fake_study
    ),
    expected_message = "unexpected internal error",
    label = "Direct helper must rethrow generic fitting failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_profile_cutoff_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "independent stratified Breslow cutoff check",
    label = "PS helper must rethrow profile-likelihood cutoff failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(cleanup_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "staging table cleanup failed",
    label = "PS helper must rethrow staging cleanup failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_wrapper_generic_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "unexpected internal error",
    label = "PS helper must rethrow generic fitOutcomeModel failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_wrapper_separation_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "separation detected in stratum 1",
    label = "PS helper must not blanket-classify generic wrapper separation failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_wrapper_status_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "did not return status 'OK'",
    label = "PS helper must not blanket-classify generic wrapper status failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_createps_generic_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "createPs) failed: unexpected internal error",
    label = "PS helper must rethrow generic createPs failure"
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(ps_createps_connection_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "database connection lost",
    label = "PS helper must rethrow database-related createPs failure"
  )
  for (spec in list(
      list(
        label = "POOR_BLR_STEP with trailing wrapped detail",
        message = ps_poor_blr_step_suffix_message
      ),
      list(
        label = "POOR_BLR_STEP with extra token",
        message = ps_poor_blr_step_extra_token_message
      ),
      list(
        label = "wrapped prefix before POOR_BLR_STEP",
        message = ps_poor_blr_step_wrapped_message
      ),
      list(
        label = "POOR_BLR_STEP combined with database failure",
        message = ps_poor_blr_step_with_db_message
      ))) {
    expect_rethrown(
      expression = run_ps(
        analysis = make_ps_analysis(spec$message),
        study = fake_study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      ),
      expected_message = spec$message,
      label = paste0(
        "PS helper must rethrow nearby non-exact failure: ",
        spec$label
      )
    )
  }
  expect_rethrown(
    expression = run_ps(
      analysis = make_ps_analysis(parity_message),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "Population parity failed",
    label = "PS helper must rethrow population parity error"
  )

  # Matching verification disagreements are integrity failures and must not be
  # silently swallowed as UNESTIMABLE. Genuine statistical matching
  # unestimability remains explicit and heavy matched tables are stripped.
  make_matched_analysis <- function(
      matched_reason, diagnostic_reason = matched_reason) {
    environment <- new.env(parent = emptyenv())
    environment$fit_nsaid_ps_proxy_models <- function(
        study, number_of_strata = 5L, include_matched = TRUE, seed = 42L) {
      estimates <- data.frame(
        model = c("PS-stratified", "PS-matched"),
        status = c("OK", "UNESTIMABLE"),
        status_reason = c(NA_character_, matched_reason),
        follow_up_mode = "on_treatment",
        risk_window_start = 1L,
        hazard_ratio = c(1.1, NA_real_),
        ci_95_lower = c(1.0, NA_real_),
        ci_95_upper = c(1.2, NA_real_),
        log_hr = c(0.1, NA_real_),
        se_log_hr = c(0.05, NA_real_),
        celecoxib_n = c(64L, 40L),
        celecoxib_events = c(31L, 12L),
        comparator_n = c(64L, 40L),
        comparator_events = c(20L, 8L),
        max_abs_smd_before = c(0.2, 0.15),
        max_abs_smd_after = c(0.1, 0.05),
        equipoise_fraction = c(0.6, 0.55),
        stringsAsFactors = FALSE
      )
      list(
        estimates = estimates,
        stratum_assignments = data.frame(person_id = "1", treatment = 1L),
        ps_diagnostics = list(ps_auc = 0.75),
        matched_diagnostics = list(
          status = "UNESTIMABLE",
          reason = diagnostic_reason,
          max_abs_smd_before = 0.15,
          max_abs_smd_after = 0.05,
          matched_population = data.frame(rowId = 1L),
          balance_matched = data.frame(covariateId = 1L)
        )
      )
    }
    environment
  }
  matched_disagreement_inner <- paste0(
    "PS-matched Cox model treatment log HR 0.5 disagrees with the ",
    "independent stratified Breslow reference 0.6 (difference 0.1, ",
    "tolerance 1e-6)."
  )
  matched_disagreement_reason <- paste0(
    "matched_verification_failed: ",
    matched_disagreement_inner
  )
  matched_statistical_inner <- paste0(
    "PS-matched stratified Cox reference survival::coxph() failed or ",
    "emitted warning(s) (separation / monotone likelihood / ",
    "non-convergence / singular information); captured: warning."
  )
  matched_statistical_reason <- paste0(
    "matched_verification_failed: ",
    matched_statistical_inner
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_matched_analysis(matched_disagreement_reason),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "must not be swallowed",
    label = paste0(
      "Matching verification disagreement must rethrow rather than be ",
      "silently reported as UNESTIMABLE"
    )
  )
  expect_rethrown(
    expression = run_ps(
      analysis = make_matched_analysis(
        matched_reason = "no_matched_subjects",
        diagnostic_reason = matched_disagreement_reason
      ),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    ),
    expected_message = "must not be swallowed",
    label = paste0(
      "Matched diagnostics reference disagreement must rethrow even when ",
      "the estimate row reports a genuine matching reason"
    )
  )
  matched_analysis <- make_matched_analysis(matched_statistical_reason)
  matched_result <- run_ps(
    analysis = matched_analysis,
    study = fake_study,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L
  )
  matched_estimates <- extract_cli_estimates(
    matched_result,
    "matching verification statistical failure"
  )
  matched_row <- find_single_row(
    matched_estimates,
    matched_estimates$model == "PS-matched",
    "matching verification statistical failure PS-matched"
  )
  stratified_row <- find_single_row(
    matched_estimates,
    matched_estimates$model == "PS-stratified",
    "matching verification statistical failure PS-stratified"
  )
  assert_true(
    identical(stratified_row$status[[1L]], "OK") &&
      identical(matched_row$status[[1L]], "UNESTIMABLE") &&
      identical(matched_row$status_reason[[1L]], matched_statistical_reason) &&
      identical(matched_result$matched_diagnostics$status, "UNESTIMABLE") &&
      identical(
        matched_result$matched_diagnostics$reason,
        matched_statistical_reason
      ) &&
      is.null(matched_result$matched_diagnostics$matched_population) &&
      is.null(matched_result$matched_diagnostics$balance_matched),
    paste0(
      "Genuine statistical matching verification failure must stay ",
      "explicitly UNESTIMABLE with reason preserved, and ",
      "matched_population/balance_matched must be stripped."
    )
  )
  assert_no_live_handles(
    matched_result,
    "matching verification statistical failure result"
  )

  make_valid_matched_population <- function() {
    data.frame(
      rowId = 1:6,
      treatment = c(1L, 1L, 0L, 0L, 0L, 0L),
      outcomeCount = c(1L, 0L, 1L, 0L, 0L, 0L),
      stratumId = c(1L, 1L, 1L, 1L, 2L, 2L),
      stringsAsFactors = FALSE
    )
  }
  make_valid_ps_estimates <- function(
      matched_status = "OK",
      matched_reason = NA_character_,
      matched_population = NULL,
      matched_smd = c(0.2, 0.1)) {
    matched_ok <- identical(matched_status, "OK")
    if (is.data.frame(matched_population) &&
        nrow(matched_population) > 0L) {
      treatment <- matched_population$treatment
      outcome <- matched_population$outcomeCount
      counts <- c(
        as.integer(sum(treatment == 1)),
        as.integer(sum(outcome[treatment == 1] == 1)),
        as.integer(sum(treatment == 0)),
        as.integer(sum(outcome[treatment == 0] == 1))
      )
    } else {
      counts <- c(0L, 0L, 0L, 0L)
    }
    data.frame(
      model = c("PS-stratified", "PS-matched"),
      status = c("OK", matched_status),
      status_reason = c(
        NA_character_,
        if (matched_ok) NA_character_ else matched_reason
      ),
      follow_up_mode = rep("on_treatment", 2L),
      risk_window_start = rep(1L, 2L),
      hazard_ratio = c(1.1, if (matched_ok) 1.2 else NA_real_),
      ci_95_lower = c(1.0, if (matched_ok) 1.1 else NA_real_),
      ci_95_upper = c(1.2, if (matched_ok) 1.4 else NA_real_),
      log_hr = c(0.0953, if (matched_ok) 0.1823 else NA_real_),
      se_log_hr = c(0.05, if (matched_ok) 0.06 else NA_real_),
      celecoxib_n = c(64L, counts[[1L]]),
      celecoxib_events = c(31L, counts[[2L]]),
      comparator_n = c(64L, counts[[3L]]),
      comparator_events = c(20L, counts[[4L]]),
      max_abs_smd_before = c(0.2, matched_smd[[1L]]),
      max_abs_smd_after = c(0.1, matched_smd[[2L]]),
      equipoise_fraction = c(0.6, 0.55),
      stringsAsFactors = FALSE
    )
  }
  make_valid_matched_diagnostics <- function(
      status,
      reason = NA_character_,
      matched_population = NULL,
      balance_matched = NULL,
      counts = rep(NA_integer_, 5L),
      smd = c(NA_real_, NA_real_),
      raw_outcome_model_status = NA_character_) {
    list(
      status = status,
      reason = reason,
      n_matched_celecoxib = as.integer(counts[[1L]]),
      n_matched_comparator = as.integer(counts[[2L]]),
      n_events_celecoxib = as.integer(counts[[3L]]),
      n_events_comparator = as.integer(counts[[4L]]),
      n_matched_strata = as.integer(counts[[5L]]),
      max_abs_smd_before = as.double(smd[[1L]]),
      max_abs_smd_after = as.double(smd[[2L]]),
      matched_population = matched_population,
      balance_matched = balance_matched,
      raw_outcome_model_status = raw_outcome_model_status
    )
  }
  make_ps_shape_analysis <- function(estimates, matched_diagnostics) {
    environment <- new.env(parent = emptyenv())
    environment$fit_nsaid_ps_proxy_models <- function(
        study, number_of_strata = 5L, include_matched = TRUE, seed = 42L) {
      list(
        estimates = estimates,
        stratum_assignments = data.frame(
          person_id = "1",
          treatment = 1L
        ),
        ps_diagnostics = list(ps_auc = 0.75),
        matched_diagnostics = matched_diagnostics
      )
    }
    environment
  }

  valid_matched_population <- make_valid_matched_population()
  valid_balance_matched <- data.frame(
    covariateId = 1L,
    absSmdBefore = 0.2,
    absSmdAfter = 0.1,
    stringsAsFactors = FALSE
  )
  valid_matched_counts <- c(2L, 4L, 1L, 1L, 2L)
  valid_matched_smd <- c(0.2, 0.1)
  valid_ok_estimates <- make_valid_ps_estimates(
    matched_status = "OK",
    matched_population = valid_matched_population,
    matched_smd = valid_matched_smd
  )
  valid_ok_diagnostics <- make_valid_matched_diagnostics(
    status = "OK",
    reason = NA_character_,
    matched_population = valid_matched_population,
    balance_matched = valid_balance_matched,
    counts = valid_matched_counts,
    smd = valid_matched_smd,
    raw_outcome_model_status = "OK"
  )
  ok_shape_result <- run_ps(
    analysis = make_ps_shape_analysis(
      estimates = valid_ok_estimates,
      matched_diagnostics = valid_ok_diagnostics
    ),
    study = fake_study,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L
  )
  ok_shape_estimates <- extract_cli_estimates(
    ok_shape_result,
    "valid OK matched shape"
  )
  assert_true(
    nrow(ok_shape_estimates) == 2L &&
      all(ok_shape_estimates$status == "OK") &&
      all(is.na(ok_shape_estimates$status_reason)) &&
      identical(ok_shape_result$matched_diagnostics$status, "OK") &&
      length(ok_shape_result$matched_diagnostics$reason) == 1L &&
      is.na(ok_shape_result$matched_diagnostics$reason) &&
      identical(
        ok_shape_result$matched_diagnostics$raw_outcome_model_status,
        "OK"
      ) &&
      is.null(ok_shape_result$matched_diagnostics$matched_population) &&
      is.null(ok_shape_result$matched_diagnostics$balance_matched),
    paste0(
      "Valid Stage 5 OK matched diagnostics shape must be accepted with ",
      "heavy matched tables stripped."
    )
  )
  assert_no_live_handles(ok_shape_result, "valid OK matched shape result")

  valid_not_requested_estimates <- valid_ok_estimates[
    1L,
    ,
    drop = FALSE
  ]
  rownames(valid_not_requested_estimates) <- NULL
  valid_not_requested_diagnostics <- make_valid_matched_diagnostics(
    status = "NOT_REQUESTED",
    reason = "include_matched = FALSE",
    matched_population = NULL,
    balance_matched = NULL,
    counts = rep(NA_integer_, 5L),
    smd = c(NA_real_, NA_real_),
    raw_outcome_model_status = NA_character_
  )
  not_requested_result <- run_ps(
    analysis = make_ps_shape_analysis(
      estimates = valid_not_requested_estimates,
      matched_diagnostics = valid_not_requested_diagnostics
    ),
    study = fake_study,
    number_of_strata = 5L,
    include_matched = FALSE,
    seed = 42L
  )
  not_requested_estimates <- extract_cli_estimates(
    not_requested_result,
    "valid NOT_REQUESTED matched shape"
  )
  assert_true(
    nrow(not_requested_estimates) == 1L &&
      identical(not_requested_estimates$model[[1L]], "PS-stratified") &&
      identical(not_requested_estimates$status[[1L]], "OK") &&
      identical(
        not_requested_result$matched_diagnostics$status,
        "NOT_REQUESTED"
      ) &&
      identical(
        not_requested_result$matched_diagnostics$reason,
        "include_matched = FALSE"
      ) &&
      is.null(not_requested_result$matched_diagnostics$matched_population) &&
      is.null(not_requested_result$matched_diagnostics$balance_matched) &&
      is.na(
        not_requested_result$matched_diagnostics$raw_outcome_model_status
      ),
    paste0(
      "Valid Stage 5 NOT_REQUESTED matched diagnostics shape must be ",
      "accepted with one PS-stratified estimate row."
    )
  )
  assert_no_live_handles(
    not_requested_result,
    "valid NOT_REQUESTED matched shape result"
  )

  unestimable_shape_specs <- list(
    list(
      label = "no_matched_subjects",
      reason = "no_matched_subjects",
      population = NULL,
      balance = NULL,
      counts = rep(0L, 5L),
      smd = c(NA_real_, NA_real_),
      raw_outcome_model_status = NA_character_
    ),
    list(
      label = "matched non-finite coxph log-likelihood",
      reason = paste0(
        "matched_verification_failed: ",
        matched_nonfinite_coxph_inner
      ),
      population = valid_matched_population,
      balance = valid_balance_matched,
      counts = valid_matched_counts,
      smd = c(0.15, 0.05),
      raw_outcome_model_status = "OK"
    ),
    list(
      label = "matched non-finite Breslow log-likelihood evaluation",
      reason = paste0(
        "matched_verification_failed: ",
        matched_nonfinite_breslow_inner
      ),
      population = valid_matched_population,
      balance = valid_balance_matched,
      counts = valid_matched_counts,
      smd = c(0.15, 0.05),
      raw_outcome_model_status = "OK"
    )
  )
  for (spec in unestimable_shape_specs) {
    shape_estimates <- make_valid_ps_estimates(
      matched_status = "UNESTIMABLE",
      matched_reason = spec$reason,
      matched_population = spec$population,
      matched_smd = spec$smd
    )
    shape_diagnostics <- make_valid_matched_diagnostics(
      status = "UNESTIMABLE",
      reason = spec$reason,
      matched_population = spec$population,
      balance_matched = spec$balance,
      counts = spec$counts,
      smd = spec$smd,
      raw_outcome_model_status = spec$raw_outcome_model_status
    )
    shape_result <- run_ps(
      analysis = make_ps_shape_analysis(
        estimates = shape_estimates,
        matched_diagnostics = shape_diagnostics
      ),
      study = fake_study,
      number_of_strata = 5L,
      include_matched = TRUE,
      seed = 42L
    )
    shape_result_estimates <- extract_cli_estimates(
      shape_result,
      paste("valid UNESTIMABLE shape", spec$label)
    )
    shape_stratified <- find_single_row(
      shape_result_estimates,
      shape_result_estimates$model == "PS-stratified",
      paste("valid UNESTIMABLE shape", spec$label, "PS-stratified")
    )
    shape_matched <- find_single_row(
      shape_result_estimates,
      shape_result_estimates$model == "PS-matched",
      paste("valid UNESTIMABLE shape", spec$label, "PS-matched")
    )
    assert_true(
      identical(shape_stratified$status[[1L]], "OK") &&
        identical(shape_matched$status[[1L]], "UNESTIMABLE") &&
        identical(shape_matched$status_reason[[1L]], spec$reason) &&
        identical(shape_result$matched_diagnostics$status, "UNESTIMABLE") &&
        identical(shape_result$matched_diagnostics$reason, spec$reason) &&
        identical(
          shape_result$matched_diagnostics$raw_outcome_model_status,
          spec$raw_outcome_model_status
        ) &&
        identical(
          shape_result$matched_diagnostics$n_matched_celecoxib,
          as.integer(spec$counts[[1L]])
        ) &&
        is.null(shape_result$matched_diagnostics$matched_population) &&
        is.null(shape_result$matched_diagnostics$balance_matched),
      paste0(
        "Valid Stage 5 UNESTIMABLE matched shape (",
        spec$label,
        ") must be accepted, preserve reason/status/counts, and strip ",
        "heavy matched tables."
      )
    )
    assert_no_live_handles(
      shape_result,
      paste("valid UNESTIMABLE matched shape", spec$label, "result")
    )
  }

  hidden_diagnostic_estimates <- make_valid_ps_estimates(
    matched_status = "UNESTIMABLE",
    matched_reason = "no_matched_subjects",
    matched_population = NULL,
    matched_smd = c(NA_real_, NA_real_)
  )
  hidden_diagnostic_base <- make_valid_matched_diagnostics(
    status = "UNESTIMABLE",
    reason = hidden_matched_integrity_reason,
    matched_population = NULL,
    balance_matched = NULL,
    counts = rep(0L, 5L),
    smd = c(NA_real_, NA_real_),
    raw_outcome_model_status = NA_character_
  )
  missing_status_diagnostics <- hidden_diagnostic_base
  missing_status_diagnostics$status <- NULL
  na_status_diagnostics <- hidden_diagnostic_base
  na_status_diagnostics$status <- NA_character_
  ok_status_hidden_diagnostics <- make_valid_matched_diagnostics(
    status = "OK",
    reason = hidden_matched_integrity_reason,
    matched_population = valid_matched_population,
    balance_matched = valid_balance_matched,
    counts = valid_matched_counts,
    smd = valid_matched_smd,
    raw_outcome_model_status = "OK"
  )
  hidden_integrity_cases <- list(
    list(
      label = "missing matched diagnostics status",
      estimates = hidden_diagnostic_estimates,
      diagnostics = missing_status_diagnostics
    ),
    list(
      label = "NA matched diagnostics status",
      estimates = hidden_diagnostic_estimates,
      diagnostics = na_status_diagnostics
    ),
    list(
      label = "OK matched diagnostics status",
      estimates = valid_ok_estimates,
      diagnostics = ok_status_hidden_diagnostics
    )
  )
  for (case in hidden_integrity_cases) {
    expect_error_matching(
      expression = run_ps(
        analysis = make_ps_shape_analysis(
          estimates = case$estimates,
          matched_diagnostics = case$diagnostics
        ),
        study = fake_study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      ),
      pattern = "integrity|reference-verification|must not be swallowed",
      message = paste0(
        case$label,
        ": hidden integrity reason in matched diagnostics must be rejected ",
        "explicitly rather than hidden by the status."
      ),
      mentions = c(
        "PS-matched diagnostics",
        "disagrees with the independent stratified breslow reference"
      )
    )
  }

  # Optional matching UNESTIMABLE is preserved non-fatally by the CLI wrapper.
  low_overlap_db_path <- file.path(
    fixture_dir,
    "ps-low-overlap.duckdb"
  )
  low_overlap_fixture <- build_ps_proxy_fixture_db(
    db_path = low_overlap_db_path,
    profile = "low_overlap"
  )
  assert_true(
    identical(low_overlap_fixture$profile, "low_overlap"),
    "Low-overlap fixture must be built with profile 'low_overlap'."
  )
  assert_source_mode_read_only(low_overlap_db_path, "Low-overlap PS fixture")
  low_overlap_md5 <- source_md5(low_overlap_db_path)
  low_overlap_snapshot <- read_source_snapshot(low_overlap_db_path)
  low_overlap_capture <- new.env(parent = emptyenv())
  with_nsaid_study_population(
    graph = graph,
    db_path = low_overlap_db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      low_overlap_capture$result <- run_ps(
        analysis = analysis_env,
        study = study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      )
      invisible(NULL)
    }
  )
  low_overlap_estimates <- extract_cli_estimates(
    low_overlap_capture$result,
    "low-overlap PS wrapper"
  )
  low_ps_stratified <- find_single_row(
    low_overlap_estimates,
    low_overlap_estimates$model == "PS-stratified",
    "low-overlap PS-stratified"
  )
  low_ps_matched <- find_single_row(
    low_overlap_estimates,
    low_overlap_estimates$model == "PS-matched",
    "low-overlap PS-matched"
  )
  assert_true(
    identical(low_ps_stratified$status[[1L]], "OK") &&
      identical(low_ps_matched$status[[1L]], "UNESTIMABLE") &&
      !is.na(low_ps_matched$status_reason[[1L]]) &&
      nzchar(trimws(low_ps_matched$status_reason[[1L]])),
    paste0(
      ".cli_run_ps_models() must preserve non-fatal PS-matched ",
      "UNESTIMABLE status and explicit status_reason without aborting ",
      "the primary PS-stratified analysis."
    )
  )
  assert_source_db_unchanged(
    low_overlap_db_path,
    low_overlap_md5,
    low_overlap_snapshot,
    "Low-overlap PS fixture"
  )

  # Fake analysis environment exercises PRIMARY_UNESTIMABLE integration and
  # pure in-memory report/table/formatter/output handling without expensive
  # repeated fitting.
  fake_env <- new.env(parent = globalenv())
  for (name in ls(analysis_env, all.names = TRUE)) {
    assign(
      name,
      get(name, envir = analysis_env, inherits = FALSE),
      envir = fake_env
    )
  }
  fake_env$with_nsaid_study_population <- function(
      graph, db_path, run, follow_up_mode = c("on_treatment", "itt_365"),
      risk_window_start = 1L, extra_covariate_settings = NULL) {
    study <- fake_study
    study$follow_up_mode <- match.arg(follow_up_mode)
    study$risk_window_start <- as.integer(risk_window_start)
    run(study)
  }
  fake_env$fit_nsaid_outcome_models <- function(study) {
    stop(stat_direct_message, call. = FALSE)
  }
  fake_env$fit_nsaid_ps_proxy_models <- function(
      study, number_of_strata = 5L, include_matched = TRUE, seed = 42L) {
    stop(stat_ps_message, call. = FALSE)
  }
  fake_env$run_nsaid_negative_control_calibration <- function(...) {
    stop(
      "Calibration must not be invoked when its primary estimator is unestimable.",
      call. = FALSE
    )
  }
  assert_true(
    exists("run_nsaid_analysis_suite", envir = cli_env, inherits = FALSE),
    "scripts/fit-nsaid-outcome-models.R must export run_nsaid_analysis_suite()."
  )
  suite <- get("run_nsaid_analysis_suite", envir = cli_env)
  report <- suite(
    db_path = rich_db_path,
    analysis_env = fake_env,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L,
    min_estimable = 5L
  )
  original_direct <- fake_env$fit_nsaid_outcome_models
  original_ps <- fake_env$fit_nsaid_ps_proxy_models
  fake_env$fit_nsaid_outcome_models <- function(study, record_coefficients) {
    record_coefficients(
      model = "dag_adjusted_cox", outcome = "gi_bleeding",
      coefficients = c("123" = -0.2, "456" = 0.3),
      treatment_key = "123"
    )
    stop(stat_direct_message, call. = FALSE)
  }
  fake_env$fit_nsaid_ps_proxy_models <- function(
      study, number_of_strata, include_matched, seed, record_coefficients) {
    record_coefficients(
      model = "propensity_score", outcome = "",
      coefficients = c("(Intercept)" = 0.2, "456" = 0)
    )
    stop(stat_ps_message, call. = FALSE)
  }
  partial_report <- suite(
    db_path = rich_db_path, analysis_env = fake_env,
    include_matched = FALSE, collect_coefficients = TRUE
  )
  fake_env$fit_nsaid_outcome_models <- original_direct
  fake_env$fit_nsaid_ps_proxy_models <- original_ps
  assert_true(
    nrow(partial_report$coefficients) == 12L &&
      all(partial_report$coefficients$model %in%
        c("dag_adjusted_cox", "propensity_score")) &&
      sum(
        partial_report$coefficients$model == "propensity_score" &
          partial_report$coefficients$term == "456" &
          partial_report$coefficients$coefficient == 0
      ) == 3L &&
      identical(
        partial_report$estimates$status[
          partial_report$estimates$model != "PS-matched"
        ],
        report$estimates$status[report$estimates$model != "PS-matched"]
      ),
    "Partial fits must retain validated coefficients and unchanged diagnostics."
  )
  delivered <- NULL
  range_row <- .nco_finalize_control_row(
    metadata = list(outcome_id = 1L, concept_id = 9001L, concept_name = "NCO"),
    counts = list(
      celecoxib_n = 10L, celecoxib_events = 2L,
      comparator_n = 10L, comparator_events = 1L
    ),
    values = list(
      log_hr = 5, coefficients = c("123" = 5), treatment_key = "123"
    ),
    label = "Control", coefficient_model = "ps_stratified_cox",
    record_coefficients = function(model, outcome, coefficients, treatment_key) {
      delivered <<- list(
        model = model, outcome = outcome, coefficients = coefficients,
        treatment_key = treatment_key
      )
    }
  )
  assert_true(
    range_row$status == "SKIPPED" && delivered$outcome == "nco:9001" &&
      identical(delivered$coefficients, c("123" = 5)),
    "Range-only exclusion must still deliver verified coefficients."
  )
  assert_true(
    is.list(report) &&
      identical(
        names(report$passes),
        c(
          "primary_on_treatment", "day46_sensitivity", "itt_365_reference"
        )
      ),
    "run_nsaid_analysis_suite() must return all three pass keys."
  )
  assert_no_live_handles(report, "unestimable suite report")
  assert_true(
    identical(
      tolower(report$provenance$db_sha256),
      tolower(sha256_file(rich_db_path))
    ),
    "Unestimable suite report must preserve db_sha256 provenance."
  )
  build_estimates <- get(
    "build_nsaid_estimates_table",
    envir = cli_env
  )
  build_nco_audit <- get(
    "build_nsaid_nco_audit_table",
    envir = cli_env
  )
  format_report <- get(
    "format_nsaid_analysis_report",
    envir = cli_env
  )
  write_outputs <- get(
    "write_nsaid_analysis_outputs",
    envir = cli_env
  )
  unestimable_table <- build_estimates(report = report)
  assert_primary_unestimable_estimates_table(
    table = unestimable_table,
    direct_message = stat_direct_message,
    ps_message = stat_ps_message,
    arm_summary = arm_summary,
    label = "Fake unestimable suite"
  )
  nco_audit <- build_nco_audit(report = report)
  assert_true(
    is.data.frame(nco_audit) &&
      nrow(nco_audit) == 0L &&
      identical(names(nco_audit), expected_nco_audit_columns()),
    paste0(
      "PRIMARY_UNESTIMABLE calibrations must yield a zero-row 18-column ",
      "NCO audit table."
    )
  )
  empty_nco_frame <- data.frame(
    outcome_id = integer(0),
    concept_id = integer(0),
    concept_name = character(0),
    status = character(0),
    skip_reason = character(0),
    skip_detail = character(0),
    celecoxib_n = integer(0),
    celecoxib_events = integer(0),
    comparator_n = integer(0),
    comparator_events = integer(0),
    log_hr = double(0),
    se_log_hr = double(0),
    hazard_ratio = double(0),
    ci_95_lower = double(0),
    ci_95_upper = double(0),
    stringsAsFactors = FALSE
  )
  populated_nco_frame <- data.frame(
    outcome_id = 1001L,
    concept_id = 8100001L,
    concept_name = "Synthetic control: estimable 1",
    status = "SKIPPED",
    skip_reason = "zero_events_in_arm",
    skip_detail = "Synthetic control has zero comparator events.",
    celecoxib_n = 64L,
    celecoxib_events = 12L,
    comparator_n = 64L,
    comparator_events = 0L,
    log_hr = NA_real_,
    se_log_hr = NA_real_,
    hazard_ratio = NA_real_,
    ci_95_lower = NA_real_,
    ci_95_upper = NA_real_,
    stringsAsFactors = FALSE
  )
  calibration_stub <- data.frame(
    method = c("ps_stratified", "dag_adjusted"),
    status = c("OK", "OK"),
    follow_up_mode = c("on_treatment", "on_treatment"),
    risk_window_start = c(1L, 1L),
    stringsAsFactors = FALSE
  )
  mixed_calibration_report <- list(
    passes = list(
      primary_on_treatment = list(
        calibrations = list(
          ps_stratified = list(
            nco_estimates = empty_nco_frame,
            calibrated = calibration_stub[1L, , drop = FALSE],
            calibration_diagnostics = list()
          ),
          dag_adjusted = list(
            nco_estimates = populated_nco_frame,
            calibrated = calibration_stub[2L, , drop = FALSE],
            calibration_diagnostics = list()
          )
        )
      )
    )
  )
  mixed_audit <- build_nco_audit(report = mixed_calibration_report)
  assert_true(
    is.data.frame(mixed_audit) &&
      nrow(mixed_audit) == 1L &&
      identical(names(mixed_audit), expected_nco_audit_columns()) &&
      identical(mixed_audit$calibration_method[[1L]], "dag_adjusted") &&
      identical(mixed_audit$outcome_id[[1L]], 1001L) &&
      identical(mixed_audit$skip_reason[[1L]], "zero_events_in_arm"),
    paste0(
      "Empty NCO frames must not drop columns, rows, or method attribution ",
      "when stacked with a populated calibration."
    )
  )
  report_text <- format_report(report)
  assert_true(
    is.character(report_text) && length(report_text) == 1L &&
      endsWith(report_text, "\n"),
    "format_nsaid_analysis_report() must return one newline-terminated string."
  )
  sections <- extract_report_sections(
    report_text,
    "Unestimable formatted report"
  )
  primary_text <- paste(
    sections$sections$primary_on_treatment,
    collapse = "\n"
  )
  for (model in c("Adjusted", "Crude")) {
    assert_true(
      grepl(paste0("Reason (", model, "): ", stat_direct_message),
            primary_text, fixed = TRUE),
      paste0(
        "Formatted report must print the explicit UNESTIMABLE reason for ",
        model,
        "."
      )
    )
  }
  assert_true(
    grepl(
      paste0("Reason (PS-stratified): ", stat_ps_message),
      primary_text,
      fixed = TRUE
    ) &&
      grepl("Reason (PS-matched): ", primary_text, fixed = TRUE),
    "Formatted report must print explicit UNESTIMABLE reasons for PS rows."
  )
  assert_true(
    grepl("PRIMARY_UNESTIMABLE", primary_text, fixed = TRUE),
    "Formatted report must print PRIMARY_UNESTIMABLE for uncalibrated primaries."
  )
  primary_report_lines <- sections$sections$primary_on_treatment
  for (pair in list(
      list(method = "ps_stratified", reason = stat_ps_message),
      list(method = "dag_adjusted", reason = stat_direct_message))) {
    reason_prefix <- paste0(
      "Calibration reason (",
      pair$method,
      "): "
    )
    reason_lines <- primary_report_lines[
      grepl(reason_prefix, primary_report_lines, fixed = TRUE)
    ]
    assert_true(
      length(reason_lines) >= 1L,
      paste0(
        "Formatted report must print Calibration reason for ",
        pair$method,
        " when its primary estimator is UNESTIMABLE."
      )
    )
    assert_true(
      any(grepl(pair$reason, reason_lines, fixed = TRUE)),
      paste0(
        "Calibration reason for ",
        pair$method,
        " must cite the primary status_reason [",
        pair$reason,
        "]; observed [",
        paste(reason_lines, collapse = " | "),
        "]."
      )
    )
    method_status_lines <- primary_report_lines[
      grepl(pair$method, primary_report_lines, fixed = TRUE) &
        grepl("PRIMARY_UNESTIMABLE", primary_report_lines, fixed = TRUE) &
        !grepl("Calibration reason", primary_report_lines, fixed = TRUE)
    ]
    assert_true(
      length(method_status_lines) == 1L,
      paste0(
        "Formatted report must include one calibration row with ",
        "PRIMARY_UNESTIMABLE for ",
        pair$method,
        "; observed ",
        length(method_status_lines),
        "."
      )
    )
    unknown_audit_line <- paste0(
      "NCO audit (",
      pair$method,
      "): NA/NA estimable, NA skipped"
    )
    assert_true(
      any(grepl(unknown_audit_line, primary_report_lines, fixed = TRUE)),
      paste0(
        "PRIMARY_UNESTIMABLE calibration audit for ",
        pair$method,
        " must report unknown NCO counts as NA/NA estimable, NA skipped, ",
        "not fabricated zeros."
      )
    )
  }
  assert_section_has_caveat(
    sections$sections$primary_on_treatment,
    "Unestimable formatted report"
  )

  unestimable_out_dir <- file.path(scratch_root, "unestimable-outputs")
  dir.create(unestimable_out_dir)
  unestimable_csv <- file.path(unestimable_out_dir, "estimates.csv")
  unestimable_nco <- file.path(unestimable_out_dir, "nco.csv")
  unestimable_json <- file.path(unestimable_out_dir, "summary.json")
  written <- write_outputs(
    report = report,
    out_csv = unestimable_csv,
    out_nco_csv = unestimable_nco,
    out_summary_json = unestimable_json
  )
  assert_true(
    length(written) == 3L &&
      all(file.exists(c(
        unestimable_csv, unestimable_nco, unestimable_json
      ))) &&
      all(file.info(c(
        unestimable_csv, unestimable_nco, unestimable_json
      ))$size > 0L),
    "write_nsaid_analysis_outputs() must create all three requested files."
  )
  unestimable_csv_data <- read_cli_estimates(
    unestimable_csv,
    "Unestimable suite export"
  )
  assert_primary_unestimable_estimates_table(
    table = unestimable_csv_data,
    direct_message = stat_direct_message,
    ps_message = stat_ps_message,
    arm_summary = arm_summary,
    label = "Unestimable suite export"
  )
  unestimable_nco_data <- read_cli_nco_audit(
    unestimable_nco,
    "Unestimable suite export"
  )
  assert_true(
    nrow(unestimable_nco_data) == 0L &&
      identical(names(unestimable_nco_data), expected_nco_audit_columns()),
    "Empty NCO audit export must retain all 18 planned columns."
  )
  unestimable_json_data <- jsonlite::fromJSON(
    txt = unestimable_json,
    simplifyVector = TRUE
  )
  assert_true(
    is.list(unestimable_json_data) &&
      is.data.frame(unestimable_json_data$estimates) &&
      nrow(unestimable_json_data$estimates) == 14L &&
      all(c("UNESTIMABLE", "PRIMARY_UNESTIMABLE") %in%
            unestimable_json_data$estimates$status),
    "Unestimable summary JSON must expose all 14 rows with explicit statuses."
  )
  assert_no_live_handles(
    unestimable_json_data,
    "Unestimable suite JSON"
  )
  assert_true(
    setequal(
      list.files(unestimable_out_dir, all.files = TRUE, no.. = TRUE),
      c("estimates.csv", "nco.csv", "summary.json")
    ),
    "Atomic output writing must leave only requested artifacts and no temp files."
  )

  fake_env$fit_nsaid_ps_proxy_models <- function(
      study, number_of_strata = 5L, include_matched = TRUE, seed = 42L) {
    stop(ps_poor_blr_step_message, call. = FALSE)
  }
  poor_blr_report <- suite(
    db_path = rich_db_path,
    analysis_env = fake_env,
    number_of_strata = 5L,
    include_matched = TRUE,
    seed = 42L,
    min_estimable = 5L
  )
  assert_no_live_handles(
    poor_blr_report,
    "POOR_BLR_STEP unestimable suite report"
  )
  poor_blr_table <- build_estimates(report = poor_blr_report)
  assert_primary_unestimable_estimates_table(
    table = poor_blr_table,
    direct_message = stat_direct_message,
    ps_message = ps_poor_blr_step_message,
    arm_summary = arm_summary,
    label = "POOR_BLR_STEP fake unestimable suite"
  )
  poor_blr_text <- format_report(poor_blr_report)
  poor_blr_sections <- extract_report_sections(
    poor_blr_text,
    "POOR_BLR_STEP unestimable report"
  )
  poor_blr_primary_lines <- poor_blr_sections$sections$primary_on_treatment
  assert_true(
    any(grepl(
      paste0("Reason (PS-stratified): ", ps_poor_blr_step_message),
      poor_blr_primary_lines,
      fixed = TRUE
    )) &&
      any(grepl(
        paste0("Reason (PS-matched): ", ps_poor_blr_step_message),
        poor_blr_primary_lines,
        fixed = TRUE
      )),
    paste0(
      "POOR_BLR_STEP formatted report must print explicit PS row reasons."
    )
  )
  ps_calibration_reason_lines <- poor_blr_primary_lines[
    grepl(
      "Calibration reason (ps_stratified): ",
      poor_blr_primary_lines,
      fixed = TRUE
    )
  ]
  assert_true(
    length(ps_calibration_reason_lines) >= 1L &&
      any(grepl(
        ps_poor_blr_step_message,
        ps_calibration_reason_lines,
        fixed = TRUE
      )),
    paste0(
      "Dependent ps_stratified PRIMARY_UNESTIMABLE calibration must cite ",
      "the exact POOR_BLR_STEP primary status_reason."
    )
  )
  assert_true(
    any(grepl(
      paste0(
        "NCO audit (ps_stratified): NA/NA estimable, NA skipped"
      ),
      poor_blr_primary_lines,
      fixed = TRUE
    )),
    paste0(
      "Dependent ps_stratified PRIMARY_UNESTIMABLE calibration must ",
      "report unknown NCO counts as NA/NA estimable, NA skipped."
    )
  )
  invisible(TRUE)
}

test_real_cli_unestimable_scenario <- function(
    scratch_root, fixture_dir) {
  unestimable_db_path <- file.path(
    fixture_dir,
    "ps-one-arm-events.duckdb"
  )
  unestimable_fixture <- build_ps_proxy_fixture_db(
    db_path = unestimable_db_path,
    profile = "one_arm_events"
  )
  assert_true(
    identical(unestimable_fixture$profile, "one_arm_events"),
    "Real CLI unestimable fixture must use profile 'one_arm_events'."
  )
  assert_source_mode_read_only(
    unestimable_db_path,
    "One-arm-events real CLI fixture"
  )
  unestimable_md5 <- source_md5(unestimable_db_path)
  unestimable_snapshot <- read_source_snapshot(unestimable_db_path)
  out_dir <- file.path(scratch_root, "real-unestimable-cli-outputs")
  dir.create(out_dir)
  out_csv <- file.path(out_dir, "estimates.csv")
  out_nco <- file.path(out_dir, "nco.csv")
  out_json <- file.path(out_dir, "summary.json")
  result <- run_fit_cli(
    args = c(
      unestimable_db_path,
      "--out-csv", out_csv,
      "--out-nco-csv", out_nco,
      "--out-summary-json", out_json
    ),
    scratch_root = scratch_root,
    label = "real-unestimable"
  )
  assert_cli_success(result, "Real unestimable CLI scenario")
  one_arm_coefficients <- readr::read_csv(
    file = file.path(
      dirname(unestimable_db_path),
      "ps-one-arm-events-nsaid-model-coefficients.csv"
    ),
    col_types = "ccccd",
    na = character(),
    show_col_types = FALSE
  )
  assert_true(
    !any(grepl("_cox$|_calibration$", one_arm_coefficients$model)),
    "Unverified one-arm models must not have coefficient rows."
  )
  assert_true(
    setequal(
      list.files(out_dir, all.files = TRUE, no.. = TRUE),
      c("estimates.csv", "nco.csv", "summary.json")
    ),
    "Real unestimable CLI must write only requested exports."
  )
  sections <- extract_report_sections(
    result$stdout,
    "Real unestimable CLI scenario"
  )
  expected_models <- c(
    "Adjusted", "Crude", "PS-stratified", "PS-matched"
  )
  for (pass_name in names(sections$sections)) {
    section_lines <- sections$sections[[pass_name]]
    parsed <- list()
    for (line in section_lines) {
      row <- parse_expected_model_row(
        trimmed_line = trimws(line),
        expected_models = expected_models,
        label = paste("Real unestimable CLI", pass_name)
      )
      if (!is.null(row)) {
        parsed[[length(parsed) + 1L]] <- row
      }
    }
    assert_true(
      length(parsed) == 4L,
      paste0(
        "Real unestimable CLI ",
        pass_name,
        ": expected four UNESTIMABLE model rows, observed ",
        length(parsed),
        "."
      )
    )
    parsed <- do.call(rbind, parsed)
    assert_true(
      setequal(parsed$model, expected_models) &&
        all(parsed$status == "UNESTIMABLE") &&
        all(parsed$hazard_ratio == "NA") &&
        all(parsed$ci_95_lower == "NA") &&
        all(parsed$ci_95_upper == "NA") &&
        all(parsed$celecoxib_events != "NA") &&
        all(parsed$celecoxib_n != "NA") &&
        all(parsed$comparator_events != "NA") &&
        all(parsed$comparator_n != "NA"),
      paste0(
        "Real unestimable CLI ",
        pass_name,
        ": every model row must print UNESTIMABLE, NA HR/CI, and ",
        "preserved counts."
      )
    )
    for (model in expected_models) {
      assert_true(
        any(grepl(paste0("Reason (", model, "): "), section_lines,
                  fixed = TRUE)),
        paste0(
          "Real unestimable CLI ",
          pass_name,
          " must print explicit Reason line for ",
          model,
          "."
        )
      )
    }
  }
  primary_lines <- sections$sections$primary_on_treatment
  primary_text <- paste(primary_lines, collapse = "\n")
  assert_true(
    grepl("PRIMARY_UNESTIMABLE", primary_text, fixed = TRUE) &&
      grepl("Calibration reason (ps_stratified): ", primary_text,
            fixed = TRUE) &&
      grepl("Calibration reason (dag_adjusted): ", primary_text,
            fixed = TRUE),
    paste0(
      "Real unestimable CLI primary report must print PRIMARY_UNESTIMABLE ",
      "calibration statuses and explicit calibration reasons."
    )
  )
  for (method in c("ps_stratified", "dag_adjusted")) {
    assert_true(
      any(grepl(
        paste0(
          "NCO audit (",
          method,
          "): NA/NA estimable, NA skipped"
        ),
        primary_lines,
        fixed = TRUE
      )),
      paste0(
        "Real unestimable CLI ",
        method,
        " calibration must report unknown NCO counts as NA/NA, not zero."
      )
    )
  }
  assert_section_has_caveat(
    primary_lines,
    "Real unestimable CLI primary report"
  )

  estimates <- read_cli_estimates(out_csv, "Real unestimable CLI")
  assert_true(
    identical(names(estimates), expected_estimates_columns()) &&
      nrow(estimates) == 14L,
    "Real unestimable CLI estimates CSV must match 14-row 26-column schema."
  )
  primary_rows <- estimates[
    estimates$analysis == "primary_on_treatment",
    ,
    drop = FALSE
  ]
  for (row_index in seq_len(nrow(estimates))) {
    row <- estimates[row_index, , drop = FALSE]
    if (identical(row$estimator_type[[1L]], "calibrated")) {
      assert_true(
        identical(row$status[[1L]], "PRIMARY_UNESTIMABLE") &&
          nzchar(trimws(row$status_reason[[1L]])),
        paste0(
          "Real unestimable CLI ",
          row$model[[1L]],
          " must record PRIMARY_UNESTIMABLE with explicit status_reason."
        )
      )
      primary_model <- if (identical(
        row$model[[1L]], "PS-stratified (calibrated)"
      )) "PS-stratified" else "Adjusted"
      primary_row <- find_single_row(
        primary_rows,
        primary_rows$model == primary_model,
        paste("Real unestimable CLI primary", primary_model)
      )
      assert_true(
        grepl(
          primary_row$status_reason[[1L]],
          row$status_reason[[1L]],
          fixed = TRUE
        ),
        paste0(
          "Real unestimable CLI ",
          row$model[[1L]],
          " must cite its primary status_reason."
        )
      )
      for (column in c(
          "celecoxib_n", "celecoxib_events", "comparator_n",
          "comparator_events")) {
        assert_scalar_count(
          row[[column]][[1L]],
          primary_row[[column]][[1L]],
          paste("Real unestimable CLI", row$model[[1L]], column)
        )
      }
      for (column in c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
          "se_log_hr", "p_value", "max_abs_smd_before",
          "max_abs_smd_after", "equipoise_fraction", "ps_auc",
          "n_nco_total", "n_nco_estimable", "n_nco_skipped",
          "null_mean", "null_sd")) {
        assert_scalar_na_real(
          row[[column]][[1L]],
          paste("Real unestimable CLI", row$model[[1L]], column)
        )
      }
    } else {
      assert_true(
        identical(row$status[[1L]], "UNESTIMABLE") &&
          nzchar(trimws(row$status_reason[[1L]])),
        paste0(
          "Real unestimable CLI ",
          row$analysis[[1L]],
          " ",
          row$model[[1L]],
          " must record UNESTIMABLE with explicit status_reason."
        )
      )
      expected_fragment <- if (identical(
        row$estimator_type[[1L]], "direct"
      )) {
        "has no recorded GI bleeding events; the Cox model is unestimable."
      } else {
        paste0(
          "has no recorded GI bleeding events; the propensity-score and ",
          "Cox models are unestimable."
        )
      }
      assert_true(
        grepl(
          expected_fragment,
          row$status_reason[[1L]],
          fixed = TRUE
        ),
        paste0(
          "Real unestimable CLI ",
          row$analysis[[1L]],
          " ",
          row$model[[1L]],
          " status_reason must preserve the statistical unestimability ",
          "diagnostic."
        )
      )
      for (column in c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
          "se_log_hr", "p_value", "max_abs_smd_before",
          "max_abs_smd_after", "equipoise_fraction", "ps_auc")) {
        assert_scalar_na_real(
          row[[column]][[1L]],
          paste("Real unestimable CLI", row$analysis[[1L]],
                row$model[[1L]], column)
        )
      }
      for (column in c(
          "n_nco_total", "n_nco_estimable", "n_nco_skipped",
          "null_mean", "null_sd")) {
        assert_true(
          is.na(row[[column]][[1L]]),
          paste0(
            "Real unestimable CLI ",
            row$analysis[[1L]],
            " ",
            row$model[[1L]],
            " ",
            column,
            " must remain NA for uncalibrated row."
          )
        )
      }
      for (column in c(
          "celecoxib_n", "celecoxib_events", "comparator_n",
          "comparator_events")) {
        value <- row[[column]][[1L]]
        assert_true(
          length(value) == 1L && !is.na(value) &&
            is.numeric(value) && value >= 0 &&
            value == as.integer(value),
          paste0(
            "Real unestimable CLI ",
            row$analysis[[1L]],
            " ",
            row$model[[1L]],
            " ",
            column,
            " must preserve nonnegative integer arm counts."
          )
        )
      }
      assert_true(
        row$celecoxib_events[[1L]] <= row$celecoxib_n[[1L]] &&
          row$comparator_events[[1L]] <= row$comparator_n[[1L]],
        paste0(
          "Real unestimable CLI ",
          row$analysis[[1L]],
          " ",
          row$model[[1L]],
          " events must not exceed at-risk counts."
        )
      )
    }
  }
  audit <- read_cli_nco_audit(
    out_nco,
    "Real unestimable CLI"
  )
  assert_true(
    nrow(audit) == 0L &&
      identical(names(audit), expected_nco_audit_columns()),
    "Real unestimable CLI NCO audit must be an empty 18-column frame."
  )
  summary_json <- jsonlite::fromJSON(
    txt = out_json,
    simplifyVector = TRUE
  )
  assert_true(
    is.list(summary_json) &&
      identical(
        tolower(summary_json$provenance$db_sha256),
        tolower(sha256_file(unestimable_db_path))
      ) &&
      identical(
        names(summary_json$passes),
        c(
          "primary_on_treatment", "day46_sensitivity", "itt_365_reference"
        )
      ) &&
      is.data.frame(summary_json$estimates) &&
      nrow(summary_json$estimates) == 14L &&
      all(c("UNESTIMABLE", "PRIMARY_UNESTIMABLE") %in%
            summary_json$estimates$status) &&
      is.data.frame(summary_json$calibrations) &&
      nrow(summary_json$calibrations) == 2L &&
      all(summary_json$calibrations$status == "PRIMARY_UNESTIMABLE"),
    paste0(
      "Real unestimable CLI summary JSON must preserve provenance and ",
      "explicit UNESTIMABLE/PRIMARY_UNESTIMABLE statuses."
    )
  )
  assert_no_live_handles(summary_json, "Real unestimable CLI summary JSON")
  assert_cli_temp_clean(result$temp_root, "Real unestimable CLI scenario")
  assert_source_db_unchanged(
    unestimable_db_path,
    unestimable_md5,
    unestimable_snapshot,
    "One-arm-events real CLI fixture"
  )
  invisible(TRUE)
}

test_insufficient_controls_cli <- function(
    scratch_root, fixture_dir, graph, proxy_settings) {
  insufficient_db_path <- file.path(
    fixture_dir,
    "nco-three-estimable.duckdb"
  )
  insufficient_fixture <- build_nco_fixture_db(
    db_path = insufficient_db_path,
    scenario = "three_estimable"
  )
  assert_true(
    nrow(insufficient_fixture$nco_concepts) == 3L &&
      identical(
        insufficient_fixture$nco_concepts$outcome_id,
        as.integer(1001:1003)
      ),
    "Insufficient-controls fixture must expose three estimable controls."
  )
  assert_source_mode_read_only(
    insufficient_db_path,
    "Insufficient-controls fixture"
  )
  insufficient_md5 <- source_md5(insufficient_db_path)
  insufficient_snapshot <- read_source_snapshot(insufficient_db_path)

  out_dir <- file.path(scratch_root, "insufficient-cli-outputs")
  dir.create(out_dir)
  out_csv <- file.path(out_dir, "estimates.csv")
  out_nco <- file.path(out_dir, "nco.csv")
  result <- run_fit_cli(
    args = c(
      insufficient_db_path,
      "--out-csv", out_csv,
      "--out-nco-csv", out_nco
    ),
    scratch_root = scratch_root,
    label = "insufficient-controls"
  )
  assert_cli_success(result, "Insufficient-controls CLI")
  insufficient_coefficients <- readr::read_csv(
    file = file.path(
      dirname(insufficient_db_path),
      "nco-three-estimable-nsaid-model-coefficients.csv"
    ),
    col_types = "ccccd",
    na = character(),
    show_col_types = FALSE
  )
  assert_true(
    all(c("ps_stratified_cox", "dag_adjusted_cox") %in%
      insufficient_coefficients$model[
        startsWith(insufficient_coefficients$outcome, "nco:")
      ]) &&
      !any(endsWith(insufficient_coefficients$model, "_calibration")),
    "Verified controls must remain even when calibration is insufficient."
  )
  sections <- extract_report_sections(
    result$stdout,
    "Insufficient-controls CLI"
  )
  primary_text <- paste(
    sections$sections$primary_on_treatment,
    collapse = "\n"
  )
  expected_reason <- paste0(
    "insufficient_estimable_controls: 3 of 3 discovered negative controls ",
    "estimable (required >= 5)"
  )
  assert_true(
    grepl("INSUFFICIENT_CONTROLS", primary_text, fixed = TRUE),
    "Insufficient-controls report must explicitly print INSUFFICIENT_CONTROLS."
  )
  for (method in c("ps_stratified", "dag_adjusted")) {
    method_lines <- sections$sections$primary_on_treatment[
      grepl(method, sections$sections$primary_on_treatment, fixed = TRUE)
    ]
    assert_true(
      any(grepl("INSUFFICIENT_CONTROLS", method_lines, fixed = TRUE)) &&
        any(grepl(
          paste0("Calibration reason (", method, "): ", expected_reason),
          method_lines,
          fixed = TRUE
        )),
      paste0(
        "Primary report must print INSUFFICIENT_CONTROLS and explicit ",
        "Calibration reason for ",
        method,
        "."
      )
    )
    audit_line <- paste0(
      "NCO audit (",
      method,
      "): 3/3 estimable, 0 skipped"
    )
    assert_true(
      any(grepl(audit_line, method_lines, fixed = TRUE)),
      paste0(
        "Primary report must print NCO skip-reason counts [",
        audit_line,
        "] for ",
        method,
        "."
      )
    )
  }

  estimates <- read_cli_estimates(out_csv, "Insufficient-controls CLI")
  assert_true(
    identical(names(estimates), expected_estimates_columns()) &&
      nrow(estimates) == 14L,
    "Insufficient-controls estimates CSV must retain the 14-row 26-column schema."
  )
  primary_rows <- estimates[
    estimates$analysis == "primary_on_treatment",
    ,
    drop = FALSE
  ]
  for (spec in list(
      list(method = "ps_stratified", model = "PS-stratified (calibrated)"),
      list(method = "dag_adjusted", model = "Adjusted (calibrated)"))) {
    row <- find_single_row(
      primary_rows,
      primary_rows$model == spec$model,
      paste("Insufficient controls", spec$model)
    )
    assert_true(
      identical(row$status[[1L]], "INSUFFICIENT_CONTROLS") &&
        identical(row$status_reason[[1L]], expected_reason),
      paste0(
        spec$model,
        " must record INSUFFICIENT_CONTROLS with explicit status_reason."
      )
    )
    for (column in c(
        "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
        "se_log_hr", "p_value", "null_mean", "null_sd")) {
      assert_scalar_na_real(
        row[[column]][[1L]],
        paste("Insufficient controls", spec$method, column)
      )
    }
    assert_scalar_count(
      row$n_nco_total[[1L]], 3L,
      paste("Insufficient controls", spec$method, "n_nco_total")
    )
    assert_scalar_count(
      row$n_nco_estimable[[1L]], 3L,
      paste("Insufficient controls", spec$method, "n_nco_estimable")
    )
    assert_scalar_count(
      row$n_nco_skipped[[1L]], 0L,
      paste("Insufficient controls", spec$method, "n_nco_skipped")
    )
    primary_model <- if (identical(spec$method, "ps_stratified")) {
      "PS-stratified"
    } else {
      "Adjusted"
    }
    primary_row <- find_single_row(
      primary_rows,
      primary_rows$model == primary_model,
      paste("Insufficient controls primary", primary_model)
    )
    assert_true(
      identical(primary_row$status[[1L]], "OK") &&
        all(is.finite(c(
          primary_row$hazard_ratio[[1L]],
          primary_row$ci_95_lower[[1L]],
          primary_row$ci_95_upper[[1L]]
        ))),
      paste0(
        primary_model,
        " must remain OK and finite when calibration has insufficient controls."
      )
    )
    for (column in c(
        "celecoxib_n", "celecoxib_events", "comparator_n",
        "comparator_events")) {
      assert_scalar_count(
        row[[column]][[1L]],
        primary_row[[column]][[1L]],
        paste("Insufficient controls", spec$method, column)
      )
    }
  }
  audit <- read_cli_nco_audit(out_nco, "Insufficient-controls CLI")
  assert_true(
    identical(names(audit), expected_nco_audit_columns()) &&
      nrow(audit) == 6L &&
      setequal(
        unique(audit$calibration_method),
        c("ps_stratified", "dag_adjusted")
      ) &&
      all(audit$status == "OK") &&
      all(is.na(audit$skip_reason)),
    paste0(
      "Insufficient-controls NCO audit must contain six OK rows across both ",
      "calibration methods."
    )
  )
  assert_true(
    setequal(
      list.files(out_dir, all.files = TRUE, no.. = TRUE),
      c("estimates.csv", "nco.csv")
    ),
    "Insufficient-controls CLI must leave only explicitly requested exports."
  )
  assert_cli_temp_clean(
    result$temp_root,
    "Insufficient-controls CLI"
  )
  assert_source_db_unchanged(
    insufficient_db_path,
    insufficient_md5,
    insufficient_snapshot,
    "Insufficient-controls fixture"
  )
  invisible(TRUE)
}

test_older_pre_stage1_cli <- function(
    scratch_root, fixture_dir, rich_db_path) {
  older_db_path <- file.path(
    fixture_dir,
    "older-pre-stage1.duckdb"
  )
  assert_true(
    file.copy(from = rich_db_path, to = older_db_path),
    "Could not copy rich fixture for older pre-Stage-1 database check."
  )
  Sys.chmod(older_db_path, mode = "0644")
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = older_db_path
  )
  tryCatch(
    {
      DBI::dbExecute(
        connection,
        "DROP TABLE results.cohort_on_treatment"
      )
      DBI::dbExecute(
        connection,
        "DROP TABLE results.nsaid_on_treatment"
      )
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(older_db_path, ".wal")),
    "Older pre-Stage-1 fixture database must not have a WAL after closing."
  )
  Sys.chmod(older_db_path, mode = "0444")
  assert_source_mode_read_only(
    older_db_path,
    "Older pre-Stage-1 fixture"
  )
  older_snapshot <- read_source_snapshot(older_db_path)
  assert_true(
    all(c("results.cohort", "results.nsaid_follow_up") %in%
          older_snapshot$tables) &&
      !any(c(
        "results.cohort_on_treatment",
        "results.nsaid_on_treatment"
      ) %in% older_snapshot$tables),
    paste0(
      "Older pre-Stage-1 fixture must retain ITT tables and omit both ",
      "on-treatment tables."
    )
  )
  older_md5 <- source_md5(older_db_path)

  out_dir <- file.path(scratch_root, "older-cli-outputs")
  dir.create(out_dir)
  should_not_exist_csv <- file.path(out_dir, "should-not-exist.csv")
  should_not_exist_nco <- file.path(out_dir, "should-not-exist-nco.csv")
  should_not_exist_json <- file.path(out_dir, "should-not-exist.json")
  result <- run_fit_cli(
    args = c(
      older_db_path,
      "--out-csv", should_not_exist_csv,
      "--out-nco-csv", should_not_exist_nco,
      "--out-summary-json", should_not_exist_json
    ),
    scratch_root = scratch_root,
    label = "older-pre-stage1"
  )
  assert_true(
    !isTRUE(result$status == 0L),
    "CLI must exit non-zero on an older pre-Stage-1 database."
  )
  combined <- paste(result$stdout, result$stderr)
  assert_true(
    grepl("results\\.cohort_on_treatment", combined, perl = TRUE) &&
      grepl("regenerat", combined, ignore.case = TRUE) &&
      grepl("generate_simulated_cohorts\\.R", combined, perl = TRUE),
    paste0(
      "Older-database error must name results.cohort_on_treatment and advise ",
      "regeneration with scripts/generate_simulated_cohorts.R; observed: ",
      combined
    )
  )
  assert_true(
    !file.exists(should_not_exist_csv) &&
      !file.exists(should_not_exist_nco) &&
      !file.exists(should_not_exist_json) &&
      !file.exists(file.path(
        fixture_dir, "older-pre-stage1-nsaid-model-coefficients.csv"
      )) &&
      length(list.files(out_dir, all.files = TRUE, no.. = TRUE)) == 0L,
    "Failed older-database run must not create partial output files."
  )
  assert_cli_temp_clean(result$temp_root, "Older pre-Stage-1 CLI")
  assert_source_db_unchanged(
    older_db_path,
    older_md5,
    older_snapshot,
    "Older pre-Stage-1 fixture"
  )
  invisible(TRUE)
}

run_fit_nsaid_outcome_model_checks <- function() {
  required_packages <- c(
    "EmpiricalCalibration", "CohortMethod", "FeatureExtraction",
    "Cyclops", "Andromeda", "DatabaseConnector", "DBI", "duckdb",
    "dplyr", "survival", "fs", "openssl", "readr", "jsonlite"
  )
  missing_packages <- required_packages[
    !vapply(
      required_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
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
  scratch_root <- tempfile("nsaid-fit-cli-")
  dir.create(scratch_root, mode = "0700")
  Sys.chmod(scratch_root, mode = "0700")
  on.exit(
    unlink(scratch_root, recursive = TRUE, force = TRUE),
    add = TRUE
  )
  old_options <- options(errorReportFileLocation = tempdir())
  on.exit(options(old_options), add = TRUE)

  project_root <- normalizePath(getwd(), mustWork = TRUE)
  script_path <- file.path(
    project_root,
    "scripts",
    "fit-nsaid-outcome-models.R"
  )
  assert_true(
    file.exists(script_path),
    "Stage 7 CLI script must exist at scripts/fit-nsaid-outcome-models.R."
  )
  fixture_dir <- file.path(scratch_root, "fixtures")
  dir.create(fixture_dir)
  arg_db_path <- file.path(fixture_dir, "argument-fixture.duckdb")
  writeLines("placeholder database fixture", arg_db_path)
  Sys.chmod(arg_db_path, mode = "0444")
  arg_out_dir <- file.path(scratch_root, "arg-outputs")
  dir.create(arg_out_dir)

  test_cli_argument_validation(
    scratch_root = scratch_root,
    out_dir = arg_out_dir,
    example_db_path = arg_db_path
  )
  coefficient_rows <- get(".cli_coefficient_rows", envir = cli_env)
  empty_coefficients <- get(".cli_empty_coefficients", envir = cli_env)()
  write_outputs <- get("write_nsaid_analysis_outputs", envir = cli_env)
  header_path <- file.path(arg_out_dir, "empty-coefficients.csv")
  write_outputs(
    report = list(coefficients = empty_coefficients),
    out_coefficients_csv = header_path
  )
  assert_true(
    identical(
      readLines(header_path),
      "analysis,model,outcome,term,coefficient"
    ),
    "Empty coefficient output must contain the header."
  )
  assert_true(
    !is.null(capture_error(coefficient_rows(
      analysis = "primary_on_treatment", model = "crude_cox",
      outcome = "gi_bleeding", coefficients = c("1" = 1, treatment = 2),
      treatment_key = "1"
    ))) &&
      !is.null(capture_error(write_outputs(
        report = list(), out_coefficients_csv = header_path
      ))),
    "Duplicate treatment names and missing coefficient tables must fail."
  )

  graph <- build_review_causal_graph()
  proxy_settings <- create_nsaid_proxy_covariate_settings()
  scratch_dirs_before <- list_dag_scratch_dirs()

  rich_db_path <- file.path(fixture_dir, "rich-nco.duckdb")
  rich_fixture <- build_nco_fixture_db(
    db_path = rich_db_path,
    scenario = "rich"
  )
  assert_true(
    nrow(rich_fixture$nco_concepts) == 10L &&
      identical(
        rich_fixture$nco_concepts$outcome_id,
        as.integer(1001:1010)
      ),
    "Rich NCO fixture must expose ten ordered synthetic negative controls."
  )
  assert_source_mode_read_only(rich_db_path, "Rich NCO fixture")
  rich_md5 <- source_md5(rich_db_path)
  rich_snapshot <- read_source_snapshot(rich_db_path)

  rich_out_dir <- file.path(scratch_root, "rich-cli-outputs")
  dir.create(rich_out_dir)
  rich_csv <- file.path(rich_out_dir, "estimates.csv")
  rich_nco <- file.path(rich_out_dir, "nco_audit.csv")
  rich_json <- file.path(rich_out_dir, "summary.json")
  rich_coefficients_path <- file.path(rich_out_dir, "coefficients.csv")
  rich_cli <- run_fit_cli(
    args = c(
      rich_db_path,
      "--out-csv", rich_csv,
      "--out-nco-csv", rich_nco,
      "--out-summary-json", rich_json,
      "--out-coefficients-csv", rich_coefficients_path
    ),
    scratch_root = scratch_root,
    label = "rich-three-pass"
  )
  assert_cli_success(rich_cli, "Rich three-pass CLI")
  assert_true(
    setequal(
      list.files(rich_out_dir, all.files = TRUE, no.. = TRUE),
      c("estimates.csv", "nco_audit.csv", "summary.json", "coefficients.csv")
    ),
    paste0(
      "Rich CLI must write only the three requested artifacts with no ",
      "surprise sidecar or temp files."
    )
  )
  rich_sections <- extract_report_sections(
    rich_cli$stdout,
    "Rich three-pass CLI"
  )
  assert_true(
    grepl("95\\s*%", rich_cli$stdout, perl = TRUE),
    "Rich CLI stdout must identify 95% interval columns."
  )
  for (pass_name in names(rich_sections$sections)) {
    assert_section_ps_diagnostics(
      rich_sections$sections[[pass_name]],
      paste("Rich three-pass CLI", pass_name)
    )
  }

  independent_primary <- run_independent_pass(
    graph = graph,
    db_path = rich_db_path,
    proxy_settings = proxy_settings,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    calibrate = TRUE,
    label = "Independent primary on-treatment pass"
  )
  independent_day46 <- run_independent_pass(
    graph = graph,
    db_path = rich_db_path,
    proxy_settings = proxy_settings,
    follow_up_mode = "on_treatment",
    risk_window_start = 46L,
    calibrate = FALSE,
    label = "Independent day-46 sensitivity pass"
  )
  independent_itt <- run_independent_pass(
    graph = graph,
    db_path = rich_db_path,
    proxy_settings = proxy_settings,
    follow_up_mode = "itt_365",
    risk_window_start = 1L,
    calibrate = FALSE,
    label = "Independent 365-day ITT pass"
  )
  independent <- list(
    primary_on_treatment = independent_primary,
    day46_sensitivity = independent_day46,
    itt_365_reference = independent_itt
  )
  rich_coefficients <- readr::read_csv(
    file = rich_coefficients_path,
    col_types = "ccccd",
    na = character(),
    show_col_types = FALSE
  )
  assert_true(
    identical(
      names(rich_coefficients),
      c("analysis", "model", "outcome", "term", "coefficient")
    ) &&
      !anyDuplicated(rich_coefficients[1:4]) &&
      setequal(unique(rich_coefficients$analysis), names(independent)),
    "Coefficient export must have the contracted keys and all passes."
  )
  for (pass_key in names(independent)) {
    ref <- independent[[pass_key]]
    for (mapping in list(
        c("dag_adjusted_cox", "Adjusted"),
        c("crude_cox", "Crude"),
        c("ps_stratified_cox", "PS-stratified"),
        c("ps_matched_cox", "PS-matched"))) {
      estimates <- if (mapping[[1L]] %in%
        c("dag_adjusted_cox", "crude_cox")) ref$direct else ref$ps
      estimate <- estimates[estimates$model == mapping[[2L]], , drop = FALSE]
      rows <- rich_coefficients[
        rich_coefficients$analysis == pass_key &
          rich_coefficients$model == mapping[[1L]] &
          rich_coefficients$outcome == "gi_bleeding" &
          rich_coefficients$term == "treatment", , drop = FALSE
      ]
      if (!"status" %in% names(estimate) ||
          estimate$status[[1L]] == "OK") {
        assert_true(
          nrow(rows) == 1L &&
            isTRUE(all.equal(rows$coefficient, estimate$log_hr)),
          paste("GI treatment coefficient differs:", pass_key, mapping[[1L]])
        )
      } else {
        assert_true(nrow(rows) == 0L, "Unverified GI model must not be exported.")
      }
    }
    for (model in c("dag_adjusted_cox", "propensity_score")) {
      expected <- if (model == "dag_adjusted_cox") {
        values <- ref$adjusted_coefficients
        names(values)[names(values) == ref$adjusted_treatment] <- "treatment"
        values
      } else {
        ref$ps_coefficients
      }
      rows <- rich_coefficients[
        rich_coefficients$analysis == pass_key &
          rich_coefficients$model == model &
          rich_coefficients$outcome == if (model == "propensity_score") {
            ""
          } else {
            "gi_bleeding"
          }, , drop = FALSE
      ]
      assert_true(
        identical(rows$term, names(expected)) &&
          isTRUE(all.equal(rows$coefficient, as.double(expected))),
        paste("Coefficient export differs from independent fit:", pass_key, model)
      )
    }
  }

  verify_cli_model_rows(
    section_lines = rich_sections$sections$primary_on_treatment,
    pass_name = "primary_on_treatment",
    independent = independent_primary,
    expected_models = c(
      "Adjusted", "Crude", "PS-stratified", "PS-matched"
    ),
    label = "Rich three-pass CLI"
  )
  verify_cli_model_rows(
    section_lines = rich_sections$sections$day46_sensitivity,
    pass_name = "day46_sensitivity",
    independent = independent_day46,
    expected_models = c(
      "Adjusted", "Crude", "PS-stratified", "PS-matched"
    ),
    label = "Rich three-pass CLI"
  )
  verify_cli_model_rows(
    section_lines = rich_sections$sections$itt_365_reference,
    pass_name = "itt_365_reference",
    independent = independent_itt,
    expected_models = c(
      "Adjusted", "Crude", "PS-stratified", "PS-matched"
    ),
    label = "Rich three-pass CLI"
  )
  verify_primary_calibration_report(
    primary_lines = rich_sections$sections$primary_on_treatment,
    independent = independent,
    label = "Rich three-pass CLI"
  )

  rich_estimates <- read_cli_estimates(rich_csv, "Rich three-pass CLI")
  verify_cli_estimates_csv(
    estimates = rich_estimates,
    independent = independent,
    label = "Rich three-pass CLI"
  )
  rich_audit <- read_cli_nco_audit(rich_nco, "Rich three-pass CLI")
  verify_cli_nco_audit_csv(
    audit = rich_audit,
    independent = independent,
    label = "Rich three-pass CLI"
  )
  for (method in c("ps_stratified", "dag_adjusted")) {
    ok_controls <- rich_audit[
      rich_audit$calibration_method == method & rich_audit$status == "OK",
      , drop = FALSE
    ]
    for (index in seq_len(nrow(ok_controls))) {
      control <- ok_controls[index, ]
      rows <- rich_coefficients[
        rich_coefficients$analysis == "primary_on_treatment" &
          rich_coefficients$model == paste0(method, "_cox") &
          rich_coefficients$outcome == paste0("nco:", control$concept_id),
        , drop = FALSE
      ]
      assert_true(
        sum(rows$term == "treatment") == 1L &&
          isTRUE(all.equal(
            rows$coefficient[rows$term == "treatment"],
            control$log_hr
          )) &&
          (method != "dag_adjusted" || nrow(rows) == 6L),
        "Control coefficients must match the audit and include covariates."
      )
    }
    calibration <- independent_primary[[if (method == "ps_stratified") {
      "cal_ps"
    } else {
      "cal_dag"
    }]]
    rows <- rich_coefficients[
      rich_coefficients$model == paste0(method, "_calibration"),
      , drop = FALSE
    ]
    assert_true(
      identical(rows$term, c("mean", "sd")) &&
        isTRUE(all.equal(rows$coefficient, as.double(calibration$null))),
      "Calibration coefficients must match the independently fitted null."
    )
  }

  summary_json <- jsonlite::fromJSON(
    txt = rich_json,
    simplifyVector = TRUE
  )
  assert_true(
    is.list(summary_json) && !"coefficients" %in% names(summary_json) &&
      all(c("provenance", "passes", "estimates", "calibrations") %in%
            names(summary_json)),
    paste0(
      "Summary JSON must contain provenance, passes, estimates, and ",
      "calibrations sections."
    )
  )
  provenance <- summary_json$provenance
  expected_db_sha256 <- tolower(sha256_file(rich_db_path))
  assert_true(
    is.list(provenance) &&
      is.character(provenance$db_sha256) &&
      length(provenance$db_sha256) == 1L &&
      identical(tolower(provenance$db_sha256), expected_db_sha256),
    "Summary JSON provenance$db_sha256 must match SHA-256 of the source DB."
  )
  base_spec_path <- file.path(project_root, "graph", "omopsim-spec.json")
  if (file.exists(base_spec_path)) {
    assert_true(
      identical(
        tolower(as.character(provenance$base_spec_sha256)),
        tolower(sha256_file(base_spec_path))
      ),
      "Summary JSON provenance$base_spec_sha256 must match graph/omopsim-spec.json."
    )
  }
  assert_true(
    is.character(provenance$git_head) &&
      length(provenance$git_head) == 1L &&
      nzchar(provenance$git_head) &&
      grepl("^[0-9a-fA-F]+$", provenance$git_head),
    "Summary JSON provenance$git_head must be a nonempty hexadecimal commit hash."
  )
  head_output <- tryCatch(
    system2(
      command = "git",
      args = c("rev-parse", "HEAD"),
      stdout = TRUE,
      stderr = FALSE
    ),
    error = function(error) character(0)
  )
  if (length(head_output) == 1L && nzchar(head_output)) {
    head_sha <- tolower(trimws(head_output))
    recorded_head <- tolower(provenance$git_head)
    assert_true(
      startsWith(head_sha, recorded_head) ||
        startsWith(recorded_head, head_sha),
      paste0(
        "Summary JSON provenance$git_head [",
        provenance$git_head,
        "] must match repository HEAD [",
        head_sha,
        "]."
      )
    )
  }
  assert_true(
    is.character(provenance$r_version) &&
      length(provenance$r_version) == 1L &&
      nzchar(provenance$r_version) &&
      grepl(as.character(getRversion()), provenance$r_version, fixed = TRUE),
    "Summary JSON provenance$r_version must record the running R version."
  )
  assert_true(
    identical(
      names(summary_json$passes),
      c(
        "primary_on_treatment", "day46_sensitivity", "itt_365_reference"
      )
    ),
    "Summary JSON passes must expose all three analysis pass keys."
  )
  assert_true(
    is.data.frame(summary_json$estimates) &&
      nrow(summary_json$estimates) == 14L &&
      identical(names(summary_json$estimates), expected_estimates_columns()),
    "Summary JSON estimates must match the 14-row 26-column schema."
  )
  assert_true(
    is.data.frame(summary_json$calibrations) &&
      nrow(summary_json$calibrations) == 2L &&
      setequal(
        summary_json$calibrations$method,
        c("ps_stratified", "dag_adjusted")
      ) &&
      all(summary_json$calibrations$status == "OK"),
    "Summary JSON calibrations must contain both primary methods with status OK."
  )
  assert_no_live_handles(summary_json, "Summary JSON")
  raw_summary_lines <- readLines(rich_json, warn = FALSE)
  assert_true(
    !any(grepl(
      "\"(cohort_method_data|connection_details|matched_population|balance_matched|stratified_population)\"",
      raw_summary_lines
    )),
    paste0(
      "Summary JSON must not serialize heavy/native handle fields ",
      "(cohort_method_data, connection_details, matched_population, ",
      "balance_matched, stratified_population)."
    )
  )
  assert_cli_temp_clean(rich_cli$temp_root, "Rich three-pass CLI")
  assert_source_db_unchanged(
    rich_db_path,
    rich_md5,
    rich_snapshot,
    "Rich NCO fixture after flagged CLI run"
  )

  fixture_fingerprint_before_positional <- fingerprint_tree(
    fixture_dir,
    recursive = TRUE
  )
  rich_output_fingerprint_before_positional <- fingerprint_tree(
    rich_out_dir,
    recursive = TRUE
  )
  root_fingerprint_before_positional <- fingerprint_tree(
    project_root,
    recursive = FALSE
  )
  positional_cli <- run_fit_cli(
    args = rich_db_path,
    scratch_root = scratch_root,
    label = "rich-positional-only"
  )
  assert_cli_success(positional_cli, "Rich positional-only CLI")
  default_coefficients_path <- file.path(
    dirname(rich_db_path),
    paste0(
      tools::file_path_sans_ext(basename(rich_db_path)),
      "-nsaid-model-coefficients.csv"
    )
  )
  assert_true(
    identical(
      readLines(default_coefficients_path),
      readLines(rich_coefficients_path)
    ),
    "Default coefficient export must match the explicit export."
  )
  positional_sections <- extract_report_sections(
    positional_cli$stdout,
    "Rich positional-only CLI"
  )
  assert_true(
    identical(
      names(positional_sections$sections),
      c("primary_on_treatment", "day46_sensitivity", "itt_365_reference")
    ),
    "Positional-only CLI must still run all three analysis passes."
  )
  fixture_fingerprint_after_positional <- fingerprint_tree(
    fixture_dir, recursive = TRUE
  )
  fixture_fingerprint_after_positional <- fixture_fingerprint_after_positional[
    fixture_fingerprint_after_positional$relative !=
      basename(default_coefficients_path), , drop = FALSE
  ]
  rownames(fixture_fingerprint_after_positional) <- NULL
  assert_true(
    identical(
      fixture_fingerprint_after_positional,
      fixture_fingerprint_before_positional
    ) &&
      identical(
        fingerprint_tree(rich_out_dir, recursive = TRUE),
        rich_output_fingerprint_before_positional
      ) &&
      identical(
        fingerprint_tree(project_root, recursive = FALSE),
        root_fingerprint_before_positional
      ),
    paste0(
      "Positional-only invocation must write zero files or modify any ",
      "existing contents in the working, fixture, or output directories ",
      "(path/content fingerprint mismatch)."
    )
  )
  assert_cli_temp_clean(
    positional_cli$temp_root,
    "Rich positional-only CLI"
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_md5,
    rich_snapshot,
    "Rich NCO fixture after positional-only CLI run"
  )

  test_unestimability_and_integrity(
    scratch_root = scratch_root,
    fixture_dir = fixture_dir,
    rich_db_path = rich_db_path,
    graph = graph,
    proxy_settings = proxy_settings
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_md5,
    rich_snapshot,
    "Rich NCO fixture after unestimability checks"
  )

  test_real_cli_unestimable_scenario(
    scratch_root = scratch_root,
    fixture_dir = fixture_dir
  )
  test_insufficient_controls_cli(
    scratch_root = scratch_root,
    fixture_dir = fixture_dir,
    graph = graph,
    proxy_settings = proxy_settings
  )
  test_older_pre_stage1_cli(
    scratch_root = scratch_root,
    fixture_dir = fixture_dir,
    rich_db_path = rich_db_path
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_md5,
    rich_snapshot,
    "Rich NCO fixture after all CLI checks"
  )

  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak."
  )
  assert_true(
    length(list.files(scratch_root, pattern = "\\.wal$", recursive = TRUE)) == 0L,
    "No WAL files may remain under the test scratch root."
  )
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_fit_nsaid_outcome_model_checks()
  cat("Stage 7 NSAID analysis CLI checks passed.\n")
}
