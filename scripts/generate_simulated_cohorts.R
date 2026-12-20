#!/usr/bin/env Rscript
#
# Generate the frozen omopsim GP pilot, materialize the OMOP database, derive
# the recorded NSAID cohorts and follow-up, and write the summary CSV.
#
# Run from the project root:
#   Rscript scripts/generate_simulated_cohorts.R [out_dir] [config_path]

stop_with <- function(message) {
  stop(message, call. = FALSE)
}

coerce_population_size <- function(value, label) {
  if (!is.numeric(value) ||
      length(value) != 1L ||
      is.na(value) ||
      !is.finite(value) ||
      !is.null(attr(value, "yaml_sequence"))) {
    stop_with(
      glue::glue(
        "{label} must be a finite positive whole number."
      )
    )
  }
  if (value <= 0 ||
      value != floor(value) ||
      value > .Machine$integer.max) {
    stop_with(
      glue::glue(
        "{label} must be a positive whole number no larger than ",
        "{.Machine$integer.max}."
      )
    )
  }
  as.integer(value)
}

coerce_persistence_gap_days <- function(
    value,
    label = "persistence_gap_days") {
  if (!is.numeric(value) ||
      length(value) != 1L ||
      is.na(value) ||
      !is.finite(value)) {
    stop_with(
      glue::glue(
        "{label} must be a finite nonnegative whole number."
      )
    )
  }
  if (value < 0 ||
      value != floor(value) ||
      value > .Machine$integer.max) {
    stop_with(
      glue::glue(
        "{label} must be a nonnegative whole number no larger than ",
        "{.Machine$integer.max}."
      )
    )
  }
  as.integer(value)
}

read_simulation_config <- function(
    config_path = "config/simulation.yaml") {
  if (!is.character(config_path) ||
      length(config_path) != 1L ||
      is.na(config_path) ||
      !nzchar(trimws(config_path))) {
    stop_with("config_path must be a nonempty character scalar path.")
  }
  if (!file.exists(config_path) || dir.exists(config_path)) {
    stop_with(
      glue::glue(
        "Simulation configuration file does not exist: {config_path}."
      )
    )
  }

  parsed <- tryCatch(
    suppressWarnings(
      yaml::read_yaml(
        file = config_path,
        handlers = list(
          seq = function(values) {
            structure(values, yaml_sequence = TRUE)
          }
        )
      )
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "Could not parse simulation configuration {config_path}: ",
          "{conditionMessage(error)}"
        )
      )
    }
  )
  if (is.null(parsed)) {
    stop_with(
      glue::glue(
        "Simulation configuration {config_path} is empty; ",
        "expected a mapping with population_size."
      )
    )
  }
  if (!is.list(parsed) || is.null(names(parsed))) {
    stop_with(
      glue::glue(
        "Simulation configuration {config_path} must be a mapping ",
        "with exactly one key: population_size."
      )
    )
  }
  config_keys <- names(parsed)
  if (anyDuplicated(config_keys) > 0L) {
    stop_with(
      glue::glue(
        "Simulation configuration {config_path} contains duplicate keys."
      )
    )
  }
  unknown_keys <- setdiff(config_keys, "population_size")
  if (length(unknown_keys) > 0L) {
    stop_with(
      glue::glue(
        "Simulation configuration {config_path} contains unknown key(s): ",
        "{glue::glue_collapse(unknown_keys, sep = ', ')}. ",
        "Allowed key: population_size."
      )
    )
  }
  if (!"population_size" %in% config_keys) {
    stop_with(
      glue::glue(
        "Simulation configuration {config_path} is missing ",
        "required key: population_size."
      )
    )
  }

  list(
    population_size = coerce_population_size(
      value = parsed[["population_size"]],
      label = glue::glue(
        "Field population_size in {config_path}"
      )
    )
  )
}

.json_whitespace_bytes <- as.raw(c(0x20L, 0x09L, 0x0aL, 0x0dL))
.json_quote_byte <- as.raw(0x22L)
.json_backslash_byte <- as.raw(0x5cL)
.json_open_object_byte <- as.raw(0x7bL)
.json_close_object_byte <- as.raw(0x7dL)
.json_open_array_byte <- as.raw(0x5bL)
.json_close_array_byte <- as.raw(0x5dL)
.json_comma_byte <- as.raw(0x2cL)
.json_colon_byte <- as.raw(0x3aL)

.skip_json_whitespace <- function(bytes, position) {
  n_bytes <- length(bytes)
  while (position <= n_bytes &&
         bytes[[position]] %in% .json_whitespace_bytes) {
    position <- position + 1L
  }
  position
}

.scan_json_string <- function(bytes, position, label) {
  n_bytes <- length(bytes)
  if (position > n_bytes ||
      bytes[[position]] != .json_quote_byte) {
    stop_with(
      glue::glue(
        "Could not safely edit JSON specification {label}: ",
        "expected a string at byte {position}."
      )
    )
  }
  position <- position + 1L
  while (position <= n_bytes) {
    byte <- bytes[[position]]
    if (byte == .json_backslash_byte) {
      if (position + 1L > n_bytes) {
        stop_with(
          glue::glue(
            "Could not safely edit JSON specification {label}: ",
            "unterminated string escape."
          )
        )
      }
      position <- position + 2L
      next
    }
    if (byte == .json_quote_byte) {
      return(position + 1L)
    }
    position <- position + 1L
  }
  stop_with(
    glue::glue(
      "Could not safely edit JSON specification {label}: ",
      "unterminated string."
    )
  )
}

.scan_json_value <- function(bytes, position, label) {
  n_bytes <- length(bytes)
  position <- .skip_json_whitespace(
    bytes = bytes,
    position = position
  )
  if (position > n_bytes) {
    stop_with(
      glue::glue(
        "Could not safely edit JSON specification {label}: ",
        "unexpected end of input."
      )
    )
  }
  byte <- bytes[[position]]

  if (byte == .json_quote_byte) {
    return(.scan_json_string(
      bytes = bytes,
      position = position,
      label = label
    ))
  }

  if (byte == .json_open_object_byte) {
    position <- position + 1L
    position <- .skip_json_whitespace(
      bytes = bytes,
      position = position
    )
    if (position <= n_bytes &&
        bytes[[position]] == .json_close_object_byte) {
      return(position + 1L)
    }
    repeat {
      position <- .skip_json_whitespace(
        bytes = bytes,
        position = position
      )
      position <- .scan_json_string(
        bytes = bytes,
        position = position,
        label = label
      )
      position <- .skip_json_whitespace(
        bytes = bytes,
        position = position
      )
      if (position > n_bytes ||
          bytes[[position]] != .json_colon_byte) {
        stop_with(
          glue::glue(
            "Could not safely edit JSON specification {label}: ",
            "expected ':' at byte {position}."
          )
        )
      }
      position <- .scan_json_value(
        bytes = bytes,
        position = position + 1L,
        label = label
      )
      position <- .skip_json_whitespace(
        bytes = bytes,
        position = position
      )
      if (position > n_bytes) {
        stop_with(
          glue::glue(
            "Could not safely edit JSON specification {label}: ",
            "unterminated object."
          )
        )
      }
      byte <- bytes[[position]]
      if (byte == .json_comma_byte) {
        position <- position + 1L
        next
      }
      if (byte == .json_close_object_byte) {
        return(position + 1L)
      }
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "expected ',' or '}}' at byte {position}."
        )
      )
    }
  }

  if (byte == .json_open_array_byte) {
    position <- position + 1L
    position <- .skip_json_whitespace(
      bytes = bytes,
      position = position
    )
    if (position <= n_bytes &&
        bytes[[position]] == .json_close_array_byte) {
      return(position + 1L)
    }
    repeat {
      position <- .scan_json_value(
        bytes = bytes,
        position = position,
        label = label
      )
      position <- .skip_json_whitespace(
        bytes = bytes,
        position = position
      )
      if (position > n_bytes) {
        stop_with(
          glue::glue(
            "Could not safely edit JSON specification {label}: ",
            "unterminated array."
          )
        )
      }
      byte <- bytes[[position]]
      if (byte == .json_comma_byte) {
        position <- position + 1L
        next
      }
      if (byte == .json_close_array_byte) {
        return(position + 1L)
      }
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "expected ',' or ']' at byte {position}."
        )
      )
    }
  }

  token_start <- position
  while (position <= n_bytes) {
    byte <- bytes[[position]]
    if (byte %in% .json_whitespace_bytes ||
        byte == .json_comma_byte ||
        byte == .json_close_object_byte ||
        byte == .json_close_array_byte) {
      break
    }
    position <- position + 1L
  }
  if (position == token_start) {
    stop_with(
      glue::glue(
        "Could not safely edit JSON specification {label}: ",
        "empty value at byte {token_start}."
      )
    )
  }
  position
}

.find_json_member_span <- function(bytes, position, keys, label) {
  n_bytes <- length(bytes)
  path_label <- paste(keys, collapse = ".")
  position <- .skip_json_whitespace(
    bytes = bytes,
    position = position
  )
  if (position > n_bytes ||
      bytes[[position]] != .json_open_object_byte) {
    stop_with(
      glue::glue(
        "Could not safely edit JSON specification {label}: ",
        "expected an object while locating {path_label}."
      )
    )
  }
  position <- position + 1L
  found <- NULL
  seen_keys <- character(0)

  repeat {
    position <- .skip_json_whitespace(
      bytes = bytes,
      position = position
    )
    if (position > n_bytes) {
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "unterminated object while locating {path_label}."
        )
      )
    }
    if (bytes[[position]] == .json_close_object_byte) {
      return(list(span = found, end = position + 1L))
    }
    key_start <- position
    key_end <- .scan_json_string(
      bytes = bytes,
      position = position,
      label = label
    )
    key_text <- rawToChar(bytes[key_start:(key_end - 1L)])
    key <- tryCatch(
      jsonlite::fromJSON(txt = key_text, simplifyVector = TRUE),
      error = function(error) {
        stop_with(
          glue::glue(
            "Could not safely edit JSON specification {label}: ",
            "invalid object key near byte {key_start}."
          )
        )
      }
    )
    if (!is.character(key) || length(key) != 1L) {
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "object key near byte {key_start} is not a string."
        )
      )
    }
    if (key %in% seen_keys) {
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "duplicate object key '{key}'."
        )
      )
    }
    seen_keys <- c(seen_keys, key)

    position <- .skip_json_whitespace(
      bytes = bytes,
      position = key_end
    )
    if (position > n_bytes ||
        bytes[[position]] != .json_colon_byte) {
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "expected ':' after key '{key}'."
        )
      )
    }
    value_start <- .skip_json_whitespace(
      bytes = bytes,
      position = position + 1L
    )

    if (identical(key, keys[[1L]])) {
      if (length(keys) == 1L) {
        value_end <- .scan_json_value(
          bytes = bytes,
          position = value_start,
          label = label
        )
        found <- c(value_start, value_end - 1L)
        position <- value_end
      } else {
        nested <- .find_json_member_span(
          bytes = bytes,
          position = value_start,
          keys = keys[-1L],
          label = label
        )
        found <- nested$span
        position <- nested$end
      }
    } else {
      position <- .scan_json_value(
        bytes = bytes,
        position = value_start,
        label = label
      )
    }

    position <- .skip_json_whitespace(
      bytes = bytes,
      position = position
    )
    if (position > n_bytes) {
      stop_with(
        glue::glue(
          "Could not safely edit JSON specification {label}: ",
          "unterminated object."
        )
      )
    }
    byte <- bytes[[position]]
    if (byte == .json_comma_byte) {
      position <- position + 1L
      next
    }
    if (byte == .json_close_object_byte) {
      return(list(span = found, end = position + 1L))
    }
    stop_with(
      glue::glue(
        "Could not safely edit JSON specification {label}: ",
        "expected ',' or '}}' at byte {position}."
      )
    )
  }
}

.find_json_value_span <- function(bytes, keys, label) {
  result <- .find_json_member_span(
    bytes = bytes,
    position = 1L,
    keys = keys,
    label = label
  )
  if (is.null(result$span)) {
    stop_with(
      glue::glue(
        "Could not safely edit JSON specification {label}: ",
        "missing {paste(keys, collapse = '.')}."
      )
    )
  }
  result$span
}

.build_effective_simulator_spec <- function(
    base_spec_path,
    population_size) {
  if (!is.character(base_spec_path) ||
      length(base_spec_path) != 1L ||
      is.na(base_spec_path) ||
      !nzchar(trimws(base_spec_path))) {
    stop_with("base_spec_path must be a nonempty character scalar path.")
  }
  population_size <- coerce_population_size(
    value = population_size,
    label = "population_size"
  )
  if (!file.exists(base_spec_path) || dir.exists(base_spec_path)) {
    stop_with(
      glue::glue(
        "Base simulator specification does not exist: {base_spec_path}."
      )
    )
  }
  file_size <- as.numeric(file.info(base_spec_path)$size)
  if (is.na(file_size) || file_size < 1) {
    stop_with(
      glue::glue(
        "Base simulator specification is empty or unreadable: ",
        "{base_spec_path}."
      )
    )
  }
  bytes <- tryCatch(
    readBin(
      con = base_spec_path,
      what = "raw",
      n = file_size
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "Could not read base simulator specification {base_spec_path}: ",
          "{conditionMessage(error)}"
        )
      )
    }
  )
  if (length(bytes) != file_size) {
    stop_with(
      glue::glue(
        "Could not read the complete base simulator specification: ",
        "{base_spec_path}."
      )
    )
  }
  base_text <- rawToChar(bytes)
  base_spec <- tryCatch(
    jsonlite::fromJSON(txt = base_text, simplifyVector = FALSE),
    error = function(error) {
      stop_with(
        glue::glue(
          "Could not parse base simulator specification ",
          "{base_spec_path}: {conditionMessage(error)}"
        )
      )
    }
  )
  if (!is.list(base_spec) ||
      is.null(base_spec$population) ||
      !is.list(base_spec$population)) {
    stop_with(
      glue::glue(
        "Base simulator specification {base_spec_path} must contain ",
        "a population object with field n."
      )
    )
  }
  base_size <- coerce_population_size(
    value = base_spec$population$n,
    label = glue::glue(
      "Field population.n in {base_spec_path}"
    )
  )
  span <- .find_json_value_span(
    bytes = bytes,
    keys = c("population", "n"),
    label = base_spec_path
  )

  if (base_size == population_size) {
    effective_bytes <- bytes
  } else {
    replacement <- charToRaw(as.character(population_size))
    before <- if (span[[1L]] > 1L) {
      bytes[seq_len(span[[1L]] - 1L)]
    } else {
      raw(0)
    }
    after <- if (span[[2L]] < length(bytes)) {
      bytes[seq.int(span[[2L]] + 1L, length(bytes))]
    } else {
      raw(0)
    }
    effective_bytes <- c(before, replacement, after)
  }

  effective_spec <- tryCatch(
    jsonlite::fromJSON(
      txt = rawToChar(effective_bytes),
      simplifyVector = FALSE
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "Could not parse effective simulator specification for ",
          "{base_spec_path}: {conditionMessage(error)}"
        )
      )
    }
  )
  effective_size <- coerce_population_size(
    value = effective_spec$population$n,
    label = glue::glue(
      "Effective population.n derived from {base_spec_path}"
    )
  )
  if (!identical(effective_size, population_size)) {
    stop_with(
      glue::glue(
        "Effective population size {effective_size} does not match ",
        "requested size {population_size}."
      )
    )
  }
  base_without_size <- base_spec
  base_without_size$population$n <- NULL
  effective_without_size <- effective_spec
  effective_without_size$population$n <- NULL
  if (!identical(effective_without_size, base_without_size)) {
    stop_with(
      glue::glue(
        "Effective simulator specification derived from {base_spec_path} ",
        "differs outside population.n."
      )
    )
  }
  effective_bytes
}

write_effective_simulator_spec <- function(
    base_spec_path,
    population_size,
    output_path) {
  if (!is.character(output_path) ||
      length(output_path) != 1L ||
      is.na(output_path) ||
      !nzchar(trimws(output_path))) {
    stop_with("output_path must be a nonempty character scalar path.")
  }
  if (!dir.exists(dirname(output_path))) {
    stop_with(
      glue::glue(
        "Output directory for effective specification does not exist: ",
        "{dirname(output_path)}."
      )
    )
  }
  effective_bytes <- .build_effective_simulator_spec(
    base_spec_path = base_spec_path,
    population_size = population_size
  )
  written <- tryCatch(
    {
      writeBin(
        object = effective_bytes,
        con = output_path
      )
      TRUE
    },
    error = function(error) {
      stop_with(
        glue::glue(
          "Could not write effective simulator specification to ",
          "{output_path}: {conditionMessage(error)}"
        )
      )
    }
  )
  if (!isTRUE(written) || !file.exists(output_path)) {
    stop_with(
      glue::glue(
        "Effective simulator specification was not written: {output_path}."
      )
    )
  }
  written_size <- as.numeric(file.info(output_path)$size)
  if (is.na(written_size) ||
      written_size != length(effective_bytes)) {
    stop_with(
      glue::glue(
        "Effective simulator specification has an unexpected size: ",
        "{output_path}."
      )
    )
  }
  paste0(openssl::sha256(effective_bytes))
}

parse_simulation_args <- function(cli_args) {
  if (!is.character(cli_args)) {
    stop_with("cli_args must be a character vector.")
  }
  if (length(cli_args) > 2L) {
    stop_with(
      paste0(
        "Usage: Rscript scripts/generate_simulated_cohorts.R ",
        "[out_dir] [config_path]"
      )
    )
  }
  list(
    out_dir = if (length(cli_args) == 0L) {
      "simulation-output/gp-pilot"
    } else {
      cli_args[[1L]]
    },
    config_path = if (length(cli_args) < 2L) {
      "config/simulation.yaml"
    } else {
      cli_args[[2L]]
    }
  )
}

path_exists_or_symlink <- function(path) {
  if (file.exists(path) || dir.exists(path)) {
    return(TRUE)
  }
  link <- Sys.readlink(path)
  !is.na(link) && nzchar(link)
}

table_exists <- function(con, schema_name, table_name) {
  rows <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM information_schema.tables
    WHERE lower(table_schema) = lower(?)
      AND lower(table_name) = lower(?)
    ",
    params = list(schema_name, table_name)
  )
  as.integer(rows$n[[1L]]) > 0L
}

close_connection_safely <- function(con) {
  if (!is.null(con) && DBI::dbIsValid(con)) {
    try(
      DBI::dbDisconnect(con, shutdown = TRUE),
      silent = TRUE
    )
  }
  invisible(NULL)
}

coerce_spec_date <- function(value, label) {
  if (is.null(value) || length(value) != 1L) {
    stop_with(
      glue::glue("Spec field {label} must be a scalar date string.")
    )
  }
  parsed <- suppressWarnings(
    tryCatch(
      as.Date(as.character(value), format = "%Y-%m-%d"),
      error = function(error) as.Date(NA_character_)
    )
  )
  if (length(parsed) != 1L || is.na(parsed)) {
    stop_with(
      glue::glue("Spec field {label} is not a valid date: {value}.")
    )
  }
  parsed
}

validate_follow_up_rows <- function(con, table_name) {
  checks <- list(
    "one row per person" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM (
         SELECT person_id
         FROM {table_name}
         GROUP BY person_id
         HAVING COUNT(*) > 1
       ) AS duplicate_people"
    ),
    "required fields are non-null" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE person_id IS NULL
          OR cohort_definition_id IS NULL
          OR arm IS NULL
          OR index_date IS NULL
          OR age_years IS NULL
          OR observation_end_date IS NULL
          OR available_follow_up_end_date IS NULL
          OR follow_up_status IS NULL
          OR prior_peptic_ulcer IS NULL
          OR prior_gi_bleed IS NULL
          OR prior_hypertension IS NULL
          OR prior_cad IS NULL"
    ),
    "arm and cohort identifier agree" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE arm NOT IN ('celecoxib', 'non_selective_nsaid')
          OR (arm = 'celecoxib' AND cohort_definition_id <> 1)
          OR (arm = 'non_selective_nsaid' AND cohort_definition_id <> 2)"
    ),
    "follow-up status is recognized" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE follow_up_status NOT IN (
         'recorded_gi_bleed',
         'recorded_death_without_bleed',
         'observation_ended_without_recorded_event',
         'completed_without_recorded_event'
       )"
    ),
    "available follow-up interval is valid" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE observation_end_date < index_date
          OR available_follow_up_end_date < index_date
          OR available_follow_up_end_date > index_date + 365"
    ),
    "recorded death does not precede index" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE recorded_death_date IS NOT NULL
         AND recorded_death_date < index_date"
    ),
    "recorded bleed lies in days 1 to follow-up end" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE recorded_gi_bleed_date IS NOT NULL
         AND (
           recorded_gi_bleed_date <= index_date
           OR recorded_gi_bleed_date > available_follow_up_end_date
         )"
    ),
    "event status agrees with event date" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE (follow_up_status = 'recorded_gi_bleed'
              AND recorded_gi_bleed_date IS NULL)
          OR (follow_up_status <> 'recorded_gi_bleed'
              AND recorded_gi_bleed_date IS NOT NULL)"
    ),
    "available end follows the date rule" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE available_follow_up_end_date IS DISTINCT FROM LEAST(
         index_date + 365,
         observation_end_date,
         COALESCE(recorded_death_date, index_date + 365)
       )"
    ),
    "status follows the ordered classification" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE follow_up_status IS DISTINCT FROM (
         CASE
           WHEN recorded_gi_bleed_date IS NOT NULL
             THEN 'recorded_gi_bleed'
           WHEN recorded_death_date IS NOT NULL
             AND recorded_death_date <= index_date + 365
             AND recorded_death_date <= observation_end_date
             THEN 'recorded_death_without_bleed'
           WHEN observation_end_date < index_date + 365
             THEN 'observation_ended_without_recorded_event'
           ELSE 'completed_without_recorded_event'
         END
       )"
    )
  )

  for (check_name in names(checks)) {
    rows <- DBI::dbGetQuery(con, checks[[check_name]])
    n_bad <- as.numeric(rows$n[[1L]])
    if (!is.na(n_bad) && n_bad > 0) {
      stop_with(
        glue::glue(
          "Recorded follow-up validation failed for {table_name}: ",
          "{check_name} ({n_bad} row(s))."
        )
      )
    }
  }
  invisible(TRUE)
}

validate_on_treatment_rows <- function(con, table_name) {
  checks <- list(
    "one row per person" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM (
         SELECT person_id
         FROM {table_name}
         GROUP BY person_id
         HAVING COUNT(*) > 1
       ) AS duplicate_people"
    ),
    "required fields are non-null" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE person_id IS NULL
          OR cohort_definition_id IS NULL
          OR arm IS NULL
          OR index_date IS NULL
          OR age_years IS NULL
          OR observation_end_date IS NULL
          OR first_era_end_date IS NULL
          OR available_follow_up_end_date IS NULL
          OR follow_up_status IS NULL
          OR prior_peptic_ulcer IS NULL
          OR prior_gi_bleed IS NULL
          OR prior_hypertension IS NULL
          OR prior_cad IS NULL"
    ),
    "arm and cohort identifier agree" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE arm NOT IN ('celecoxib', 'non_selective_nsaid')
          OR (arm = 'celecoxib' AND cohort_definition_id <> 1)
          OR (arm = 'non_selective_nsaid' AND cohort_definition_id <> 2)"
    ),
    "follow-up status is recognized" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE follow_up_status NOT IN (
         'recorded_gi_bleed',
         'recorded_death_without_bleed',
         'observation_ended_without_recorded_event',
         'treatment_ended_without_recorded_event'
       )"
    ),
    "on-treatment follow-up interval is valid" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE observation_end_date < index_date
          OR first_era_end_date < index_date
          OR available_follow_up_end_date < index_date
          OR available_follow_up_end_date > first_era_end_date
          OR available_follow_up_end_date > observation_end_date"
    ),
    "recorded death does not precede index" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE recorded_death_date IS NOT NULL
         AND recorded_death_date < index_date"
    ),
    "recorded bleed lies in days 1 to follow-up end" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE recorded_gi_bleed_date IS NOT NULL
         AND (
           recorded_gi_bleed_date <= index_date
           OR recorded_gi_bleed_date > available_follow_up_end_date
         )"
    ),
    "event status agrees with event date" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE (follow_up_status = 'recorded_gi_bleed'
              AND recorded_gi_bleed_date IS NULL)
          OR (follow_up_status <> 'recorded_gi_bleed'
              AND recorded_gi_bleed_date IS NOT NULL)"
    ),
    "available end follows the date rule" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE available_follow_up_end_date IS DISTINCT FROM LEAST(
         first_era_end_date,
         observation_end_date,
         COALESCE(recorded_death_date, first_era_end_date)
       )"
    ),
    "status follows the ordered classification" = glue::glue(
      "SELECT COUNT(*) AS n
       FROM {table_name}
       WHERE follow_up_status IS DISTINCT FROM (
         CASE
           WHEN recorded_gi_bleed_date IS NOT NULL
             THEN 'recorded_gi_bleed'
           WHEN recorded_death_date IS NOT NULL
             AND recorded_death_date <= first_era_end_date
             AND recorded_death_date <= observation_end_date
             THEN 'recorded_death_without_bleed'
           WHEN observation_end_date < first_era_end_date
             THEN 'observation_ended_without_recorded_event'
           ELSE 'treatment_ended_without_recorded_event'
         END
       )"
    )
  )

  for (check_name in names(checks)) {
    rows <- DBI::dbGetQuery(con, checks[[check_name]])
    n_bad <- as.numeric(rows$n[[1L]])
    if (!is.na(n_bad) && n_bad > 0) {
      stop_with(
        glue::glue(
          "Recorded on-treatment validation failed for {table_name}: ",
          "{check_name} ({n_bad} row(s))."
        )
      )
    }
  }
  invisible(TRUE)
}

create_observation_spells <- function(con) {
  if (!inherits(con, "DBIConnection") || !DBI::dbIsValid(con)) {
    stop_with("create_observation_spells() requires an open DuckDB connection.")
  }
  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE observation_spells AS
    WITH distinct_intervals AS (
      SELECT DISTINCT
        person_id,
        observation_period_start_date AS start_date,
        observation_period_end_date AS end_date
      FROM main.observation_period
    ),
    ordered AS (
      SELECT
        person_id,
        start_date,
        end_date,
        MAX(end_date) OVER (
          PARTITION BY person_id
          ORDER BY start_date, end_date
          ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS previous_max_end_date
      FROM distinct_intervals
    ),
    marked AS (
      SELECT
        person_id,
        start_date,
        end_date,
        CASE
          WHEN previous_max_end_date IS NULL
            OR date_diff('day', previous_max_end_date, start_date) > 1
            THEN 1
          ELSE 0
        END AS starts_new_spell
      FROM ordered
    ),
    numbered AS (
      SELECT
        person_id,
        start_date,
        end_date,
        SUM(starts_new_spell) OVER (
          PARTITION BY person_id
          ORDER BY start_date, end_date
          ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS spell_number
      FROM marked
    )
    SELECT
      person_id,
      spell_number,
      MIN(start_date) AS spell_start_date,
      MAX(end_date) AS spell_end_date
    FROM numbered
    GROUP BY person_id, spell_number
    "
  )
  invisible(NULL)
}

build_recorded_cohorts <- function(
    con,
    calendar_start,
    calendar_end,
    persistence_gap_days = 60L) {
  if (!inherits(con, "DBIConnection") || !DBI::dbIsValid(con)) {
    stop_with("build_recorded_cohorts() requires an open DuckDB connection.")
  }
  if (!inherits(calendar_start, "Date") ||
      length(calendar_start) != 1L ||
      is.na(calendar_start)) {
    stop_with(
      "calendar_start must be a nonmissing scalar Date for recorded cohorts."
    )
  }
  if (!inherits(calendar_end, "Date") ||
      length(calendar_end) != 1L ||
      is.na(calendar_end)) {
    stop_with(
      "calendar_end must be a nonmissing scalar Date for recorded cohorts."
    )
  }
  if (calendar_start > calendar_end) {
    stop_with(
      glue::glue(
        "Invalid calendar date range: calendar_start ({calendar_start}) ",
        "is after calendar_end ({calendar_end})."
      )
    )
  }
  persistence_gap_days <- coerce_persistence_gap_days(
    value = persistence_gap_days,
    label = "persistence_gap_days"
  )

  required_tables <- list(
    c("main", "person"),
    c("main", "observation_period"),
    c("main", "condition_occurrence"),
    c("main", "drug_exposure"),
    c("main", "drug_strength"),
    c("main", "concept_ancestor"),
    c("main", "death"),
    c("results", "cohort"),
    c("results", "cohort_definition")
  )
  missing_tables <- character(0)
  for (required in required_tables) {
    if (!table_exists(con, required[[1L]], required[[2L]])) {
      missing_tables <- c(
        missing_tables,
        as.character(glue::glue("{required[[1L]]}.{required[[2L]]}"))
      )
    }
  }
  if (length(missing_tables) > 0L) {
    stop_with(
      glue::glue(
        "Missing expected input table(s): ",
        "{glue::glue_collapse(missing_tables, sep = ', ')}."
      )
    )
  }

  DBI::dbBegin(con)
  committed <- FALSE
  on.exit(
    {
      if (!committed) {
        report_rollback_failure <- function(condition) {
          tryCatch(
            {
              rollback_message <- as.character(
                glue::glue(
                  "Recorded cohort rollback failed: ",
                  "{conditionMessage(condition)}"
                )
              )
              writeLines(
                text = rollback_message,
                con = stderr()
              )
            },
            error = function(diagnostic_error) invisible(NULL),
            warning = function(diagnostic_warning) invisible(NULL)
          )
          invisible(NULL)
        }
        tryCatch(
          {
            if (DBI::dbIsValid(con)) {
              tryCatch(
                DBI::dbRollback(con),
                error = report_rollback_failure,
                warning = report_rollback_failure
              )
            }
          },
          error = report_rollback_failure,
          warning = report_rollback_failure
        )
      }
    },
    add = TRUE
  )

  for (result_table in c("results.cohort", "results.cohort_definition")) {
    rows <- DBI::dbGetQuery(
      con,
      as.character(glue::glue("SELECT COUNT(*) AS n FROM {result_table}"))
    )
    n_existing <- as.numeric(rows$n[[1L]])
    if (!is.na(n_existing) && n_existing > 0) {
      stop_with(
        glue::glue(
          "Existing nonempty results table {result_table} ",
          "({n_existing} row(s)); refusing to overwrite it."
        )
      )
    }
  }
  for (result_table in c(
    "nsaid_follow_up",
    "nsaid_on_treatment",
    "cohort_on_treatment"
  )) {
    if (table_exists(con, "results", result_table)) {
      qualified_table <- as.character(
        glue::glue("results.{result_table}")
      )
      rows <- DBI::dbGetQuery(
        con,
        as.character(
          glue::glue(
            "SELECT COUNT(*) AS n FROM {qualified_table}"
          )
        )
      )
      n_existing <- as.numeric(rows$n[[1L]])
      if (!is.na(n_existing) && n_existing > 0) {
        stop_with(
          glue::glue(
            "Existing nonempty {qualified_table} ",
            "({n_existing} row(s)); refusing to overwrite it."
          )
        )
      }
      DBI::dbExecute(
        con,
        as.character(glue::glue("DROP TABLE {qualified_table}"))
      )
    }
  }

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE drug_arm_map AS
    WITH ingredients (
      cohort_definition_id,
      arm,
      ingredient_concept_id
    ) AS (
      VALUES
        (CAST(1 AS BIGINT), 'celecoxib', CAST(1118084 AS INTEGER)),
        (
          CAST(2 AS BIGINT),
          'non_selective_nsaid',
          CAST(1124300 AS INTEGER)
        ),
        (
          CAST(2 AS BIGINT),
          'non_selective_nsaid',
          CAST(1115008 AS INTEGER)
        ),
        (
          CAST(2 AS BIGINT),
          'non_selective_nsaid',
          CAST(1177480 AS INTEGER)
        )
    ),
    direct_map AS (
      SELECT
        ingredient_concept_id AS drug_concept_id,
        cohort_definition_id,
        arm
      FROM ingredients
    ),
    strength_map AS (
      SELECT DISTINCT
        ds.drug_concept_id,
        i.cohort_definition_id,
        i.arm
      FROM main.drug_strength AS ds
      INNER JOIN ingredients AS i
        ON ds.ingredient_concept_id = i.ingredient_concept_id
    ),
    ancestor_map AS (
      SELECT DISTINCT
        ca.descendant_concept_id AS drug_concept_id,
        i.cohort_definition_id,
        i.arm
      FROM main.concept_ancestor AS ca
      INNER JOIN ingredients AS i
        ON ca.ancestor_concept_id = i.ingredient_concept_id
    ),
    all_map AS (
      SELECT drug_concept_id, cohort_definition_id, arm
      FROM direct_map
      UNION
      SELECT drug_concept_id, cohort_definition_id, arm
      FROM strength_map
      UNION
      SELECT drug_concept_id, cohort_definition_id, arm
      FROM ancestor_map
    )
    SELECT DISTINCT drug_concept_id, cohort_definition_id, arm
    FROM all_map
    "
  )

  conflicts <- DBI::dbGetQuery(
    con,
    "
    SELECT
      drug_concept_id,
      STRING_AGG(DISTINCT arm, ', ') AS arms
    FROM drug_arm_map
    GROUP BY drug_concept_id
    HAVING COUNT(DISTINCT arm) > 1
    ORDER BY drug_concept_id
    "
  )
  if (nrow(conflicts) > 0L) {
    details <- as.character(
      glue::glue("{conflicts$drug_concept_id} ({conflicts$arms})")
    )
    stop_with(
      glue::glue(
        "Drug concept(s) map to both arms: ",
        "{glue::glue_collapse(details, sep = '; ')}."
      )
    )
  }

  anchor_ids <- c(19029025L, 40162359L, 19019273L, 19019072L)
  anchor_arms <- c(
    "celecoxib",
    "non_selective_nsaid",
    "non_selective_nsaid",
    "non_selective_nsaid"
  )
  anchor_rows <- DBI::dbGetQuery(
    con,
    "
    SELECT drug_concept_id, arm
    FROM drug_arm_map
    WHERE drug_concept_id IN (19029025, 40162359, 19019273, 19019072)
    "
  )
  for (index in seq_along(anchor_ids)) {
    anchor_id <- anchor_ids[[index]]
    expected_arm <- anchor_arms[[index]]
    observed <- anchor_rows$arm[anchor_rows$drug_concept_id == anchor_id]
    if (length(observed) != 1L || observed[[1L]] != expected_arm) {
      observed_text <- if (length(observed) == 0L) {
        "<missing>"
      } else {
        as.character(glue::glue_collapse(observed, sep = ", "))
      }
      stop_with(
        glue::glue(
          "Bundled drug product {anchor_id} must map to {expected_arm}; ",
          "observed: {observed_text}."
        )
      )
    }
  }

  bad_intervals <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n_bad
    FROM main.drug_exposure AS de
    INNER JOIN drug_arm_map AS map
      ON de.drug_concept_id = map.drug_concept_id
    WHERE de.drug_exposure_start_date IS NULL
       OR de.drug_exposure_end_date IS NULL
       OR de.drug_exposure_end_date < de.drug_exposure_start_date
    "
  )
  n_bad_intervals <- as.numeric(bad_intervals$n_bad[[1L]])
  if (!is.na(n_bad_intervals) && n_bad_intervals > 0) {
    stop_with(
      glue::glue(
        "Mapped drug exposures contain missing or reversed intervals ",
        "({n_bad_intervals} row(s))."
      )
    )
  }

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE mapped_drug_exposures AS
    SELECT
      de.person_id,
      map.drug_concept_id,
      map.cohort_definition_id,
      map.arm,
      de.drug_exposure_start_date AS start_date,
      de.drug_exposure_end_date AS end_date
    FROM main.drug_exposure AS de
    INNER JOIN drug_arm_map AS map
      ON de.drug_concept_id = map.drug_concept_id
    "
  )

  missing_births <- DBI::dbGetQuery(
    con,
    "
    SELECT DISTINCT mapped.person_id
    FROM mapped_drug_exposures AS mapped
    LEFT JOIN main.person AS person
      ON person.person_id = mapped.person_id
    WHERE person.person_id IS NULL
       OR CAST(person.birth_datetime AS DATE) IS NULL
    ORDER BY mapped.person_id
    "
  )
  if (nrow(missing_births) > 0L) {
    displayed <- utils::head(missing_births$person_id, 10L)
    stop_with(
      glue::glue(
        "Missing person row or birth date for ",
        "{nrow(missing_births)} person(s) with a mapped study-drug start: ",
        "{glue::glue_collapse(displayed, sep = ', ')}."
      )
    )
  }

  bad_observation_periods <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n_bad
    FROM main.observation_period
    WHERE observation_period_start_date IS NULL
       OR observation_period_end_date IS NULL
       OR observation_period_end_date < observation_period_start_date
    "
  )
  n_bad_observation_periods <- as.numeric(
    bad_observation_periods$n_bad[[1L]]
  )
  if (!is.na(n_bad_observation_periods) && n_bad_observation_periods > 0) {
    stop_with(
      glue::glue(
        "Observation periods contain missing or reversed dates ",
        "({n_bad_observation_periods} row(s))."
      )
    )
  }

  create_observation_spells(con)

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE mapped_drug_starts AS
    SELECT
      person_id,
      start_date,
      MIN(arm) AS arm,
      MIN(cohort_definition_id) AS cohort_definition_id,
      COUNT(DISTINCT arm) AS arm_count
    FROM mapped_drug_exposures
    GROUP BY person_id, start_date
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE eligible_candidates AS
    SELECT
      starts.person_id,
      starts.cohort_definition_id,
      starts.arm,
      starts.start_date AS index_date,
      CAST(
        date_diff(
          'day',
          CAST(person.birth_datetime AS DATE),
          starts.start_date
        ) AS DOUBLE
      ) / 365.25 AS age_years,
      person.gender_concept_id,
      spell.spell_end_date AS observation_end_date
    FROM mapped_drug_starts AS starts
    INNER JOIN main.person AS person
      ON person.person_id = starts.person_id
    INNER JOIN observation_spells AS spell
      ON spell.person_id = starts.person_id
    WHERE starts.arm_count = 1
      AND starts.start_date >= CAST(? AS DATE)
      AND starts.start_date < CAST(? AS DATE)
      AND (
        CAST(
          date_diff(
            'day',
            CAST(person.birth_datetime AS DATE),
            starts.start_date
          ) AS DOUBLE
        ) / 365.25
      ) >= 18
      AND spell.spell_start_date <= starts.start_date - 365
      AND spell.spell_end_date >= starts.start_date
      AND EXISTS (
        SELECT 1
        FROM main.condition_occurrence AS oa
        WHERE oa.person_id = starts.person_id
          AND oa.condition_concept_id = 80180
          AND oa.condition_start_date < starts.start_date
      )
      AND NOT EXISTS (
        SELECT 1
        FROM mapped_drug_exposures AS prior
        WHERE prior.person_id = starts.person_id
          AND prior.start_date <= starts.start_date - 1
          AND prior.end_date >= starts.start_date - 365
      )
    ",
    params = list(calendar_start, calendar_end)
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE selected_cohort AS
    WITH ranked AS (
      SELECT
        person_id,
        cohort_definition_id,
        arm,
        index_date,
        age_years,
        gender_concept_id,
        observation_end_date,
        ROW_NUMBER() OVER (
          PARTITION BY person_id
          ORDER BY index_date
        ) AS candidate_rank
      FROM eligible_candidates
    )
    SELECT
      person_id,
      cohort_definition_id,
      arm,
      index_date,
      age_years,
      gender_concept_id,
      observation_end_date
    FROM ranked
    WHERE candidate_rank = 1
    "
  )

  early_deaths <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n_bad
    FROM selected_cohort AS selected
    INNER JOIN (
      SELECT person_id, MIN(death_date) AS recorded_death_date
      FROM main.death
      GROUP BY person_id
    ) AS death
      ON death.person_id = selected.person_id
    WHERE death.recorded_death_date < selected.index_date
    "
  )
  n_early_deaths <- as.numeric(early_deaths$n_bad[[1L]])
  if (!is.na(n_early_deaths) && n_early_deaths > 0) {
    stop_with(
      glue::glue(
        "Earliest recorded death precedes index for ",
        "{n_early_deaths} selected person(s)."
      )
    )
  }

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE baseline_flags AS
    SELECT
      selected.person_id,
      MAX(
        CASE
          WHEN condition.condition_concept_id = 4027663 THEN 1
          ELSE 0
        END
      ) = 1 AS prior_peptic_ulcer,
      MAX(
        CASE
          WHEN condition.condition_concept_id = 192671 THEN 1
          ELSE 0
        END
      ) = 1 AS prior_gi_bleed,
      MAX(
        CASE
          WHEN condition.condition_concept_id = 320128 THEN 1
          ELSE 0
        END
      ) = 1 AS prior_hypertension,
      MAX(
        CASE
          WHEN condition.condition_concept_id = 317576 THEN 1
          ELSE 0
        END
      ) = 1 AS prior_cad
    FROM selected_cohort AS selected
    LEFT JOIN main.condition_occurrence AS condition
      ON condition.person_id = selected.person_id
     AND condition.condition_concept_id IN (
       4027663,
       192671,
       320128,
       317576
     )
     AND condition.condition_start_date < selected.index_date
    GROUP BY selected.person_id
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE follow_up_base AS
    SELECT
      selected.person_id,
      selected.cohort_definition_id,
      selected.arm,
      selected.index_date,
      selected.age_years,
      selected.gender_concept_id,
      selected.observation_end_date,
      death.recorded_death_date,
      selected.index_date + 365 AS horizon_date,
      LEAST(
        selected.index_date + 365,
        selected.observation_end_date,
        COALESCE(
          death.recorded_death_date,
          selected.index_date + 365
        )
      ) AS available_follow_up_end_date
    FROM selected_cohort AS selected
    LEFT JOIN (
      SELECT person_id, MIN(death_date) AS recorded_death_date
      FROM main.death
      GROUP BY person_id
    ) AS death
      ON death.person_id = selected.person_id
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE follow_up_with_bleed AS
    SELECT
      base.person_id,
      base.cohort_definition_id,
      base.arm,
      base.index_date,
      base.age_years,
      base.gender_concept_id,
      base.observation_end_date,
      base.recorded_death_date,
      base.horizon_date,
      base.available_follow_up_end_date,
      bleed.recorded_gi_bleed_date,
      CASE
        WHEN bleed.recorded_gi_bleed_date IS NOT NULL
          THEN 'recorded_gi_bleed'
        WHEN base.recorded_death_date IS NOT NULL
          AND base.recorded_death_date <= base.horizon_date
          AND base.recorded_death_date <= base.observation_end_date
          THEN 'recorded_death_without_bleed'
        WHEN base.observation_end_date < base.horizon_date
          THEN 'observation_ended_without_recorded_event'
        ELSE 'completed_without_recorded_event'
      END AS follow_up_status
    FROM follow_up_base AS base
    LEFT JOIN (
      SELECT
        base_inner.person_id,
        MIN(condition.condition_start_date) AS recorded_gi_bleed_date
      FROM follow_up_base AS base_inner
      INNER JOIN main.condition_occurrence AS condition
        ON condition.person_id = base_inner.person_id
       AND condition.condition_concept_id = 192671
       AND condition.condition_start_date > base_inner.index_date
       AND condition.condition_start_date <=
         base_inner.available_follow_up_end_date
      GROUP BY base_inner.person_id
    ) AS bleed
      ON bleed.person_id = base.person_id
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE recorded_follow_up AS
    SELECT
      follow_up.person_id,
      follow_up.cohort_definition_id,
      follow_up.arm,
      follow_up.index_date,
      follow_up.age_years,
      follow_up.gender_concept_id,
      follow_up.observation_end_date,
      follow_up.recorded_death_date,
      follow_up.available_follow_up_end_date,
      follow_up.recorded_gi_bleed_date,
      follow_up.follow_up_status,
      flags.prior_peptic_ulcer,
      flags.prior_gi_bleed,
      flags.prior_hypertension,
      flags.prior_cad
    FROM follow_up_with_bleed AS follow_up
    INNER JOIN baseline_flags AS flags
      ON flags.person_id = follow_up.person_id
    "
  )

  validate_follow_up_rows(con, "recorded_follow_up")

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE on_treatment_eras AS
    WITH distinct_exposures AS (
      SELECT DISTINCT
        selected.person_id,
        mapped.start_date,
        mapped.end_date
      FROM selected_cohort AS selected
      INNER JOIN mapped_drug_exposures AS mapped
        ON mapped.person_id = selected.person_id
       AND mapped.cohort_definition_id = selected.cohort_definition_id
       AND mapped.start_date >= selected.index_date
    ),
    ordered AS (
      SELECT
        person_id,
        start_date,
        end_date,
        MAX(end_date) OVER (
          PARTITION BY person_id
          ORDER BY start_date, end_date
          ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS previous_max_end_date
      FROM distinct_exposures
    ),
    marked AS (
      SELECT
        person_id,
        start_date,
        end_date,
        CASE
          WHEN previous_max_end_date IS NOT NULL
            AND date_diff(
              'day',
              previous_max_end_date,
              start_date
            ) > CAST(? AS BIGINT)
            THEN 1
          ELSE 0
        END AS starts_new_era
      FROM ordered
    ),
    numbered AS (
      SELECT
        person_id,
        start_date,
        end_date,
        SUM(starts_new_era) OVER (
          PARTITION BY person_id
          ORDER BY start_date, end_date
          ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS era_id
      FROM marked
    )
    SELECT
      person_id,
      MAX(end_date) AS first_era_end_date
    FROM numbered
    WHERE era_id = 0
    GROUP BY person_id
    ",
    params = list(persistence_gap_days)
  )

  era_coverage <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n_bad
    FROM selected_cohort AS selected
    FULL OUTER JOIN on_treatment_eras AS eras
      ON eras.person_id = selected.person_id
    WHERE selected.person_id IS NULL
       OR eras.person_id IS NULL
       OR eras.first_era_end_date IS NULL
       OR eras.first_era_end_date < selected.index_date
    "
  )
  n_bad_eras <- as.numeric(era_coverage$n_bad[[1L]])
  if (!is.na(n_bad_eras) && n_bad_eras > 0) {
    stop_with(
      glue::glue(
        "On-treatment era coverage between selected_cohort and ",
        "on_treatment_eras is not 1:1 ({n_bad_eras} row(s))."
      )
    )
  }

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE on_treatment_base AS
    SELECT
      selected.person_id,
      selected.cohort_definition_id,
      selected.arm,
      selected.index_date,
      selected.age_years,
      selected.gender_concept_id,
      selected.observation_end_date,
      death.recorded_death_date,
      eras.first_era_end_date,
      LEAST(
        eras.first_era_end_date,
        selected.observation_end_date,
        COALESCE(
          death.recorded_death_date,
          eras.first_era_end_date
        )
      ) AS available_follow_up_end_date
    FROM selected_cohort AS selected
    INNER JOIN on_treatment_eras AS eras
      ON eras.person_id = selected.person_id
    LEFT JOIN (
      SELECT person_id, MIN(death_date) AS recorded_death_date
      FROM main.death
      GROUP BY person_id
    ) AS death
      ON death.person_id = selected.person_id
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE on_treatment_with_bleed AS
    SELECT
      base.person_id,
      base.cohort_definition_id,
      base.arm,
      base.index_date,
      base.age_years,
      base.gender_concept_id,
      base.observation_end_date,
      base.recorded_death_date,
      base.first_era_end_date,
      base.available_follow_up_end_date,
      bleed.recorded_gi_bleed_date,
      CASE
        WHEN bleed.recorded_gi_bleed_date IS NOT NULL
          THEN 'recorded_gi_bleed'
        WHEN base.recorded_death_date IS NOT NULL
          AND base.recorded_death_date <= base.first_era_end_date
          AND base.recorded_death_date <= base.observation_end_date
          THEN 'recorded_death_without_bleed'
        WHEN base.observation_end_date < base.first_era_end_date
          THEN 'observation_ended_without_recorded_event'
        ELSE 'treatment_ended_without_recorded_event'
      END AS follow_up_status
    FROM on_treatment_base AS base
    LEFT JOIN (
      SELECT
        base_inner.person_id,
        MIN(condition.condition_start_date) AS recorded_gi_bleed_date
      FROM on_treatment_base AS base_inner
      INNER JOIN main.condition_occurrence AS condition
        ON condition.person_id = base_inner.person_id
       AND condition.condition_concept_id = 192671
       AND condition.condition_start_date > base_inner.index_date
       AND condition.condition_start_date <=
         base_inner.available_follow_up_end_date
      GROUP BY base_inner.person_id
    ) AS bleed
      ON bleed.person_id = base.person_id
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE OR REPLACE TEMP TABLE recorded_on_treatment AS
    SELECT
      follow_up.person_id,
      follow_up.cohort_definition_id,
      follow_up.arm,
      follow_up.index_date,
      follow_up.age_years,
      follow_up.gender_concept_id,
      follow_up.observation_end_date,
      follow_up.recorded_death_date,
      follow_up.first_era_end_date,
      follow_up.available_follow_up_end_date,
      follow_up.recorded_gi_bleed_date,
      follow_up.follow_up_status,
      flags.prior_peptic_ulcer,
      flags.prior_gi_bleed,
      flags.prior_hypertension,
      flags.prior_cad
    FROM on_treatment_with_bleed AS follow_up
    INNER JOIN baseline_flags AS flags
      ON flags.person_id = follow_up.person_id
    "
  )

  validate_on_treatment_rows(con, "recorded_on_treatment")

  DBI::dbExecute(
    con,
    "
    CREATE TABLE results.nsaid_follow_up (
      person_id BIGINT NOT NULL,
      cohort_definition_id BIGINT NOT NULL,
      arm VARCHAR NOT NULL,
      index_date DATE NOT NULL,
      age_years DOUBLE NOT NULL,
      gender_concept_id INTEGER,
      observation_end_date DATE NOT NULL,
      recorded_death_date DATE,
      available_follow_up_end_date DATE NOT NULL,
      recorded_gi_bleed_date DATE,
      follow_up_status VARCHAR NOT NULL,
      prior_peptic_ulcer BOOLEAN NOT NULL,
      prior_gi_bleed BOOLEAN NOT NULL,
      prior_hypertension BOOLEAN NOT NULL,
      prior_cad BOOLEAN NOT NULL
    )
    "
  )

  DBI::dbExecute(
    con,
    "
    INSERT INTO results.nsaid_follow_up (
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
    SELECT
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
    FROM recorded_follow_up
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE TABLE results.nsaid_on_treatment (
      person_id BIGINT NOT NULL,
      cohort_definition_id BIGINT NOT NULL,
      arm VARCHAR NOT NULL,
      index_date DATE NOT NULL,
      age_years DOUBLE NOT NULL,
      gender_concept_id INTEGER,
      observation_end_date DATE NOT NULL,
      recorded_death_date DATE,
      first_era_end_date DATE NOT NULL,
      available_follow_up_end_date DATE NOT NULL,
      recorded_gi_bleed_date DATE,
      follow_up_status VARCHAR NOT NULL,
      prior_peptic_ulcer BOOLEAN NOT NULL,
      prior_gi_bleed BOOLEAN NOT NULL,
      prior_hypertension BOOLEAN NOT NULL,
      prior_cad BOOLEAN NOT NULL
    )
    "
  )

  DBI::dbExecute(
    con,
    "
    INSERT INTO results.nsaid_on_treatment (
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
    SELECT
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
    FROM recorded_on_treatment
    "
  )

  DBI::dbExecute(
    con,
    "
    INSERT INTO results.cohort_definition (
      cohort_definition_id,
      cohort_definition_name,
      cohort_definition_description,
      definition_type_concept_id,
      cohort_definition_syntax,
      subject_concept_id,
      cohort_initiation_date
    )
    VALUES
      (
        CAST(1 AS BIGINT),
        'Celecoxib initiators',
        'First eligible recorded celecoxib initiation per person ' ||
          'under the recorded NSAID protocol implemented in ' ||
          'scripts/generate_simulated_cohorts.R.',
        CAST(0 AS INTEGER),
        CAST(NULL AS VARCHAR),
        CAST(0 AS INTEGER),
        CAST(NULL AS DATE)
      ),
      (
        CAST(2 AS BIGINT),
        'Non-selective NSAID initiators',
        'First eligible recorded non-selective NSAID ' ||
          '(diclofenac, naproxen, or ibuprofen) initiation per person ' ||
          'under the recorded NSAID protocol implemented in ' ||
          'scripts/generate_simulated_cohorts.R.',
        CAST(0 AS INTEGER),
        CAST(NULL AS VARCHAR),
        CAST(0 AS INTEGER),
        CAST(NULL AS DATE)
      )
    "
  )

  DBI::dbExecute(
    con,
    "
    INSERT INTO results.cohort (
      cohort_definition_id,
      subject_id,
      cohort_start_date,
      cohort_end_date
    )
    SELECT
      cohort_definition_id,
      person_id,
      index_date,
      available_follow_up_end_date
    FROM results.nsaid_follow_up
    "
  )

  DBI::dbExecute(
    con,
    "
    CREATE TABLE results.cohort_on_treatment (
      cohort_definition_id BIGINT NOT NULL,
      subject_id BIGINT NOT NULL,
      cohort_start_date DATE NOT NULL,
      cohort_end_date DATE NOT NULL
    )
    "
  )

  DBI::dbExecute(
    con,
    "
    INSERT INTO results.cohort_on_treatment (
      cohort_definition_id,
      subject_id,
      cohort_start_date,
      cohort_end_date
    )
    SELECT
      cohort_definition_id,
      person_id,
      index_date,
      available_follow_up_end_date
    FROM results.nsaid_on_treatment
    "
  )

  validate_follow_up_rows(con, "results.nsaid_follow_up")
  validate_on_treatment_rows(con, "results.nsaid_on_treatment")

  definitions <- DBI::dbGetQuery(
    con,
    "
    SELECT
      cohort_definition_id,
      cohort_definition_name,
      cohort_definition_description,
      definition_type_concept_id,
      cohort_definition_syntax,
      subject_concept_id,
      cohort_initiation_date
    FROM results.cohort_definition
    ORDER BY cohort_definition_id
    "
  )
  definitions_ok <- nrow(definitions) == 2L &&
    identical(as.integer(definitions$cohort_definition_id), c(1L, 2L)) &&
    identical(
      as.character(definitions$cohort_definition_name),
      c("Celecoxib initiators", "Non-selective NSAID initiators")
    ) &&
    all(
      !is.na(definitions$cohort_definition_description) &
        nzchar(definitions$cohort_definition_description) &
        grepl(
          "scripts/generate_simulated_cohorts.R",
          definitions$cohort_definition_description,
          fixed = TRUE
        )
    ) &&
    all(definitions$definition_type_concept_id == 0L) &&
    all(is.na(definitions$cohort_definition_syntax)) &&
    all(definitions$subject_concept_id == 0L) &&
    all(is.na(definitions$cohort_initiation_date))
  if (!definitions_ok) {
    stop_with(
      "results.cohort_definition does not contain the two protocol definitions."
    )
  }

  duplicate_cohort_rows <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM (
      SELECT subject_id
      FROM results.cohort
      GROUP BY subject_id
      HAVING COUNT(*) > 1
    ) AS duplicate_people
    "
  )
  if (as.numeric(duplicate_cohort_rows$n[[1L]]) > 0) {
    stop_with("results.cohort contains more than one row per person.")
  }

  mismatched_rows <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM results.cohort AS cohort
    FULL OUTER JOIN results.nsaid_follow_up AS follow_up
      ON cohort.subject_id = follow_up.person_id
    WHERE cohort.subject_id IS NULL
       OR follow_up.person_id IS NULL
       OR cohort.cohort_definition_id <> follow_up.cohort_definition_id
       OR cohort.cohort_start_date <> follow_up.index_date
       OR cohort.cohort_end_date <>
         follow_up.available_follow_up_end_date
    "
  )
  if (as.numeric(mismatched_rows$n[[1L]]) > 0) {
    stop_with(
      glue::glue(
        "results.cohort and results.nsaid_follow_up disagree on ",
        "identifier, arm, or dates."
      )
    )
  }

  duplicate_cohort_on_treatment_rows <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM (
      SELECT subject_id
      FROM results.cohort_on_treatment
      GROUP BY subject_id
      HAVING COUNT(*) > 1
    ) AS duplicate_people
    "
  )
  if (as.numeric(duplicate_cohort_on_treatment_rows$n[[1L]]) > 0) {
    stop_with(
      "results.cohort_on_treatment contains more than one row per person."
    )
  }

  mismatched_on_treatment_rows <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM results.cohort_on_treatment AS cohort
    FULL OUTER JOIN results.nsaid_on_treatment AS follow_up
      ON cohort.subject_id = follow_up.person_id
    WHERE cohort.subject_id IS NULL
       OR follow_up.person_id IS NULL
       OR cohort.cohort_definition_id <> follow_up.cohort_definition_id
       OR cohort.cohort_start_date <> follow_up.index_date
       OR cohort.cohort_end_date <>
         follow_up.available_follow_up_end_date
    "
  )
  if (as.numeric(mismatched_on_treatment_rows$n[[1L]]) > 0) {
    stop_with(
      glue::glue(
        "results.cohort_on_treatment and results.nsaid_on_treatment ",
        "disagree on identifier, arm, or dates."
      )
    )
  }

  cross_mode_mismatched_rows <- DBI::dbGetQuery(
    con,
    "
    SELECT COUNT(*) AS n
    FROM results.nsaid_follow_up AS itt
    FULL OUTER JOIN results.nsaid_on_treatment AS on_treatment
      ON on_treatment.person_id = itt.person_id
    WHERE itt.person_id IS NULL
       OR on_treatment.person_id IS NULL
       OR itt.cohort_definition_id IS DISTINCT FROM
         on_treatment.cohort_definition_id
       OR itt.arm IS DISTINCT FROM on_treatment.arm
       OR itt.index_date IS DISTINCT FROM on_treatment.index_date
       OR itt.age_years IS DISTINCT FROM on_treatment.age_years
       OR itt.gender_concept_id IS DISTINCT FROM
         on_treatment.gender_concept_id
       OR itt.observation_end_date IS DISTINCT FROM
         on_treatment.observation_end_date
       OR itt.recorded_death_date IS DISTINCT FROM
         on_treatment.recorded_death_date
       OR itt.prior_peptic_ulcer IS DISTINCT FROM
         on_treatment.prior_peptic_ulcer
       OR itt.prior_gi_bleed IS DISTINCT FROM
         on_treatment.prior_gi_bleed
       OR itt.prior_hypertension IS DISTINCT FROM
         on_treatment.prior_hypertension
       OR itt.prior_cad IS DISTINCT FROM on_treatment.prior_cad
    "
  )
  if (as.numeric(cross_mode_mismatched_rows$n[[1L]]) > 0) {
    stop_with(
      glue::glue(
        "Cross-mode parity check failed: results.nsaid_follow_up and ",
        "results.nsaid_on_treatment disagree on person, arm, ",
        "demographics, censoring inputs, or baseline flags."
      )
    )
  }

  DBI::dbCommit(con)
  committed <- TRUE
  invisible(NULL)
}

summarise_recorded_cohorts <- function(con, source_persons, spec_sha256) {
  if (!inherits(con, "DBIConnection") || !DBI::dbIsValid(con)) {
    stop_with("summarise_recorded_cohorts() requires an open connection.")
  }
  if (!is.numeric(source_persons) ||
      length(source_persons) != 1L ||
      is.na(source_persons) ||
      !is.finite(source_persons) ||
      source_persons < 0 ||
      source_persons != floor(source_persons)) {
    stop_with("source_persons must be a nonnegative integer-valued number.")
  }
  if (source_persons > .Machine$integer.max) {
    stop_with("source_persons exceeds the supported integer range.")
  }
  if (!is.character(spec_sha256) ||
      length(spec_sha256) != 1L ||
      is.na(spec_sha256) ||
      !nzchar(spec_sha256)) {
    stop_with("spec_sha256 must be a nonempty character scalar.")
  }
  if (!table_exists(con, "results", "nsaid_follow_up")) {
    stop_with("Input table is missing: results.nsaid_follow_up.")
  }
  if (!table_exists(con, "results", "cohort")) {
    stop_with("Input table is missing: results.cohort.")
  }
  if (!table_exists(con, "results", "nsaid_on_treatment")) {
    stop_with("Input table is missing: results.nsaid_on_treatment.")
  }
  if (!table_exists(con, "results", "cohort_on_treatment")) {
    stop_with("Input table is missing: results.cohort_on_treatment.")
  }

  validate_identifier_column <- function(
      table_name,
      column_name,
      allowed_types,
      allowed_values_sql,
      allowed_values_text) {
    allowed_types_sql <- paste0(
      "'",
      allowed_types,
      "'",
      collapse = ", "
    )
    allowed_types_text <- paste(allowed_types, collapse = ", ")
    rows <- DBI::dbGetQuery(
      conn = con,
      statement = as.character(
        glue::glue(
          "SELECT ",
          "COUNT(*) FILTER (WHERE ",
          "{column_name} IS NULL ",
          "OR typeof({column_name}) NOT IN ({allowed_types_sql}) ",
          "OR TRY_CAST({column_name} AS VARCHAR) ",
          "NOT IN ({allowed_values_sql})) AS n_bad, ",
          "typeof(ANY_VALUE({column_name})) AS column_type ",
          "FROM {table_name}"
        )
      )
    )
    n_bad <- as.numeric(rows$n_bad[[1L]])
    column_type <- as.character(rows$column_type[[1L]])
    if (!is.na(n_bad) && n_bad > 0) {
      stop_with(
        glue::glue(
          "Invalid {column_name} identifier value(s) in {table_name} ",
          "({n_bad} row(s)); {column_name} must not be NULL or missing ",
          "and must match one of: {allowed_values_text}. ",
          "(Allowed column type(s): {allowed_types_text}; ",
          "observed: {column_type}.)"
        )
      )
    }
    if (!is.na(column_type) &&
        !column_type %in% allowed_types) {
      stop_with(
        glue::glue(
          "Invalid {column_name} identifier column type in {table_name}; ",
          "{column_name} must match one of: {allowed_types_text} ",
          "(observed: {column_type})."
        )
      )
    }
    invisible(TRUE)
  }

  for (follow_up_table in c(
    "results.nsaid_follow_up",
    "results.nsaid_on_treatment"
  )) {
    validate_identifier_column(
      table_name = follow_up_table,
      column_name = "arm",
      allowed_types = "VARCHAR",
      allowed_values_sql = "'celecoxib', 'non_selective_nsaid'",
      allowed_values_text = "celecoxib, non_selective_nsaid"
    )
    validate_identifier_column(
      table_name = follow_up_table,
      column_name = "cohort_definition_id",
      allowed_types = c("BIGINT", "INTEGER"),
      allowed_values_sql = "'1', '2'",
      allowed_values_text = "1, 2"
    )
    agreement_rows <- DBI::dbGetQuery(
      conn = con,
      statement = as.character(
        glue::glue(
          "SELECT COUNT(*) AS n_bad ",
          "FROM {follow_up_table} ",
          "WHERE (arm = 'celecoxib' ",
          "AND cohort_definition_id <> 1) ",
          "OR (arm = 'non_selective_nsaid' ",
          "AND cohort_definition_id <> 2)"
        )
      )
    )
    n_disagree <- as.numeric(agreement_rows$n_bad[[1L]])
    if (!is.na(n_disagree) && n_disagree > 0) {
      stop_with(
        glue::glue(
          "Arm and cohort identifiers disagree in {follow_up_table} ",
          "({n_disagree} row(s)); celecoxib requires ",
          "cohort_definition_id 1 and non_selective_nsaid requires ",
          "cohort_definition_id 2."
        )
      )
    }
  }
  for (cohort_table in c(
    "results.cohort",
    "results.cohort_on_treatment"
  )) {
    validate_identifier_column(
      table_name = cohort_table,
      column_name = "cohort_definition_id",
      allowed_types = c("BIGINT", "INTEGER"),
      allowed_values_sql = "'1', '2'",
      allowed_values_text = "1, 2"
    )
  }

  follow_up_counts <- DBI::dbGetQuery(
    con,
    "
    SELECT
      COUNT(*) AS n_rows,
      COUNT(DISTINCT person_id) AS n_distinct
    FROM results.nsaid_follow_up
    "
  )
  if (as.numeric(follow_up_counts$n_rows[[1L]]) !=
      as.numeric(follow_up_counts$n_distinct[[1L]])) {
    stop_with(
      "Recorded follow-up rows are not disjoint by person."
    )
  }

  cohort_counts <- DBI::dbGetQuery(
    con,
    "
    SELECT
      COUNT(*) AS n_rows,
      COUNT(DISTINCT subject_id) AS n_distinct
    FROM results.cohort
    "
  )
  if (as.numeric(cohort_counts$n_rows[[1L]]) !=
      as.numeric(cohort_counts$n_distinct[[1L]])) {
    stop_with("Cohort rows are not disjoint by person.")
  }

  on_treatment_counts <- DBI::dbGetQuery(
    con,
    "
    SELECT
      COUNT(*) AS n_rows,
      COUNT(DISTINCT person_id) AS n_distinct
    FROM results.nsaid_on_treatment
    "
  )
  if (as.numeric(on_treatment_counts$n_rows[[1L]]) !=
      as.numeric(on_treatment_counts$n_distinct[[1L]])) {
    stop_with(
      "Recorded on-treatment rows are not disjoint by person."
    )
  }

  cohort_on_treatment_counts <- DBI::dbGetQuery(
    con,
    "
    SELECT
      COUNT(*) AS n_rows,
      COUNT(DISTINCT subject_id) AS n_distinct
    FROM results.cohort_on_treatment
    "
  )
  if (as.numeric(cohort_on_treatment_counts$n_rows[[1L]]) !=
      as.numeric(cohort_on_treatment_counts$n_distinct[[1L]])) {
    stop_with(
      "On-treatment cohort rows are not disjoint by person."
    )
  }

  summary <- DBI::dbGetQuery(
    con,
    "
    WITH arm_aggregates AS (
      SELECT
        arm,
        COUNT(*) AS n_eligible,
        AVG(age_years ORDER BY person_id) AS mean_age_years,
        CASE
          WHEN COUNT(*) < 2 THEN NULL
          ELSE STDDEV_SAMP(age_years ORDER BY person_id)
        END AS sd_age_years,
        COUNT(*) FILTER (
          WHERE gender_concept_id = 8532
        ) AS n_female,
        COUNT(*) FILTER (
          WHERE gender_concept_id IN (8532, 8507)
        ) AS n_known_sex,
        COUNT(*) FILTER (
          WHERE prior_peptic_ulcer
        ) AS n_prior_peptic_ulcer,
        COUNT(*) FILTER (
          WHERE prior_gi_bleed
        ) AS n_prior_gi_bleed,
        COUNT(*) FILTER (
          WHERE prior_hypertension
        ) AS n_prior_hypertension,
        COUNT(*) FILTER (
          WHERE prior_cad
        ) AS n_prior_cad,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_gi_bleed'
        ) AS n_recorded_gi_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_death_without_bleed'
        ) AS n_recorded_death_without_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status =
            'observation_ended_without_recorded_event'
        ) AS n_observation_ended_without_recorded_event,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'completed_without_recorded_event'
        ) AS n_completed_without_recorded_event,
        MEDIAN(
          CAST(
            date_diff(
              'day',
              index_date,
              available_follow_up_end_date
            ) AS DOUBLE
          )
        ) AS median_available_follow_up_days
      FROM results.nsaid_follow_up
      GROUP BY arm
    ),
    overall_aggregate AS (
      SELECT
        'overall' AS arm,
        COUNT(*) AS n_eligible,
        AVG(age_years ORDER BY person_id) AS mean_age_years,
        CASE
          WHEN COUNT(*) < 2 THEN NULL
          ELSE STDDEV_SAMP(age_years ORDER BY person_id)
        END AS sd_age_years,
        COUNT(*) FILTER (
          WHERE gender_concept_id = 8532
        ) AS n_female,
        COUNT(*) FILTER (
          WHERE gender_concept_id IN (8532, 8507)
        ) AS n_known_sex,
        COUNT(*) FILTER (
          WHERE prior_peptic_ulcer
        ) AS n_prior_peptic_ulcer,
        COUNT(*) FILTER (
          WHERE prior_gi_bleed
        ) AS n_prior_gi_bleed,
        COUNT(*) FILTER (
          WHERE prior_hypertension
        ) AS n_prior_hypertension,
        COUNT(*) FILTER (
          WHERE prior_cad
        ) AS n_prior_cad,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_gi_bleed'
        ) AS n_recorded_gi_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_death_without_bleed'
        ) AS n_recorded_death_without_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status =
            'observation_ended_without_recorded_event'
        ) AS n_observation_ended_without_recorded_event,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'completed_without_recorded_event'
        ) AS n_completed_without_recorded_event,
        MEDIAN(
          CAST(
            date_diff(
              'day',
              index_date,
              available_follow_up_end_date
            ) AS DOUBLE
          )
        ) AS median_available_follow_up_days
      FROM results.nsaid_follow_up
    ),
    all_aggregates AS (
      SELECT * FROM arm_aggregates
      UNION ALL
      SELECT * FROM overall_aggregate
    ),
    on_treatment_arm_aggregates AS (
      SELECT
        arm,
        COUNT(*) AS n_on_treatment_eligible,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_gi_bleed'
        ) AS n_on_treatment_gi_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_death_without_bleed'
        ) AS n_on_treatment_death_without_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status =
            'observation_ended_without_recorded_event'
        ) AS n_on_treatment_observation_ended,
        COUNT(*) FILTER (
          WHERE follow_up_status =
            'treatment_ended_without_recorded_event'
        ) AS n_on_treatment_ended,
        MEDIAN(
          CAST(
            date_diff(
              'day',
              index_date,
              available_follow_up_end_date
            ) AS DOUBLE
          )
        ) AS median_on_treatment_follow_up_days
      FROM results.nsaid_on_treatment
      GROUP BY arm
    ),
    on_treatment_overall_aggregate AS (
      SELECT
        'overall' AS arm,
        COUNT(*) AS n_on_treatment_eligible,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_gi_bleed'
        ) AS n_on_treatment_gi_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status = 'recorded_death_without_bleed'
        ) AS n_on_treatment_death_without_bleed,
        COUNT(*) FILTER (
          WHERE follow_up_status =
            'observation_ended_without_recorded_event'
        ) AS n_on_treatment_observation_ended,
        COUNT(*) FILTER (
          WHERE follow_up_status =
            'treatment_ended_without_recorded_event'
        ) AS n_on_treatment_ended,
        MEDIAN(
          CAST(
            date_diff(
              'day',
              index_date,
              available_follow_up_end_date
            ) AS DOUBLE
          )
        ) AS median_on_treatment_follow_up_days
      FROM results.nsaid_on_treatment
    ),
    all_on_treatment_aggregates AS (
      SELECT * FROM on_treatment_arm_aggregates
      UNION ALL
      SELECT * FROM on_treatment_overall_aggregate
    ),
    fixed_groups AS (
      SELECT *
      FROM (
        VALUES
          ('celecoxib', 1),
          ('non_selective_nsaid', 2),
          ('overall', 3)
      ) AS groups (arm, group_order)
    )
    SELECT
      fixed.arm,
      COALESCE(aggregated.n_eligible, 0) AS n_eligible,
      aggregated.mean_age_years,
      aggregated.sd_age_years,
      COALESCE(aggregated.n_female, 0) AS n_female,
      COALESCE(aggregated.n_known_sex, 0) AS n_known_sex,
      CASE
        WHEN aggregated.n_known_sex IS NULL
          OR aggregated.n_known_sex = 0
          THEN NULL
        ELSE 100.0 * aggregated.n_female / aggregated.n_known_sex
      END AS pct_female,
      COALESCE(
        aggregated.n_prior_peptic_ulcer,
        0
      ) AS n_prior_peptic_ulcer,
      COALESCE(
        aggregated.n_prior_gi_bleed,
        0
      ) AS n_prior_gi_bleed,
      COALESCE(
        aggregated.n_prior_hypertension,
        0
      ) AS n_prior_hypertension,
      COALESCE(
        aggregated.n_prior_cad,
        0
      ) AS n_prior_cad,
      COALESCE(
        aggregated.n_recorded_gi_bleed,
        0
      ) AS n_recorded_gi_bleed,
      CASE
        WHEN aggregated.n_eligible IS NULL
          OR aggregated.n_eligible = 0
          THEN NULL
        ELSE 100.0 * aggregated.n_recorded_gi_bleed /
          aggregated.n_eligible
      END AS pct_recorded_gi_bleed,
      COALESCE(
        aggregated.n_recorded_death_without_bleed,
        0
      ) AS n_recorded_death_without_bleed,
      COALESCE(
        aggregated.n_observation_ended_without_recorded_event,
        0
      ) AS n_observation_ended_without_recorded_event,
      COALESCE(
        aggregated.n_completed_without_recorded_event,
        0
      ) AS n_completed_without_recorded_event,
      aggregated.median_available_follow_up_days,
      COALESCE(
        on_treatment.n_on_treatment_eligible,
        0
      ) AS n_on_treatment_eligible,
      COALESCE(
        on_treatment.n_on_treatment_gi_bleed,
        0
      ) AS n_on_treatment_gi_bleed,
      CASE
        WHEN on_treatment.n_on_treatment_eligible IS NULL
          OR on_treatment.n_on_treatment_eligible = 0
          THEN NULL
        ELSE 100.0 * on_treatment.n_on_treatment_gi_bleed /
          on_treatment.n_on_treatment_eligible
      END AS pct_on_treatment_gi_bleed,
      COALESCE(
        on_treatment.n_on_treatment_death_without_bleed,
        0
      ) AS n_on_treatment_death_without_bleed,
      COALESCE(
        on_treatment.n_on_treatment_observation_ended,
        0
      ) AS n_on_treatment_observation_ended,
      COALESCE(
        on_treatment.n_on_treatment_ended,
        0
      ) AS n_on_treatment_ended,
      on_treatment.median_on_treatment_follow_up_days
    FROM fixed_groups AS fixed
    LEFT JOIN all_aggregates AS aggregated
      ON aggregated.arm = fixed.arm
    LEFT JOIN all_on_treatment_aggregates AS on_treatment
      ON on_treatment.arm = fixed.arm
    ORDER BY fixed.group_order
    "
  )

  summary$arm <- as.character(summary$arm)
  count_columns <- c(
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
    "n_on_treatment_eligible",
    "n_on_treatment_gi_bleed",
    "n_on_treatment_death_without_bleed",
    "n_on_treatment_observation_ended",
    "n_on_treatment_ended"
  )
  for (column_name in count_columns) {
    summary[[column_name]] <- as.integer(summary[[column_name]])
  }
  continuous_columns <- c(
    "mean_age_years",
    "sd_age_years",
    "pct_female",
    "pct_recorded_gi_bleed",
    "median_available_follow_up_days",
    "pct_on_treatment_gi_bleed",
    "median_on_treatment_follow_up_days"
  )
  for (column_name in continuous_columns) {
    summary[[column_name]] <- as.double(summary[[column_name]])
  }

  expected_arms <- c(
    "celecoxib",
    "non_selective_nsaid",
    "overall"
  )
  if (!identical(summary$arm, expected_arms)) {
    stop_with("Summary groups must be celecoxib, non_selective_nsaid, overall.")
  }

  cohort_by_arm <- DBI::dbGetQuery(
    con,
    "
    SELECT cohort_definition_id, COUNT(*) AS n
    FROM results.cohort
    GROUP BY cohort_definition_id
    "
  )
  on_treatment_by_arm <- DBI::dbGetQuery(
    con,
    "
    SELECT arm, COUNT(*) AS n
    FROM results.nsaid_on_treatment
    GROUP BY arm
    "
  )
  on_treatment_by_cohort <- DBI::dbGetQuery(
    con,
    "
    SELECT cohort_definition_id, COUNT(*) AS n
    FROM results.nsaid_on_treatment
    GROUP BY cohort_definition_id
    "
  )
  cohort_on_treatment_by_arm <- DBI::dbGetQuery(
    con,
    "
    SELECT cohort_definition_id, COUNT(*) AS n
    FROM results.cohort_on_treatment
    GROUP BY cohort_definition_id
    "
  )
  for (arm_index in seq_len(2L)) {
    arm_name <- expected_arms[[arm_index]]
    cohort_id <- as.integer(arm_index)
    cohort_row <- cohort_by_arm[
      !is.na(cohort_by_arm$cohort_definition_id) &
        cohort_by_arm$cohort_definition_id == cohort_id,
      ,
      drop = FALSE
    ]
    cohort_n <- if (nrow(cohort_row) == 0L) {
      0L
    } else {
      as.integer(cohort_row$n[[1L]])
    }
    on_treatment_row <- on_treatment_by_arm[
      !is.na(on_treatment_by_arm$arm) &
        on_treatment_by_arm$arm == arm_name,
      ,
      drop = FALSE
    ]
    on_treatment_n <- if (nrow(on_treatment_row) == 0L) {
      0L
    } else {
      as.integer(on_treatment_row$n[[1L]])
    }
    on_treatment_cohort_row <- on_treatment_by_cohort[
      !is.na(on_treatment_by_cohort$cohort_definition_id) &
        on_treatment_by_cohort$cohort_definition_id == cohort_id,
      ,
      drop = FALSE
    ]
    on_treatment_cohort_n <- if (nrow(on_treatment_cohort_row) == 0L) {
      0L
    } else {
      as.integer(on_treatment_cohort_row$n[[1L]])
    }
    cohort_on_treatment_row <- cohort_on_treatment_by_arm[
      !is.na(cohort_on_treatment_by_arm$cohort_definition_id) &
        cohort_on_treatment_by_arm$cohort_definition_id == cohort_id,
      ,
      drop = FALSE
    ]
    cohort_on_treatment_n <- if (nrow(cohort_on_treatment_row) == 0L) {
      0L
    } else {
      as.integer(cohort_on_treatment_row$n[[1L]])
    }
    follow_up_matches <- !is.na(summary$arm) &
      summary$arm == arm_name
    follow_up_n <- summary$n_eligible[[which(follow_up_matches)]]
    if (cohort_n != follow_up_n) {
      stop_with(
        glue::glue(
          "Arm count for {arm_name} ({follow_up_n}) does not match ",
          "results.cohort ({cohort_n})."
        )
      )
    }
    if (on_treatment_n != follow_up_n) {
      stop_with(
        glue::glue(
          "Arm count for {arm_name} ({follow_up_n}) does not match ",
          "results.nsaid_on_treatment ({on_treatment_n})."
        )
      )
    }
    if (on_treatment_cohort_n != follow_up_n) {
      stop_with(
        glue::glue(
          "Cohort count for {arm_name} ({follow_up_n}) does not match ",
          "results.nsaid_on_treatment ({on_treatment_cohort_n})."
        )
      )
    }
    if (cohort_on_treatment_n != follow_up_n) {
      stop_with(
        glue::glue(
          "Arm count for {arm_name} ({follow_up_n}) does not match ",
          "results.cohort_on_treatment ({cohort_on_treatment_n})."
        )
      )
    }
  }

  overall_index <- !is.na(summary$arm) & summary$arm == "overall"
  pooled_n <- summary$n_eligible[[which(overall_index)]]
  cohort_total_n <- as.integer(cohort_counts$n_rows[[1L]])
  on_treatment_total_n <- as.integer(
    on_treatment_counts$n_rows[[1L]]
  )
  cohort_on_treatment_total_n <- as.integer(
    cohort_on_treatment_counts$n_rows[[1L]]
  )
  if (pooled_n != cohort_total_n) {
    stop_with(
      glue::glue(
        "Pooled count ({pooled_n}) does not match results.cohort ",
        "({cohort_total_n})."
      )
    )
  }
  if (pooled_n != on_treatment_total_n) {
    stop_with(
      glue::glue(
        "Pooled count ({pooled_n}) does not match ",
        "results.nsaid_on_treatment ({on_treatment_total_n})."
      )
    )
  }
  if (pooled_n != cohort_on_treatment_total_n) {
    stop_with(
      glue::glue(
        "Pooled count ({pooled_n}) does not match ",
        "results.cohort_on_treatment ({cohort_on_treatment_total_n})."
      )
    )
  }
  arm_sum <- sum(summary$n_eligible[!overall_index])
  if (arm_sum != pooled_n) {
    stop_with(
      glue::glue(
        "Arm totals ({arm_sum}) do not sum to the pooled total ({pooled_n})."
      )
    )
  }

  for (row_index in seq_len(nrow(summary))) {
    status_sum <- summary$n_recorded_gi_bleed[[row_index]] +
      summary$n_recorded_death_without_bleed[[row_index]] +
      summary$n_observation_ended_without_recorded_event[[row_index]] +
      summary$n_completed_without_recorded_event[[row_index]]
    if (status_sum != summary$n_eligible[[row_index]]) {
      stop_with(
        glue::glue(
          "Follow-up status counts ({status_sum}) do not sum to ",
          "n_eligible ({summary$n_eligible[[row_index]]}) for ",
          "{summary$arm[[row_index]]}."
        )
      )
    }
    on_treatment_status_sum <-
      summary$n_on_treatment_gi_bleed[[row_index]] +
      summary$n_on_treatment_death_without_bleed[[row_index]] +
      summary$n_on_treatment_observation_ended[[row_index]] +
      summary$n_on_treatment_ended[[row_index]]
    if (on_treatment_status_sum !=
        summary$n_on_treatment_eligible[[row_index]]) {
      stop_with(
        glue::glue(
          "On-treatment follow-up status counts ",
          "({on_treatment_status_sum}) do not sum to n_eligible ",
          "({summary$n_on_treatment_eligible[[row_index]]}) for ",
          "{summary$arm[[row_index]]}."
        )
      )
    }
  }

  result <- data.frame(
    arm = summary$arm,
    spec_sha256 = rep(
      x = spec_sha256,
      times = nrow(summary)
    ),
    source_persons = rep(
      x = as.integer(source_persons),
      times = nrow(summary)
    ),
    n_eligible = summary$n_eligible,
    mean_age_years = summary$mean_age_years,
    sd_age_years = summary$sd_age_years,
    n_female = summary$n_female,
    n_known_sex = summary$n_known_sex,
    pct_female = summary$pct_female,
    n_prior_peptic_ulcer = summary$n_prior_peptic_ulcer,
    n_prior_gi_bleed = summary$n_prior_gi_bleed,
    n_prior_hypertension = summary$n_prior_hypertension,
    n_prior_cad = summary$n_prior_cad,
    n_recorded_gi_bleed = summary$n_recorded_gi_bleed,
    pct_recorded_gi_bleed = summary$pct_recorded_gi_bleed,
    n_recorded_death_without_bleed =
      summary$n_recorded_death_without_bleed,
    n_observation_ended_without_recorded_event =
      summary$n_observation_ended_without_recorded_event,
    n_completed_without_recorded_event =
      summary$n_completed_without_recorded_event,
    median_available_follow_up_days =
      summary$median_available_follow_up_days,
    n_on_treatment_gi_bleed = summary$n_on_treatment_gi_bleed,
    pct_on_treatment_gi_bleed =
      summary$pct_on_treatment_gi_bleed,
    median_on_treatment_follow_up_days =
      summary$median_on_treatment_follow_up_days,
    stringsAsFactors = FALSE
  )
  result
}

run_simulation <- function(
    out_dir = "simulation-output/gp-pilot",
    config_path = "config/simulation.yaml") {
  if (!is.character(out_dir) ||
      length(out_dir) != 1L ||
      is.na(out_dir) ||
      !nzchar(trimws(out_dir))) {
    stop_with("out_dir must be a nonempty character scalar path.")
  }

  required_paths <- c(
    "graph/omopsim-spec.json",
    "graph/nodes.csv",
    "graph/edges.csv",
    "R/define_causal_graphs.R",
    "scripts/generate_simulated_cohorts.R"
  )
  missing_paths <- required_paths[
    !file.exists(required_paths)
  ]
  if (length(missing_paths) > 0L) {
    stop_with(
      glue::glue(
        "Working directory must be the project root; missing expected ",
        "path(s): {glue::glue_collapse(missing_paths, sep = ', ')}."
      )
    )
  }

  required_packages <- c(
    "DBI",
    "duckdb",
    "glue",
    "jsonlite",
    "openssl",
    "readr",
    "yaml"
  )
  missing_packages <- character(0)
  for (package_name in required_packages) {
    if (!requireNamespace(package = package_name, quietly = TRUE)) {
      missing_packages <- c(missing_packages, package_name)
    }
  }
  if (length(missing_packages) > 0L) {
    stop(
      "Missing required package(s): ",
      toString(missing_packages),
      ". Restore the project environment with renv::restore() ",
      "as described in README.md.",
      call. = FALSE
    )
  }
  config <- read_simulation_config(config_path = config_path)
  configured_persons <- config$population_size

  if (!requireNamespace(package = "omopsimR", quietly = TRUE)) {
    stop_with(
      "The omopsimR package is not installed. Install the pinned omopsimR ",
      "from the full upstream checkout as described in README.md."
    )
  }

  graph_env <- new.env(parent = globalenv())
  source(
    file = "R/define_causal_graphs.R",
    local = graph_env
  )
  spec <- graph_env$read_graph_spec(graph_dir = "graph")

  population_spec <- spec$simulator_spec$population
  calendar_start <- coerce_spec_date(
    population_spec$calendar_start,
    "population.calendar_start"
  )
  calendar_end <- coerce_spec_date(
    population_spec$calendar_end,
    "population.calendar_end"
  )
  if (calendar_start > calendar_end) {
    stop_with(
      glue::glue(
        "Spec calendar_start ({calendar_start}) is after ",
        "calendar_end ({calendar_end})."
      )
    )
  }
  expected_cdm_version <- as.character(spec$simulator_spec$cdm_version)
  expected_dgp_version <- as.integer(spec$simulator_spec$dgp_version)
  expected_persons <- as.numeric(configured_persons)
  base_spec_sha256 <- as.character(spec$spec_sha256)
  # Validate the base JSON format before creating output lock or staging.
  invisible(
    .build_effective_simulator_spec(
      base_spec_path = "graph/omopsim-spec.json",
      population_size = configured_persons
    )
  )

  expanded_out_dir <- path.expand(out_dir)
  is_absolute <- grepl("^(/|[A-Za-z]:[/\\\\])", expanded_out_dir)
  requested_path <- if (is_absolute) {
    expanded_out_dir
  } else {
    file.path(getwd(), expanded_out_dir)
  }
  trimmed_path <- sub(pattern = "/+$", replacement = "", x = requested_path)
  if (!nzchar(trimmed_path)) {
    stop_with(
      glue::glue(
        "out_dir must name a directory below the filesystem root: {out_dir}."
      )
    )
  }
  final_name <- basename(trimmed_path)
  if (final_name %in% c("", ".", "..")) {
    stop_with(glue::glue("Invalid output directory name: {out_dir}."))
  }
  parent_dir <- dirname(trimmed_path)
  if (!dir.exists(parent_dir)) {
    dir.create(
      path = parent_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
  }
  if (!dir.exists(parent_dir)) {
    stop_with(
      glue::glue(
        "Could not create or access output parent directory: {parent_dir}."
      )
    )
  }
  parent_path <- normalizePath(
    path = parent_dir,
    mustWork = TRUE
  )
  final_path <- file.path(parent_path, final_name)

  if (path_exists_or_symlink(final_path)) {
    stop_with(
      glue::glue(
        "Output path already exists: {final_path}. ",
        "Choose a fresh output directory."
      )
    )
  }

  lock_name <- as.character(
    glue::glue(".{final_name}.lock")
  )
  lock_path <- file.path(parent_path, lock_name)
  staging_path <- NULL
  staging_owned <- FALSE
  lock_owned <- FALSE
  published <- FALSE
  on.exit(
    {
      if (staging_owned && !published && !is.null(staging_path)) {
        unlink(
          x = staging_path,
          recursive = TRUE,
          force = TRUE
        )
      }
      if (lock_owned) {
        unlink(
          x = lock_path,
          recursive = TRUE,
          force = TRUE
        )
      }
    },
    add = TRUE
  )

  lock_created <- dir.create(
    path = lock_path,
    recursive = FALSE,
    showWarnings = FALSE
  )
  if (!isTRUE(lock_created)) {
    if (path_exists_or_symlink(lock_path)) {
      stop_with(
        glue::glue(
          "Output lock already exists at {lock_path}. Another simulation ",
          "may be running; verify no run is active before removing a stale ",
          "lock."
        )
      )
    }
    stop_with(glue::glue("Could not reserve output lock at {lock_path}."))
  }
  lock_owned <- TRUE

  if (path_exists_or_symlink(final_path)) {
    stop_with(
      glue::glue(
        "Output path already exists after acquiring lock: {final_path}."
      )
    )
  }

  staging_pattern <- as.character(
    glue::glue(".{final_name}.staging.")
  )
  staging_created <- FALSE
  for (attempt in seq_len(100L)) {
    candidate_staging <- tempfile(
      pattern = staging_pattern,
      tmpdir = parent_path
    )
    created <- dir.create(
      path = candidate_staging,
      recursive = FALSE,
      showWarnings = FALSE
    )
    if (isTRUE(created)) {
      staging_path <- candidate_staging
      staging_created <- TRUE
      break
    }
  }
  if (!staging_created) {
    stop_with(
      glue::glue(
        "Could not create a unique staging directory in {parent_path}."
      )
    )
  }
  staging_owned <- TRUE

  effective_spec_path <- file.path(
    staging_path,
    "effective-omopsim-spec.json"
  )
  spec_sha256 <- write_effective_simulator_spec(
    base_spec_path = "graph/omopsim-spec.json",
    population_size = configured_persons,
    output_path = effective_spec_path
  )

  dataset <- tryCatch(
    omopsimR::omopsimGenerate(
      outDir = staging_path,
      configPath = effective_spec_path,
      oracle = TRUE,
      format = "parquet"
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "omopsimR generation failed for {staging_path}: ",
          "{conditionMessage(error)}"
        )
      )
    }
  )

  generated_hash <- as.character(dataset$spec_sha256)
  if (!identical(generated_hash, spec_sha256)) {
    stop_with(
      glue::glue(
        "Generated spec_sha256 {generated_hash} does not match effective ",
        "simulator specification hash {spec_sha256} for ",
        "{effective_spec_path}."
      )
    )
  }
  generated_cdm_version <- as.character(dataset$cdm_version)
  if (!identical(generated_cdm_version, expected_cdm_version)) {
    stop_with(
      glue::glue(
        "Generated CDM version {generated_cdm_version} does not match ",
        "spec version {expected_cdm_version}."
      )
    )
  }
  generated_dgp_version <- as.integer(dataset$dgp_version)
  if (!identical(generated_dgp_version, expected_dgp_version)) {
    stop_with(
      glue::glue(
        "Generated DGP version {generated_dgp_version} does not match ",
        "spec version {expected_dgp_version}."
      )
    )
  }
  generated_persons <- as.numeric(dataset$persons)
  if (!identical(generated_persons, expected_persons)) {
    stop_with(
      glue::glue(
        "Generated population size {generated_persons} does not match ",
        "configured population size {expected_persons}."
      )
    )
  }

  if (!is.character(dataset$parquet_dir) ||
      length(dataset$parquet_dir) != 1L ||
      !dir.exists(dataset$parquet_dir)) {
    stop_with(
      glue::glue(
        "Expected parquet directory is missing for {staging_path}."
      )
    )
  }
  parquet_dir <- normalizePath(
    path = dataset$parquet_dir,
    mustWork = TRUE
  )
  expected_parquet_dir <- normalizePath(
    path = file.path(staging_path, "parquet"),
    mustWork = TRUE
  )
  if (!identical(parquet_dir, expected_parquet_dir)) {
    stop_with(
      glue::glue(
        "Generated parquet directory {parquet_dir} is not the staged ",
        "directory {expected_parquet_dir}."
      )
    )
  }
  expected_cdm_tables <- c(
    "person",
    "observation_period",
    "condition_occurrence",
    "drug_exposure",
    "drug_strength",
    "concept_ancestor",
    "death",
    "cohort",
    "cohort_definition"
  )
  expected_oracle_tables <- c(
    "oracle_metadata",
    "oracle_person",
    "oracle_disease_onset",
    "oracle_treatment",
    "oracle_coded_event"
  )
  expected_files <- c(
    file.path(
      parquet_dir,
      "cdm",
      as.character(glue::glue("{expected_cdm_tables}.parquet"))
    ),
    file.path(
      parquet_dir,
      "oracle",
      as.character(glue::glue("{expected_oracle_tables}.parquet"))
    )
  )
  missing_files <- expected_files[!file.exists(expected_files)]
  if (length(missing_files) > 0L) {
    stop_with(
      glue::glue(
        "Missing expected Parquet output(s) under {parquet_dir}: ",
        "{glue::glue_collapse(missing_files, sep = ', ')}."
      )
    )
  }

  db_path <- file.path(staging_path, "omopsim.duckdb")
  loaded_db <- tryCatch(
    omopsimR::omopsimLoadParquetToDuckdb(
      parquetDir = parquet_dir,
      dbPath = db_path,
      materialize = TRUE,
      includeOracle = FALSE,
      overwrite = FALSE
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "Loading Parquet into {db_path} failed: ",
          "{conditionMessage(error)}"
        )
      )
    }
  )
  if (!file.exists(db_path)) {
    stop_with(glue::glue("Expected staged DuckDB file is missing: {db_path}."))
  }
  if (!identical(
    normalizePath(path = loaded_db, mustWork = TRUE),
    normalizePath(path = db_path, mustWork = TRUE)
  )) {
    stop_with(
      glue::glue(
        "DuckDB loader returned {loaded_db} instead of {db_path}."
      )
    )
  }

  con <- tryCatch(
    DBI::dbConnect(
      drv = duckdb::duckdb(shared_home = FALSE),
      dbdir = db_path
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "Could not open DuckDB database {db_path}: ",
          "{conditionMessage(error)}"
        )
      )
    }
  )
  on.exit(
    {
      close_connection_safely(con)
    },
    add = TRUE
  )

  if (!table_exists(con, "main", "person")) {
    stop_with(
      glue::glue("Expected table main.person is missing in {db_path}.")
    )
  }
  person_counts <- DBI::dbGetQuery(
    con,
    "
    SELECT
      COUNT(*) AS n_rows,
      COUNT(DISTINCT person_id) AS n_distinct
    FROM main.person
    "
  )
  n_person_rows <- as.numeric(person_counts$n_rows[[1L]])
  n_person_ids <- as.numeric(person_counts$n_distinct[[1L]])
  if (!identical(n_person_rows, expected_persons) ||
      !identical(n_person_ids, expected_persons)) {
    stop_with(
      glue::glue(
        "main.person in {db_path} must contain {expected_persons} distinct ",
        "person_id values with one row each; observed {n_person_rows} row(s) ",
        "and {n_person_ids} distinct ID(s)."
      )
    )
  }

  oracle_schemas <- DBI::dbGetQuery(
    con,
    "
    SELECT schema_name
    FROM information_schema.schemata
    WHERE lower(schema_name) = 'oracle'
    "
  )
  if (nrow(oracle_schemas) > 0L) {
    stop_with(
      glue::glue(
        "Oracle schema must be absent from the published database {db_path}."
      )
    )
  }

  build_recorded_cohorts(
    con = con,
    calendar_start = calendar_start,
    calendar_end = calendar_end,
    persistence_gap_days = 60L
  )
  cohort_summary <- summarise_recorded_cohorts(
    con = con,
    source_persons = expected_persons,
    spec_sha256 = spec_sha256
  )
  summary_path <- file.path(staging_path, "cohort_summary.csv")
  tryCatch(
    readr::write_csv(
      x = cohort_summary,
      file = summary_path,
      na = ""
    ),
    error = function(error) {
      stop_with(
        glue::glue(
          "Writing summary CSV to {summary_path} failed: ",
          "{conditionMessage(error)}"
        )
      )
    }
  )
  if (!file.exists(summary_path)) {
    stop_with(
      glue::glue("Expected summary CSV was not written: {summary_path}.")
    )
  }

  DBI::dbDisconnect(con, shutdown = TRUE)
  con <- NULL

  if (path_exists_or_symlink(final_path)) {
    stop_with(
      glue::glue(
        "Output path already exists before publication: {final_path}."
      )
    )
  }
  rename_ok <- file.rename(
    from = staging_path,
    to = final_path
  )
  if (!isTRUE(rename_ok)) {
    stop_with(
      glue::glue(
        "Failed to publish staged output from {staging_path} to {final_path}."
      )
    )
  }
  published <- TRUE

  final_db_path <- normalizePath(
    path = file.path(final_path, "omopsim.duckdb"),
    mustWork = TRUE
  )
  final_summary_path <- normalizePath(
    path = file.path(final_path, "cohort_summary.csv"),
    mustWork = TRUE
  )
  final_effective_spec_path <- normalizePath(
    path = file.path(final_path, "effective-omopsim-spec.json"),
    mustWork = TRUE
  )

  celecoxib_row <- cohort_summary[
    cohort_summary$arm == "celecoxib",
    ,
    drop = FALSE
  ]
  non_selective_row <- cohort_summary[
    cohort_summary$arm == "non_selective_nsaid",
    ,
    drop = FALSE
  ]
  overall_row <- cohort_summary[
    cohort_summary$arm == "overall",
    ,
    drop = FALSE
  ]
  source_count <- as.integer(overall_row$source_persons[[1L]])
  celecoxib_n <- as.integer(celecoxib_row$n_eligible[[1L]])
  celecoxib_events <- as.integer(
    celecoxib_row$n_recorded_gi_bleed[[1L]]
  )
  non_selective_n <- as.integer(non_selective_row$n_eligible[[1L]])
  non_selective_events <- as.integer(
    non_selective_row$n_recorded_gi_bleed[[1L]]
  )
  celecoxib_on_treatment_events <- as.integer(
    celecoxib_row$n_on_treatment_gi_bleed[[1L]]
  )
  non_selective_on_treatment_events <- as.integer(
    non_selective_row$n_on_treatment_gi_bleed[[1L]]
  )
  overall_n <- as.integer(overall_row$n_eligible[[1L]])
  overall_events <- as.integer(overall_row$n_recorded_gi_bleed[[1L]])
  overall_on_treatment_events <- as.integer(
    overall_row$n_on_treatment_gi_bleed[[1L]]
  )

  cat(
    as.character(
      glue::glue(
        "Generated {source_count} source persons.\n",
        "Celecoxib: {celecoxib_n} eligible, ",
        "{celecoxib_events} 365-day ITT recorded GI bleeds, ",
        "{celecoxib_on_treatment_events} on-treatment recorded GI bleeds.\n",
        "Non-selective NSAID: {non_selective_n} eligible, ",
        "{non_selective_events} 365-day ITT recorded GI bleeds, ",
        "{non_selective_on_treatment_events} on-treatment recorded ",
        "GI bleeds.\n",
        "Overall: {overall_n} eligible, ",
        "{overall_events} 365-day ITT recorded GI bleeds, ",
        "{overall_on_treatment_events} on-treatment recorded GI bleeds.\n",
        "Database: {final_db_path}\n",
        "Summary: {final_summary_path}\n",
        "Output directory: {final_path}"
      )
    ),
    "\n",
    sep = ""
  )

  invisible(
    list(
      db_path = final_db_path,
      summary_path = final_summary_path,
      effective_spec_path = final_effective_spec_path,
      effective_spec_sha256 = spec_sha256,
      spec_sha256 = spec_sha256,
      base_spec_sha256 = base_spec_sha256
    )
  )
}

if (sys.nframe() == 0L) {
  cli_args <- parse_simulation_args(
    cli_args = commandArgs(trailingOnly = TRUE)
  )
  run_simulation(
    out_dir = cli_args$out_dir,
    config_path = cli_args$config_path
  )
}
