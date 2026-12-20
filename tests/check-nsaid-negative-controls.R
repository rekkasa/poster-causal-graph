#!/usr/bin/env Rscript
#
# Acceptance checks for the Stage 6 NSAID negative-control calibration
# workflow. Run from the restored project root with:
#   Rscript tests/check-nsaid-negative-controls.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")
source("R/nsaid_outcome_models.R")
source("R/nsaid_ps_proxies.R")
source("R/nsaid_negative_controls.R")

study_fixture_env <- new.env(parent = globalenv())
sys.source(
  "tests/check-nsaid-study-population.R",
  envir = study_fixture_env
)
ps_fixture_env <- new.env(parent = globalenv())
sys.source(
  "tests/check-nsaid-ps-proxies.R",
  envir = ps_fixture_env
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

expect_error_matching <- function(
    expression, pattern, message, mentions = character(0)) {
  error_condition <- capture_error(expression)
  if (is.null(error_condition)) stop(message, call. = FALSE)
  observed <- conditionMessage(error_condition)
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
    stop(paste0(message, " Observed error: ", observed), call. = FALSE)
  }
  invisible(observed)
}

source_md5 <- function(path) unname(tools::md5sum(path))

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

list_dag_scratch_dirs <- function() {
  sort(list.files(
    tempdir(),
    pattern = "^dag-baseline-covariates-",
    full.names = TRUE
  ))
}

contains_live_handle <- function(object) {
  if (inherits(object, c(
      "Andromeda", "CohortMethodData", "DBIConnection", "duckdb_connection"
    ))) {
    return(TRUE)
  }
  if (is.list(object)) {
    for (element in object) {
      if (contains_live_handle(element)) return(TRUE)
    }
  }
  if (!is.null(attributes(object))) {
    for (attribute in attributes(object)) {
      if (is.list(attribute) && contains_live_handle(attribute)) {
        return(TRUE)
      }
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
      label, " source fixture database must have read-only mode 0444; ",
      "observed ", as.character(mode_value), "."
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
      " database bytes, schema/tables and no-WAL state must remain unchanged."
    )
  )
  assert_source_mode_read_only(db_path, label)
  invisible(TRUE)
}

assert_pristine_source_snapshot <- function(snapshot, label) {
  assert_true(
    !("dag_study_cdm" %in% snapshot$schemas) &&
      !any(grepl(
        "^dag_study_cdm\\.|^results\\.dag_gi_bleed_outcome$",
        snapshot$tables
      )),
    paste0(
      label,
      " fixture source must not contain staged schema or endpoint table."
    )
  )
  invisible(TRUE)
}

nco_expected_schemas <- function() {
  c("main", "results")
}

nco_det_uniform <- function(index, salt) {
  value <- sin(
    as.numeric(index) * 12.9898 + as.numeric(salt) * 78.233
  ) * 43758.5453
  value <- value - floor(value)
  min(max(value, 1e-12), 1 - 1e-12)
}

nco_control_concept_rows <- function(controls) {
  if (length(controls) == 0L) {
    return(data.frame(
      concept_id = integer(0),
      concept_name = character(0),
      domain_id = character(0),
      vocabulary_id = character(0),
      concept_class_id = character(0),
      standard_concept = character(0),
      concept_code = character(0),
      valid_start_date = as.Date(character(0)),
      valid_end_date = as.Date(character(0)),
      invalid_reason = character(0),
      stringsAsFactors = FALSE
    ))
  }
  rows <- lapply(seq_along(controls), function(index) {
    control <- controls[[index]]
    name <- switch(
      control$kind,
      estimable = paste0("Synthetic control: estimable ", index),
      zero_comparator = "Synthetic control: zero comparator events",
      zero_total = "Synthetic control: zero total events",
      sparse_covariate = "Synthetic control: sparse covariate level",
      separated = "Synthetic control: separated event order",
      stop("Unknown NCO control kind: ", control$kind, call. = FALSE)
    )
    data.frame(
      concept_id = as.integer(8100000L + index),
      concept_name = name,
      domain_id = "Condition",
      vocabulary_id = "SNOMED",
      concept_class_id = "Clinical Finding",
      standard_concept = "S",
      concept_code = as.character(8100000L + index),
      valid_start_date = as.Date("1970-01-01"),
      valid_end_date = as.Date("2099-12-31"),
      invalid_reason = NA_character_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

nco_decoy_concept_rows <- function() {
  data.frame(
    concept_id = c(8100011L, 8100012L),
    concept_name = c(
      "Synthetic control: ignored procedure",
      "Synthetic condition: ignored"
    ),
    domain_id = c("Procedure", "Condition"),
    vocabulary_id = c("SNOMED", "SNOMED"),
    concept_class_id = c("Procedure", "Clinical Finding"),
    standard_concept = c("S", "S"),
    concept_code = c("8100011", "8100012"),
    valid_start_date = rep(as.Date("1970-01-01"), 2L),
    valid_end_date = rep(as.Date("2099-12-31"), 2L),
    invalid_reason = rep(NA_character_, 2L),
    stringsAsFactors = FALSE
  )
}

nco_scenario_control_specs <- function(scenario) {
  estimable_profiles <- list(
    list(p_t = 0.50, p_c = 0.25),
    list(p_t = 0.45, p_c = 0.30),
    list(p_t = 0.26, p_c = 0.42),
    list(p_t = 0.20, p_c = 0.44),
    list(p_t = 0.36, p_c = 0.34),
    list(p_t = 0.43, p_c = 0.31)
  )
  make_estimable <- function(index) {
    c(
      list(kind = "estimable"),
      estimable_profiles[[index]]
    )
  }
  if (identical(scenario, "rich")) {
    controls <- lapply(1:6, make_estimable)
    controls <- c(
      controls,
      list(
        list(kind = "zero_comparator"),
        list(kind = "zero_total"),
        list(kind = "sparse_covariate", p_t = 0.38, p_c = 0.35),
        list(kind = "separated")
      )
    )
    return(controls)
  }
  if (identical(scenario, "insufficient_case_a")) {
    return(c(
      lapply(1:4, make_estimable),
      list(
        list(kind = "zero_comparator"),
        list(kind = "sparse_covariate", p_t = 0.38, p_c = 0.35),
        list(kind = "separated")
      )
    ))
  }
  if (identical(scenario, "three_estimable")) {
    return(lapply(1:3, make_estimable))
  }
  if (identical(scenario, "five_estimable")) {
    return(lapply(1:5, make_estimable))
  }
  if (identical(scenario, "zero_controls")) {
    return(list())
  }
  stop("Unknown NCO fixture scenario: ", scenario, call. = FALSE)
}

nco_pick_anchor_ids <- function(eligible, sparse) {
  flags <- if (sparse) {
    c("prior_ulcer", "prior_hypertension", "prior_cad")
  } else {
    c(
      "prior_ulcer", "prior_hypertension", "prior_cad",
      "prior_gi_bleed"
    )
  }
  pool <- if (sparse) {
    eligible[!eligible$prior_gi_bleed, , drop = FALSE]
  } else {
    eligible
  }
  ids <- character(0)
  for (arm in c(1L, 2L)) {
    for (flag in flags) {
      for (level in c(FALSE, TRUE)) {
        candidates <- pool$person_id[
          pool$cohort_definition_id == arm & pool[[flag]] == level
        ]
        if (length(candidates) == 0L) {
          stop(
            paste0(
              "NCO fixture has no anchor subject for arm ", arm,
              ", covariate ", flag, " level ", level, "."
            ),
            call. = FALSE
          )
        }
        ids <- c(ids, candidates[[1L]])
      }
    }
  }
  if (sparse) {
    ids <- c(ids, "10001", "9007199254740997")
  } else {
    ids <- c(ids, "9007199254740995", "9007199254740997")
  }
  unique(ids)
}

nco_event_offset <- function(person_id, salt, eligible) {
  index <- match(person_id, eligible$person_id)
  if (is.na(index)) {
    stop("Unknown NCO fixture subject: ", person_id, call. = FALSE)
  }
  50L + as.integer(floor(nco_det_uniform(index = index, salt = salt) * 130))
}

nco_estimable_event_rows <- function(
    eligible, control_index, control, concept_id, outcome_id) {
  sparse <- identical(control$kind, "sparse_covariate")
  pool <- if (sparse) {
    eligible[!eligible$prior_gi_bleed, , drop = FALSE]
  } else {
    eligible
  }
  event_flags <- vapply(
    seq_len(nrow(pool)),
    function(index) {
      arm <- pool$cohort_definition_id[[index]]
      probability <- if (arm == 1L) control$p_t else control$p_c
      uniform <- nco_det_uniform(
        index = index,
        salt = control_index * 97 + arm
      )
      uniform < probability
    },
    logical(1)
  )
  event_ids <- pool$person_id[event_flags]
  event_ids <- unique(c(
    event_ids,
    nco_pick_anchor_ids(eligible = eligible, sparse = sparse)
  ))
  arm_counts <- table(eligible$cohort_definition_id[
    match(event_ids, eligible$person_id)
  ])
  if (length(arm_counts) < 2L ||
      any(as.integer(arm_counts) < 10L)) {
    stop(
      paste0(
        "NCO fixture control ", outcome_id,
        " must have at least 10 events in both arms."
      ),
      call. = FALSE
    )
  }
  offsets <- vapply(
    event_ids,
    function(person_id) {
      nco_event_offset(
        person_id = person_id,
        salt = control_index * 131 + 7,
        eligible = eligible
      )
    },
    integer(1)
  )
  data.frame(
    person_id = event_ids,
    concept_id = as.integer(concept_id),
    outcome_id = as.integer(outcome_id),
    offset = as.integer(offsets),
    stringsAsFactors = FALSE
  )
}

nco_risk46_candidate_ids <- function(eligible) {
  eligible$person_id[
    eligible$obs_end_offset >= 46L &
      (
        is.na(eligible$gi_bleed_offset) |
          eligible$gi_bleed_offset >= 46L
      )
  ]
}

nco_add_decoy_occurrences <- function(
    base_rows, event_ids, pool, concept_id, outcome_id, eligible,
    salt, retained_only = TRUE) {
  candidate_pool <- if (retained_only) {
    retained_ids <- nco_risk46_candidate_ids(eligible)
    pool[pool$person_id %in% retained_ids, , drop = FALSE]
  } else {
    pool
  }
  candidate_ids <- candidate_pool$person_id[
    !(candidate_pool$person_id %in% event_ids)
  ]
  treated <- candidate_ids[
    eligible$cohort_definition_id[
      match(candidate_ids, eligible$person_id)
    ] == 1L
  ]
  comparator <- candidate_ids[
    eligible$cohort_definition_id[
      match(candidate_ids, eligible$person_id)
    ] == 2L
  ]
  selected <- unique(c(treated[[1L]], comparator[[1L]]))
  if (anyNA(selected) || length(selected) < 2L) {
    stop(
      paste0(
        "NCO fixture control ", outcome_id,
        " has insufficient retained decoy subjects."
      ),
      call. = FALSE
    )
  }
  rows <- lapply(selected, function(person_id) {
    data.frame(
      person_id = person_id,
      concept_id = as.integer(concept_id),
      outcome_id = as.integer(outcome_id),
      offset = c(-30L, 0L),
      stringsAsFactors = FALSE
    )
  })
  rows <- do.call(rbind, rows)
  list(
    rows = rbind(base_rows, rows),
    person_ids = selected
  )
}

nco_generate_fixture_occurrences <- function(
    eligible, controls, concepts, scenario) {
  concept_ids <- concepts$concept_id
  outcome_ids <- concepts$outcome_id
  rows <- list()
  probes <- list()
  for (index in seq_along(controls)) {
    control <- controls[[index]]
    control_index <- index
    concept_id <- concept_ids[[index]]
    outcome_id <- outcome_ids[[index]]
    if (control$kind %in% c("estimable", "sparse_covariate")) {
      base <- nco_estimable_event_rows(
        eligible = eligible,
        control_index = control_index,
        control = control,
        concept_id = concept_id,
        outcome_id = outcome_id
      )
      sparse <- identical(control$kind, "sparse_covariate")
      pool <- if (sparse) {
        eligible[!eligible$prior_gi_bleed, , drop = FALSE]
      } else {
        eligible
      }
      decoy <- nco_add_decoy_occurrences(
        base_rows = base,
        event_ids = unique(base$person_id),
        pool = pool,
        concept_id = concept_id,
        outcome_id = outcome_id,
        eligible = eligible,
        salt = control_index * 17
      )
      base <- decoy$rows
      if (identical(scenario, "rich") && identical(outcome_id, 1001L)) {
        retained_ids <- nco_risk46_candidate_ids(eligible)
        probe_pool <- pool[pool$person_id %in% retained_ids, , drop = FALSE]
        probe_candidates <- probe_pool$person_id[
          !(probe_pool$person_id %in% unique(base$person_id))
        ]
        treated_id <- probe_candidates[
          eligible$cohort_definition_id[
            match(probe_candidates, eligible$person_id)
          ] == 1L
        ][[1L]]
        comparator_id <- probe_candidates[
          eligible$cohort_definition_id[
            match(probe_candidates, eligible$person_id)
          ] == 2L
        ][[1L]]
        day_ids <- c(treated_id, comparator_id)
        day_rows <- data.frame(
          person_id = rep(day_ids, each = 2L),
          concept_id = rep(as.integer(concept_id), 4L),
          outcome_id = rep(as.integer(outcome_id), 4L),
          offset = rep(c(20L, 90L), times = 2L),
          stringsAsFactors = FALSE
        )
        base <- rbind(base, day_rows)
        probes$day_1_45 <- list(
          outcome_id = as.integer(outcome_id),
          person_ids = day_ids,
          offsets = c(20L, 90L)
        )
        probes$pre_index_person_ids <- decoy$person_ids
      }
      if (identical(scenario, "rich") && identical(outcome_id, 1002L)) {
        event_rows <- base[
          base$outcome_id == outcome_id & base$offset >= 1L,
          ,
          drop = FALSE
        ]
        treated_events <- event_rows$person_id[
          eligible$cohort_definition_id[
            match(event_rows$person_id, eligible$person_id)
          ] == 1L
        ]
        comparator_events <- event_rows$person_id[
          eligible$cohort_definition_id[
            match(event_rows$person_id, eligible$person_id)
          ] == 2L
        ]
        repeat_id <- treated_events[[1L]]
        repeat_offset <- event_rows$offset[
          event_rows$person_id == repeat_id
        ][[1L]]
        if (repeat_offset + 30L > 210L) {
          stop("Repeat NCO occurrence offset exceeds follow-up.")
        }
        same_day_id <- comparator_events[[1L]]
        same_day_offset <- event_rows$offset[
          event_rows$person_id == same_day_id
        ][[1L]]
        extra_rows <- data.frame(
          person_id = c(repeat_id, same_day_id),
          concept_id = rep(as.integer(concept_id), 2L),
          outcome_id = rep(as.integer(outcome_id), 2L),
          offset = c(
            as.integer(repeat_offset + 30L),
            as.integer(same_day_offset)
          ),
          stringsAsFactors = FALSE
        )
        base <- rbind(base, extra_rows)
        probes$repeat_distinct <- list(
          outcome_id = as.integer(outcome_id),
          person_id = repeat_id,
          offsets = c(
            as.integer(repeat_offset),
            as.integer(repeat_offset + 30L)
          )
        )
        probes$same_day_duplicate <- list(
          outcome_id = as.integer(outcome_id),
          person_id = same_day_id,
          offset = as.integer(same_day_offset)
        )
      }
      rows[[length(rows) + 1L]] <- base
      next
    }
    if (identical(control$kind, "zero_comparator")) {
      treated_ids <- eligible$person_id[
        eligible$cohort_definition_id == 1L
      ]
      selected <- treated_ids[seq.int(1L, length(treated_ids), by = 5L)]
      offsets <- 60L + as.integer((seq_along(selected) * 17L) %% 90L)
      rows[[length(rows) + 1L]] <- data.frame(
        person_id = selected,
        concept_id = rep(as.integer(concept_id), length(selected)),
        outcome_id = rep(as.integer(outcome_id), length(selected)),
        offset = as.integer(offsets),
        stringsAsFactors = FALSE
      )
      next
    }
    if (identical(control$kind, "zero_total")) {
      retained_ids <- nco_risk46_candidate_ids(eligible)
      selected <- retained_ids[[1L]]
      rows[[length(rows) + 1L]] <- data.frame(
        person_id = selected,
        concept_id = as.integer(concept_id),
        outcome_id = as.integer(outcome_id),
        offset = -10L,
        stringsAsFactors = FALSE
      )
      next
    }
    if (identical(control$kind, "separated")) {
      treated_ids <- eligible$person_id[
        eligible$cohort_definition_id == 1L
      ]
      comparator_ids <- eligible$person_id[
        eligible$cohort_definition_id == 2L
      ]
      treated_offsets <- 11L + seq_along(treated_ids) - 1L
      comparator_offsets <- 121L + seq_along(comparator_ids) - 1L
      if (max(comparator_offsets) > 220L) {
        stop("Separated NCO fixture exceeds available follow-up.")
      }
      rows[[length(rows) + 1L]] <- data.frame(
        person_id = c(treated_ids, comparator_ids),
        concept_id = rep(as.integer(concept_id), length(c(
          treated_ids, comparator_ids
        ))),
        outcome_id = rep(as.integer(outcome_id), length(c(
          treated_ids, comparator_ids
        ))),
        offset = as.integer(c(treated_offsets, comparator_offsets)),
        stringsAsFactors = FALSE
      )
      next
    }
    stop("Unknown NCO control kind: ", control$kind, call. = FALSE)
  }
  if (length(rows) == 0L) {
    occurrences <- data.frame(
      person_id = character(0),
      concept_id = integer(0),
      outcome_id = integer(0),
      offset = integer(0),
      stringsAsFactors = FALSE
    )
  } else {
    occurrences <- do.call(rbind, rows)
    rownames(occurrences) <- NULL
  }
  decoy_rows <- data.frame(
    person_id = eligible$person_id[c(1L, 2L)],
    concept_id = c(8100011L, 8100012L),
    outcome_id = c(NA_integer_, NA_integer_),
    offset = c(10L, 12L),
    stringsAsFactors = FALSE
  )
  list(occurrences = occurrences, decoys = decoy_rows, probes = probes)
}

nco_append_fixture_rows <- function(
    db_path, fixture, eligible, occurrences, decoys, concepts) {
  Sys.chmod(db_path, "0644")
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = db_path
  )
  tryCatch(
    {
      concept_rows <- rbind(
        nco_control_concept_rows_from_concepts(concepts),
        nco_decoy_concept_rows()
      )
      DBI::dbAppendTable(
        connection,
        DBI::Id(schema = "main", table = "concept"),
        concept_rows
      )
      index_dates <- stats::setNames(
        as.Date(eligible$index_date),
        eligible$person_id
      )
      all_rows <- rbind(occurrences, decoys)
      all_rows$start_date <- as.Date(unname(
        index_dates[all_rows$person_id] + all_rows$offset
      ))
      max_id <- DBI::dbGetQuery(
        connection,
        paste(
          "SELECT COALESCE(MAX(condition_occurrence_id), 0) AS max_id",
          "FROM main.condition_occurrence"
        )
      )$max_id[[1L]]
      n_new <- nrow(all_rows)
      condition_table <- data.frame(
        condition_occurrence_id = as.numeric(max_id) + seq_len(n_new),
        person_id = all_rows$person_id,
        condition_concept_id = as.integer(all_rows$concept_id),
        condition_type_concept_id = rep(0L, n_new),
        condition_status_concept_id = rep(0L, n_new),
        stop_reason = rep(NA_character_, n_new),
        provider_id = rep(1L, n_new),
        visit_occurrence_id = rep(NA_real_, n_new),
        condition_start_date = all_rows$start_date,
        condition_start_datetime = as.POSIXct(
          rep(NA_character_, n_new),
          tz = "UTC"
        ),
        condition_end_date = as.Date(rep(NA_character_, n_new)),
        condition_end_datetime = as.POSIXct(
          rep(NA_character_, n_new),
          tz = "UTC"
        ),
        condition_source_value = rep(NA_character_, n_new),
        condition_source_concept_id = rep(NA_integer_, n_new),
        condition_status_source_value = rep(NA_character_, n_new),
        stringsAsFactors = FALSE
      )
      DBI::dbAppendTable(
        connection,
        DBI::Id(schema = "main", table = "condition_occurrence"),
        condition_table
      )
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(db_path, ".wal")),
    paste0("Closed NCO fixture database must not have a WAL: ", db_path, ".")
  )
  Sys.chmod(db_path, "0444")
  invisible(db_path)
}

nco_control_concept_rows_from_concepts <- function(concepts) {
  data.frame(
    concept_id = as.integer(concepts$concept_id),
    concept_name = as.character(concepts$concept_name),
    domain_id = rep("Condition", nrow(concepts)),
    vocabulary_id = rep("SNOMED", nrow(concepts)),
    concept_class_id = rep("Clinical Finding", nrow(concepts)),
    standard_concept = rep("S", nrow(concepts)),
    concept_code = as.character(concepts$concept_id),
    valid_start_date = rep(as.Date("1970-01-01"), nrow(concepts)),
    valid_end_date = rep(as.Date("2099-12-31"), nrow(concepts)),
    invalid_reason = rep(NA_character_, nrow(concepts)),
    stringsAsFactors = FALSE
  )
}

nco_expected_concepts <- function(controls) {
  if (length(controls) == 0L) {
    return(data.frame(
      outcome_id = integer(0),
      concept_id = integer(0),
      concept_name = character(0),
      stringsAsFactors = FALSE
    ))
  }
  concept_rows <- nco_control_concept_rows(controls)
  concept_rows <- concept_rows[
    order(concept_rows$concept_id),
    ,
    drop = FALSE
  ]
  outcome_ids <- 1000L + seq_len(nrow(concept_rows))
  data.frame(
    outcome_id = as.integer(outcome_ids),
    concept_id = as.integer(concept_rows$concept_id),
    concept_name = as.character(concept_rows$concept_name),
    stringsAsFactors = FALSE
  )
}

build_nco_fixture_db <- function(
    db_path, scenario = c(
      "rich", "insufficient_case_a", "three_estimable",
      "five_estimable", "zero_controls"
    )) {
  scenario <- match.arg(scenario)
  if (file.exists(db_path)) {
    stop("Fixture database already exists: ", db_path, call. = FALSE)
  }
  base_fixture <- ps_fixture_env$ps_make_fixture_objects(
    profile = "rich"
  )
  base_fixture <- ps_fixture_env$ps_populate_fixture_db(
    db_path = db_path,
    fixture = base_fixture
  )
  Sys.chmod(db_path, "0644")
  derived_on_treatment <- study_fixture_env$fixture_derived(
    base_fixture$subjects, "on_treatment"
  )
  eligible <- base_fixture$subjects[
    base_fixture$subjects$obs_end_offset > 0L,
    ,
    drop = FALSE
  ]
  derived_match <- derived_on_treatment[
    match(eligible$person_id, derived_on_treatment$person_id),
    ,
    drop = FALSE
  ]
  assert_true(
    !anyNA(derived_match$person_id),
    paste0(scenario, ": derived fixture subjects must match eligible.")
  )
  eligible$prior_ulcer <- as.logical(derived_match$prior_peptic_ulcer)
  eligible$prior_hypertension <- as.logical(
    derived_match$prior_hypertension
  )
  eligible$prior_cad <- as.logical(derived_match$prior_cad)
  eligible$prior_gi_bleed <- as.logical(derived_match$prior_gi_bleed)
  eligible$gi_bleed_offset <- derived_match$recorded_bleed_offset
  assert_true(
    all(c("9007199254740995", "9007199254740997") %in%
      eligible$person_id),
    paste0(scenario, ": eligible fixture must preserve 64-bit person IDs.")
  )
  controls <- nco_scenario_control_specs(scenario)
  concepts <- nco_expected_concepts(controls)
  generated <- nco_generate_fixture_occurrences(
    eligible = eligible,
    controls = controls,
    concepts = concepts,
    scenario = scenario
  )
  nco_append_fixture_rows(
    db_path = db_path,
    fixture = base_fixture,
    eligible = eligible,
    occurrences = generated$occurrences,
    decoys = generated$decoys,
    concepts = concepts
  )
  base_fixture$nco_concepts <- concepts
  base_fixture$nco_occurrences <- generated$occurrences
  base_fixture$nco_decoy_occurrences <- generated$decoys
  base_fixture$nco_probes <- generated$probes
  base_fixture$scenario <- scenario
  base_fixture$eligible <- eligible
  base_fixture$db_path <- db_path
  base_fixture
}

nco_expected_nco_estimate_columns <- function() {
  c(
    "outcome_id", "concept_id", "concept_name", "status", "skip_reason",
    "skip_detail", "celecoxib_n", "celecoxib_events", "comparator_n",
    "comparator_events", "log_hr", "se_log_hr", "hazard_ratio",
    "ci_95_lower", "ci_95_upper"
  )
}

nco_expected_calibrated_columns <- function() {
  c(
    "method", "status", "status_reason", "follow_up_mode",
    "risk_window_start", "n_nco_total", "n_nco_estimable",
    "n_nco_skipped", "min_estimable", "null_mean", "null_sd",
    "uncalibrated_hr", "uncalibrated_ci_lower", "uncalibrated_ci_upper",
    "uncalibrated_log_hr", "uncalibrated_se_log_hr", "uncalibrated_p",
    "calibrated_hr", "calibrated_ci_lower", "calibrated_ci_upper",
    "calibrated_log_hr", "calibrated_se_log_hr", "calibrated_p"
  )
}

nco_expected_diagnostic_fields <- function() {
  c(
    "method", "status", "reason", "follow_up_mode", "risk_window_start",
    "n_nco_total", "n_nco_estimable", "n_nco_skipped", "min_estimable",
    "skip_reason_counts", "staged_table_name", "stratum_input_source",
    "n_aligned_subjects"
  )
}

nco_private_table_snapshot <- function(connection_details) {
  connection <- DatabaseConnector::connect(
    connectionDetails = connection_details
  )
  on.exit(
    DatabaseConnector::disconnect(connection = connection),
    add = TRUE
  )
  DBI::dbGetQuery(
    connection,
    paste(
      "SELECT lower(table_schema) || '.' || lower(table_name) AS name",
      "FROM information_schema.tables ORDER BY name"
    )
  )$name
}

nco_create_sentinel_table <- function(connection_details) {
  connection <- DatabaseConnector::connect(
    connectionDetails = connection_details
  )
  on.exit(
    DatabaseConnector::disconnect(connection = connection),
    add = TRUE
  )
  DBI::dbExecute(
    connection,
    "CREATE TABLE results.dag_nco_outcomes (sentinel INTEGER)"
  )
  DBI::dbExecute(
    connection,
    "INSERT INTO results.dag_nco_outcomes (sentinel) VALUES (42)"
  )
  invisible(NULL)
}

nco_private_scalar <- function(connection_details, sql) {
  connection <- DatabaseConnector::connect(
    connectionDetails = connection_details
  )
  on.exit(
    DatabaseConnector::disconnect(connection = connection),
    add = TRUE
  )
  value <- DBI::dbGetQuery(connection, sql)
  value[[1L]][[1L]]
}

nco_private_execute <- function(connection_details, sql) {
  connection <- DatabaseConnector::connect(
    connectionDetails = connection_details
  )
  on.exit(
    DatabaseConnector::disconnect(connection = connection),
    add = TRUE
  )
  DBI::dbExecute(connection, sql)
  invisible(NULL)
}

nco_borrowed_cmd_snapshot <- function(cohort_method_data, label) {
  valid_handle <- inherits(cohort_method_data, "CohortMethodData") &&
    isTRUE(tryCatch(
      Andromeda::isValidAndromeda(cohort_method_data),
      error = function(error) FALSE
    ))
  assert_true(
    valid_handle,
    paste0(
      label,
      ": borrowed CohortMethodData must be a live Andromeda handle."
    )
  )
  tables <- sort(DBI::dbListTables(cohort_method_data))
  collect_table <- function(table_name) {
    table <- cohort_method_data[[table_name]]
    if (is.null(table)) {
      stop(
        paste0(label, ": missing borrowed table ", table_name, "."),
        call. = FALSE
      )
    }
    as.data.frame(dplyr::collect(table))
  }
  contents <- lapply(tables, collect_table)
  names(contents) <- tables
  list(tables = tables, contents = contents)
}

nco_assert_borrowed_cmd_unchanged <- function(
    current, expected, label) {
  assert_true(
    identical(current$tables, expected$tables) &&
      identical(names(current$contents), names(expected$contents)) &&
      all(vapply(
        names(expected$contents),
        function(table_name) {
          identical(
            current$contents[[table_name]],
            expected$contents[[table_name]]
          )
        },
        logical(1)
      )),
    paste0(
      label,
      ": borrowed CohortMethodData content must be unchanged."
    )
  )
  invisible(TRUE)
}

nco_assert_no_ephemeral_tables <- function(snapshot, label) {
  leaked <- snapshot[
    grepl("^results\\.dag_nco_outcomes_", snapshot)
  ]
  assert_true(
    length(leaked) == 0L,
    paste0(
      label,
      ": ephemeral NCO staging tables must be dropped; observed ",
      paste(leaked, collapse = ", "),
      "."
    )
  )
  invisible(TRUE)
}

nco_assert_no_live_handles <- function(result, label) {
  assert_true(
    !contains_live_handle(result),
    paste0(label, ": result must contain only pure in-memory objects.")
  )
  invisible(TRUE)
}

nco_with_fit_outcome_warning <- function(
    warning_text, expression, warn_every = FALSE, warn_on_call = NULL,
    survival_sum = NULL) {
  probe <- new.env(parent = emptyenv())
  probe$calls <- 0L
  probe$warned <- 0L
  old_options <- options(
    nco_test_fit_warning = list(
      state = probe,
      text = as.character(warning_text),
      warn_every = isTRUE(warn_every),
      warn_on_call = if (is.null(warn_on_call)) {
        NA_integer_
      } else {
        as.integer(warn_on_call)
      },
      survival_sum = if (is.null(survival_sum)) {
        NA_real_
      } else {
        as.numeric(survival_sum)
      }
    )
  )
  on.exit(
    {
      suppressMessages(untrace(
        "fitOutcomeModel",
        where = asNamespace("CohortMethod")
      ))
      options(old_options)
    },
    add = TRUE
  )
  suppressMessages(trace(
    "fitOutcomeModel",
    where = asNamespace("CohortMethod"),
    tracer = quote({
      config <- getOption("nco_test_fit_warning")
      state <- config$state
      state$calls <- state$calls + 1L
      should_warn <- isTRUE(config$warn_every)
      if (!should_warn && !is.na(config$warn_on_call) &&
          identical(state$calls, config$warn_on_call)) {
        should_warn <- TRUE
      }
      if (!should_warn && !is.na(config$survival_sum)) {
        fit_population <- tryCatch(
          population,
          error = function(error) NULL
        )
        if (is.data.frame(fit_population) &&
            is.numeric(fit_population$survivalTime) &&
            length(fit_population$survivalTime) > 0L) {
          fit_sum <- sum(as.numeric(fit_population$survivalTime))
          if (is.finite(fit_sum) &&
              abs(fit_sum - config$survival_sum) <= 1e-8) {
            should_warn <- TRUE
          }
        }
      }
      if (isTRUE(should_warn)) {
        state$warned <- state$warned + 1L
        warning(config$text, call. = FALSE)
      }
    }),
    print = FALSE
  ))
  value <- force(expression)
  list(value = value, probe = probe)
}

nco_check_dag_main_effect_validation <- function() {
  planned_ids <- c(
    age = 1002L,
    prior_ulcer = 1990L,
    prior_hypertension = 2990L,
    prior_cad = 3990L,
    prior_gi_bleed = 4990L
  )
  coefficient_values <- c(
    "1002" = 0.35,
    "1990" = 0.20,
    "2990" = -0.25,
    "3990" = 0.15,
    "4990" = -0.40
  )
  valid_effects <- data.frame(
    covariateId = as.numeric(unname(planned_ids)),
    logRr = unname(coefficient_values[as.character(planned_ids)]),
    logLb95 = unname(coefficient_values[as.character(planned_ids)]) - 0.1,
    logUb95 = unname(coefficient_values[as.character(planned_ids)]) + 0.1,
    seLogRr = rep(0.05, length(planned_ids)),
    stringsAsFactors = FALSE
  )
  valid <- .nco_validate_dag_main_effects(
    main_effects = valid_effects,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "Valid main effects"
  )
  assert_true(
    isTRUE(valid$ok) && is.na(valid$reason) && is.na(valid$detail),
    "Valid DAG main-effect estimates must be accepted."
  )
  fractional_id <- valid_effects
  fractional_id$covariateId[[1L]] <- planned_ids[["age"]] + 0.5
  fractional_result <- .nco_validate_dag_main_effects(
    main_effects = fractional_id,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "Fractional main-effect ID"
  )
  assert_true(
    isFALSE(fractional_result$ok) &&
      identical(fractional_result$reason, "outcome_model_failed") &&
      grepl(
        "covariateId|whole|finite|integer",
        fractional_result$detail,
        ignore.case = TRUE
      ),
    "Fractional DAG main-effect covariate IDs must be rejected."
  )
  nonfinite_id <- valid_effects
  nonfinite_id$covariateId[[2L]] <- Inf
  nonfinite_id_result <- .nco_validate_dag_main_effects(
    main_effects = nonfinite_id,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "Non-finite main-effect ID"
  )
  assert_true(
    isFALSE(nonfinite_id_result$ok) &&
      identical(nonfinite_id_result$reason, "outcome_model_failed") &&
      grepl(
        "covariateId|finite|whole|integer",
        nonfinite_id_result$detail,
        ignore.case = TRUE
      ),
    "Non-finite DAG main-effect covariate IDs must be rejected."
  )
  missing_id <- valid_effects
  missing_id$covariateId[[3L]] <- NA_real_
  missing_id_result <- .nco_validate_dag_main_effects(
    main_effects = missing_id,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "Missing main-effect ID"
  )
  assert_true(
    isFALSE(missing_id_result$ok) &&
      identical(missing_id_result$reason, "outcome_model_failed") &&
      grepl(
        "covariateId|finite|whole|integer",
        missing_id_result$detail,
        ignore.case = TRUE
      ),
    "Missing DAG main-effect covariate IDs must be rejected."
  )
  nonfinite_estimate <- valid_effects
  nonfinite_estimate$logRr[[4L]] <- Inf
  nonfinite_estimate_result <- .nco_validate_dag_main_effects(
    main_effects = nonfinite_estimate,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "Non-finite main-effect estimate"
  )
  assert_true(
    isFALSE(nonfinite_estimate_result$ok) &&
      identical(
        nonfinite_estimate_result$reason,
        "unidentifiable_or_separated"
      ) &&
      grepl(
        "logRr|finite|estimate",
        nonfinite_estimate_result$detail,
        ignore.case = TRUE
      ),
    "Non-finite DAG main-effect logRr estimates must be rejected."
  )
  nan_estimate <- valid_effects
  nan_estimate$logRr[[5L]] <- NaN
  nan_estimate_result <- .nco_validate_dag_main_effects(
    main_effects = nan_estimate,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "NaN main-effect estimate"
  )
  assert_true(
    isFALSE(nan_estimate_result$ok) &&
      identical(nan_estimate_result$reason, "unidentifiable_or_separated") &&
      grepl(
        "logRr|finite|estimate",
        nan_estimate_result$detail,
        ignore.case = TRUE
      ),
    "NaN DAG main-effect logRr estimates must be rejected."
  )
  mismatched_estimate <- valid_effects
  mismatched_estimate$logRr[[1L]] <- 9
  mismatched_result <- .nco_validate_dag_main_effects(
    main_effects = mismatched_estimate,
    coefficients = coefficient_values,
    planned_ids = planned_ids,
    label = "Mismatched main-effect estimate"
  )
  assert_true(
    isFALSE(mismatched_result$ok) &&
      identical(mismatched_result$reason, "outcome_model_failed") &&
      grepl(
        "main-effect|disagree|coefficient",
        mismatched_result$detail,
        ignore.case = TRUE
      ),
    "DAG main-effect logRr estimates must match fitted coefficients."
  )
  invisible(TRUE)
}

nco_run_staged_extraction_failure <- function(
    study, primary_estimate, exposure_table, expected_staged_rows, label) {
  module_env <- environment(run_nsaid_negative_control_calibration)
  assert_true(
    exists(
      "stage_negative_control_outcomes",
      envir = module_env,
      inherits = TRUE
    ),
    paste0(label, ": staging function must be available for probing.")
  )
  original_stage <- get(
    "stage_negative_control_outcomes",
    envir = module_env,
    inherits = TRUE
  )
  probe <- new.env(parent = emptyenv())
  probe$called <- FALSE
  probe$staged_table <- NA_character_
  probe$present_after_stage <- FALSE
  probe$returned_rows <- NA_integer_
  probe$queried_rows <- NA_integer_
  probed_stage <- function(
      connection, nco_concepts, results_schema = "results",
      table_name = "dag_nco_outcomes", cdm_schema = "main") {
    value <- original_stage(
      connection = connection,
      nco_concepts = nco_concepts,
      results_schema = results_schema,
      table_name = table_name,
      cdm_schema = cdm_schema
    )
    present <- DBI::dbGetQuery(
      connection,
      paste0(
        "SELECT COUNT(*) AS n FROM information_schema.tables",
        " WHERE lower(table_schema) = lower('",
        results_schema,
        "') AND lower(table_name) = lower('",
        table_name,
        "')"
      )
    )$n[[1L]]
    queried_rows <- DBI::dbGetQuery(
      connection,
      paste0(
        "SELECT COUNT(*) AS n FROM ",
        results_schema,
        ".",
        table_name
      )
    )$n[[1L]]
    probe$called <- TRUE
    probe$staged_table <- table_name
    probe$present_after_stage <- present == 1L
    probe$returned_rows <- as.integer(value)
    probe$queried_rows <- as.integer(queried_rows)
    value
  }
  assign(
    "stage_negative_control_outcomes",
    probed_stage,
    envir = module_env
  )
  on.exit(
    assign(
      "stage_negative_control_outcomes",
      original_stage,
      envir = module_env
    ),
    add = TRUE
  )
  exposure_ref <- paste0("results.", exposure_table)
  tables_before_injection <- nco_private_table_snapshot(
    study$connection_details
  )
  assert_true(
    exposure_ref %in% tables_before_injection,
    paste0(
      label,
      ": injected failure requires exposure table ",
      exposure_ref,
      "."
    )
  )
  borrowed_before <- nco_borrowed_cmd_snapshot(
    study$cohort_method_data,
    paste(label, "before injection")
  )
  nco_private_execute(
    study$connection_details,
    paste0("DROP TABLE ", exposure_ref)
  )
  tables_after_injection <- nco_private_table_snapshot(
    study$connection_details
  )
  assert_true(
    identical(
      tables_after_injection,
      sort(setdiff(tables_before_injection, exposure_ref))
    ),
    paste0(
      label,
      ": dropping the exposure table must produce the controlled ",
      "private-DB fault."
    )
  )
  observed <- expect_error_matching(
    run_nsaid_negative_control_calibration(
      study,
      primary_estimate = primary_estimate,
      method = "dag_adjusted"
    ),
    pattern = "Failed to extract negative-control CohortMethodData",
    message = paste0(
      label,
      ": extraction must fail after ephemeral staging when the ",
      "exposure table is absent."
    ),
    mentions = c("cohort_on_treatment", "does not exist")
  )
  assert_true(
    isTRUE(probe$called),
    paste0(label, ": staging probe must be invoked before extraction.")
  )
  assert_true(
    isTRUE(probe$present_after_stage) &&
      grepl("^dag_nco_outcomes_[0-9a-fA-F]{12}$", probe$staged_table),
    paste0(
      label,
      ": ephemeral staging table must exist immediately after staging; ",
      "observed name ", probe$staged_table,
      " present ", probe$present_after_stage, "."
    )
  )
  assert_true(
    identical(probe$returned_rows, as.integer(expected_staged_rows)) &&
      identical(probe$queried_rows, as.integer(expected_staged_rows)),
    paste0(
      label,
      ": staged table must contain exactly ", expected_staged_rows,
      " rows; returned ", probe$returned_rows,
      ", queried ", probe$queried_rows, "."
    )
  )
  tables_after_failure <- nco_private_table_snapshot(
    study$connection_details
  )
  assert_true(
    identical(tables_after_failure, tables_after_injection) &&
      !(paste0("results.", probe$staged_table) %in%
        tables_after_failure),
    paste0(
      label,
      ": extraction failure must drop the ephemeral staging table ",
      "and restore the private table set."
    )
  )
  borrowed_after <- nco_borrowed_cmd_snapshot(
    study$cohort_method_data,
    paste(label, "after injection")
  )
  nco_assert_borrowed_cmd_unchanged(
    current = borrowed_after,
    expected = borrowed_before,
    label = paste(label, "after injection")
  )
  list(
    error = observed,
    staged_table = probe$staged_table,
    staged_rows = probe$queried_rows
  )
}

nco_expected_population <- function(
    fixture, canonical, outcome_id, risk_start, method,
    stratum_assignments = NULL, follow_up_mode = "on_treatment") {
  canonical <- as.data.frame(canonical)
  occurrences <- fixture$nco_occurrences[
    fixture$nco_occurrences$outcome_id == outcome_id,
    ,
    drop = FALSE
  ]
  person_ids <- canonical$person_id
  offsets_by_person <- lapply(person_ids, function(person_id) {
    unique(occurrences$offset[occurrences$person_id == person_id])
  })
  risk_end <- as.integer(
    as.Date(canonical$available_follow_up_end_date) -
      as.Date(canonical$index_date)
  )
  risk_start <- as.integer(risk_start)
  keep <- risk_end >= risk_start
  if (risk_start > 1L) {
    prior <- vapply(
      offsets_by_person,
      function(offsets) any(offsets > 0L & offsets < risk_start),
      logical(1)
    )
    keep <- keep & !prior
  }
  outcome_count <- integer(length(person_ids))
  first_event <- rep(NA_integer_, length(person_ids))
  for (index in which(keep)) {
    in_risk <- offsets_by_person[[index]]
    in_risk <- in_risk[in_risk >= risk_start & in_risk <= risk_end[[index]]]
    if (length(in_risk) > 0L) {
      outcome_count[[index]] <- length(in_risk)
      first_event[[index]] <- min(in_risk)
    }
  }
  status <- as.integer(outcome_count > 0L)
  survival_time <- rep(NA_real_, length(person_ids))
  for (index in which(keep)) {
    survival_time[[index]] <- if (status[[index]] == 1L) {
      as.numeric(first_event[[index]] - risk_start + 1L)
    } else {
      as.numeric(risk_end[[index]] - risk_start + 1L)
    }
  }
  population <- data.frame(
    person_id = person_ids[keep],
    treatment = as.numeric(
      ifelse(as.integer(canonical$cohort_definition_id[keep]) == 1L, 1, 0)
    ),
    index_date = as.Date(canonical$index_date[keep]),
    survivalTime = as.numeric(survival_time[keep]),
    status = as.integer(status[keep]),
    outcomeCount = as.integer(outcome_count[keep]),
    stringsAsFactors = FALSE
  )
  if (identical(method, "ps_stratified")) {
    if (!is.data.frame(stratum_assignments)) {
      stop("ps_stratified expected population needs stratum_assignments.")
    }
    in_lookup <- population$person_id %in% stratum_assignments$person_id
    population <- population[in_lookup, , drop = FALSE]
    lookup_index <- match(
      population$person_id,
      stratum_assignments$person_id
    )
    lookup_treatment <- as.numeric(
      stratum_assignments$treatment[lookup_index]
    )
    lookup_date <- as.Date(
      stratum_assignments$cohort_start_date[lookup_index]
    )
    assert_true(
      all(population$treatment == lookup_treatment) &&
        all(population$index_date == lookup_date),
      "Expected PS population must match stratum assignment treatment/date."
    )
    population$stratum_id <- as.integer(
      stratum_assignments$stratum_id[lookup_index]
    )
    return(population)
  }
  if (!identical(method, "dag_adjusted")) {
    stop("Unknown method for expected population: ", method)
  }
  derived <- if (identical(follow_up_mode, "itt_365")) {
    fixture$derived_itt
  } else {
    fixture$derived_on_treatment
  }
  subject_index <- match(population$person_id, fixture$subjects$person_id)
  derived_index <- match(population$person_id, derived$person_id)
  assert_true(
    !anyNA(subject_index) && !anyNA(derived_index),
    "Expected DAG population must map to fixture subjects and derivation."
  )
  age_raw <- as.integer(format(population$index_date, "%Y")) -
    as.integer(fixture$subjects$year_of_birth[subject_index])
  population$age_raw <- as.numeric(age_raw)
  population$age <- as.numeric(
    (age_raw - mean(age_raw)) / stats::sd(age_raw)
  )
  population$prior_ulcer <- as.numeric(
    derived$prior_peptic_ulcer[derived_index]
  )
  population$prior_hypertension <- as.numeric(
    derived$prior_hypertension[derived_index]
  )
  population$prior_cad <- as.numeric(derived$prior_cad[derived_index])
  population$prior_gi_bleed <- as.numeric(
    derived$prior_gi_bleed[derived_index]
  )
  population
}

nco_eval_breslow_cox <- function(beta, X, time, status) {
  beta <- as.numeric(beta)
  X <- as.matrix(X)
  time <- as.numeric(time)
  status <- as.integer(status)
  order_index <- order(time, decreasing = TRUE)
  time_ordered <- time[order_index]
  status_ordered <- status[order_index]
  X_ordered <- X[order_index, , drop = FALSE]
  eta <- as.numeric(X_ordered %*% beta)
  eta_max <- max(eta)
  weights <- exp(eta - eta_max)
  runs <- rle(time_ordered)
  ends <- cumsum(runs$lengths)
  starts <- c(1L, utils::head(ends, -1L) + 1L)
  p <- ncol(X_ordered)
  s0 <- 0
  s1 <- numeric(p)
  s2 <- matrix(0, nrow = p, ncol = p)
  loglik <- 0
  score <- numeric(p)
  info <- matrix(0, nrow = p, ncol = p)
  for (group in seq_along(starts)) {
    index <- starts[[group]]:ends[[group]]
    x_group <- X_ordered[index, , drop = FALSE]
    w_group <- weights[index]
    s0 <- s0 + sum(w_group)
    s1 <- s1 + as.numeric(crossprod(x_group, w_group))
    s2 <- s2 + crossprod(x_group, x_group * w_group)
    event_local <- which(status_ordered[index] == 1L)
    events <- length(event_local)
    if (events > 0L) {
      mean_x <- s1 / s0
      loglik <- loglik + sum(eta[index[event_local]]) -
        events * (log(s0) + eta_max)
      score <- score +
        colSums(x_group[event_local, , drop = FALSE]) - events * mean_x
      info <- info + events * ((s2 / s0) - tcrossprod(mean_x))
    }
  }
  info <- 0.5 * (info + t(info))
  list(loglik = as.numeric(loglik), score = score, info = info)
}

nco_eval_stratified_breslow <- function(
    beta, treatment, time, status, stratum_id) {
  treatment <- as.numeric(treatment)
  time <- as.numeric(time)
  status <- as.integer(status)
  stratum_id <- as.integer(stratum_id)
  loglik <- 0
  score <- 0
  info <- 0
  for (stratum in unique(stratum_id)) {
    in_stratum <- which(stratum_id == stratum)
    stratum_time <- time[in_stratum]
    stratum_status <- status[in_stratum]
    stratum_treatment <- treatment[in_stratum]
    event_times <- sort(unique(stratum_time[stratum_status == 1L]))
    for (event_time in event_times) {
      events <- which(
        stratum_time == event_time & stratum_status == 1L
      )
      risk <- which(stratum_time >= event_time)
      event_treatment <- stratum_treatment[events]
      risk_treatment <- stratum_treatment[risk]
      shifted <- beta * risk_treatment
      max_shift <- max(shifted)
      weights <- exp(shifted - max_shift)
      s0 <- sum(weights)
      s1 <- sum(risk_treatment * weights)
      s2 <- sum((risk_treatment^2) * weights)
      n_events <- length(events)
      loglik <- loglik + sum(beta * event_treatment) -
        n_events * (max_shift + log(s0))
      mean_treatment <- s1 / s0
      score <- score + sum(event_treatment) - n_events * mean_treatment
      info <- info + n_events * (s2 / s0 - mean_treatment^2)
    }
  }
  list(
    loglik = as.numeric(loglik),
    score = as.numeric(score),
    info = as.numeric(info)
  )
}

nco_fit_cox_reference <- function(population, method, label) {
  population <- as.data.frame(population)
  assert_true(
    all(c("survivalTime", "status", "treatment") %in% names(population)),
    paste0(label, ": population must contain survivalTime, status, treatment.")
  )
  data <- data.frame(
    time = as.numeric(population$survivalTime),
    status = as.integer(population$status),
    treatment = as.numeric(population$treatment),
    stringsAsFactors = FALSE
  )
  captured_warnings <- character(0)
  capture_warning <- function(warning_condition) {
    captured_warnings <<- c(
      captured_warnings,
      conditionMessage(warning_condition)
    )
    invokeRestart("muffleWarning")
  }
  if (identical(method, "ps_stratified")) {
    data$stratum_id <- as.integer(population$stratum_id)
    fit <- withCallingHandlers(
      survival::coxph(
        survival::Surv(time, status) ~ treatment +
          survival::strata(stratum_id),
        data = data,
        ties = "breslow",
        control = survival::coxph.control(
          eps = 1e-09,
          toler.chol = .Machine$double.eps^0.75,
          iter.max = 50L
        )
      ),
      warning = capture_warning
    )
    assert_true(
      length(captured_warnings) == 0L,
      paste0(
        label,
        ": independent stratified coxph emitted warning(s): ",
        paste(captured_warnings, collapse = "; "),
        "."
      )
    )
    beta <- unname(stats::coef(fit)[["treatment"]])
    assert_true(
      is.finite(beta),
      paste0(label, ": independent stratified coxph beta must be finite.")
    )
    evaluated <- nco_eval_stratified_breslow(
      beta = beta,
      treatment = data$treatment,
      time = data$time,
      status = data$status,
      stratum_id = data$stratum_id
    )
    loglik <- evaluated$loglik
    assert_true(
      abs(unname(fit$loglik[[2L]]) - loglik) <=
        1e-5 * max(1, abs(loglik)),
      paste0(
        label,
        ": independent stratified coxph log-likelihood must agree with ",
        "the Breslow evaluator."
      )
    )
    return(list(
      beta = beta,
      loglik = loglik,
      data = data,
      fit = fit
    ))
  }
  terms <- c(
    "treatment", "age", "prior_ulcer", "prior_hypertension",
    "prior_cad", "prior_gi_bleed"
  )
  assert_true(
    all(c("age", terms) %in% names(population)),
    paste0(label, ": DAG reference population is missing design columns.")
  )
  for (column in terms) {
    data[[column]] <- as.numeric(population[[column]])
  }
  formula <- stats::as.formula(
    paste(
      "survival::Surv(time, status) ~",
      paste(terms, collapse = " + ")
    ),
    env = environment()
  )
  fit <- withCallingHandlers(
    survival::coxph(
      formula,
      data = data,
      ties = "breslow",
      control = survival::coxph.control(
        eps = 1e-09,
        toler.chol = .Machine$double.eps^0.75,
        iter.max = 50L
      )
    ),
    warning = capture_warning
  )
  assert_true(
    length(captured_warnings) == 0L,
    paste0(
      label,
      ": independent multivariate coxph emitted warning(s): ",
      paste(captured_warnings, collapse = "; "),
      "."
    )
  )
  coefficients <- stats::coef(fit)
  assert_true(
    all(terms %in% names(coefficients)) &&
      all(is.finite(coefficients)),
    paste0(
      label,
      ": independent multivariate coxph coefficients must be finite."
    )
  )
  X <- as.matrix(data[, terms, drop = FALSE])
  beta <- unname(coefficients[["treatment"]])
  evaluated <- nco_eval_breslow_cox(
    beta = unname(coefficients),
    X = X,
    time = data$time,
    status = data$status
  )
  loglik <- evaluated$loglik
  assert_true(
    abs(unname(fit$loglik[[2L]]) - loglik) <=
      1e-5 * max(1, abs(loglik)),
    paste0(
      label,
      ": independent multivariate coxph log-likelihood must agree with ",
      "the Breslow evaluator."
    )
  )
  list(
    beta = beta,
    loglik = loglik,
    X = X,
    terms = terms,
    data = data,
    fit = fit
  )
}

nco_verify_control_agreement <- function(
    row, population, method, label, profile_tolerance = 5e-3) {
  row <- as.data.frame(row)
  assert_true(
    nrow(row) == 1L,
    paste0(label, ": control estimate must be one row.")
  )
  population <- as.data.frame(population)
  expected_counts <- c(
    celecoxib_n = sum(population$treatment == 1),
    celecoxib_events = sum(
      population$treatment == 1 & population$status == 1L
    ),
    comparator_n = sum(population$treatment == 0),
    comparator_events = sum(
      population$treatment == 0 & population$status == 1L
    )
  )
  for (field in names(expected_counts)) {
    observed <- row[[field]][[1L]]
    assert_true(
      is.integer(observed) && length(observed) == 1L &&
        observed == as.integer(expected_counts[[field]]),
      paste0(
        label, ": ", field, " must equal expected population count ",
        as.integer(expected_counts[[field]]), "."
      )
    )
  }
  if (!identical(row$status[[1L]], "OK")) return(invisible(NULL))
  reference <- nco_fit_cox_reference(
    population = population,
    method = method,
    label = label
  )
  log_hr <- as.numeric(row$log_hr[[1L]])
  tolerance <- 1e-4 * max(1, abs(reference$beta))
  assert_true(
    is.finite(log_hr) &&
      abs(log_hr - reference$beta) <= tolerance,
    paste0(
      label,
      ": log_hr must agree with independent survival::coxph fit ",
      "(observed ", log_hr, ", reference ", reference$beta, ")."
    )
  )
  assert_true(
    abs(as.numeric(row$hazard_ratio[[1L]]) - exp(log_hr)) <=
      1e-8 * max(1, exp(log_hr)),
    paste0(label, ": hazard_ratio must equal exp(log_hr).")
  )
  bounds <- c(
    lower = log(as.numeric(row$ci_95_lower[[1L]])),
    upper = log(as.numeric(row$ci_95_upper[[1L]]))
  )
  assert_true(
    all(is.finite(bounds)) && bounds[["lower"]] < log_hr &&
      log_hr < bounds[["upper"]],
    paste0(label, ": profile confidence bounds must be finite and ordered.")
  )
  expected_se <- (bounds[["upper"]] - bounds[["lower"]]) /
    (2 * stats::qnorm(0.975))
  observed_se <- as.numeric(row$se_log_hr[[1L]])
  se_tolerance <- 1e-6 * max(1, expected_se)
  assert_true(
    is.finite(observed_se) && observed_se > 0 &&
      abs(observed_se - expected_se) <= se_tolerance,
    paste0(
      label,
      ": se_log_hr must match the profile-CI width convention ",
      "(observed ", observed_se, ", expected ", expected_se,
      ", tolerance ", se_tolerance, ")."
    )
  )
  target_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  for (bound_name in names(bounds)) {
    bound <- bounds[[bound_name]]
    if (identical(method, "ps_stratified")) {
      evaluated <- nco_eval_stratified_breslow(
        beta = bound,
        treatment = reference$data$treatment,
        time = reference$data$time,
        status = reference$data$status,
        stratum_id = reference$data$stratum_id
      )
      profile_loglik <- evaluated$loglik
    } else {
      nuisance_data <- reference$data
      nuisance_data$offset_term <- bound * nuisance_data$treatment
      nuisance_terms <- c(
        "age", "prior_ulcer", "prior_hypertension",
        "prior_cad", "prior_gi_bleed"
      )
      nuisance_formula <- stats::as.formula(
        paste(
          "survival::Surv(time, status) ~",
          paste(
            c(nuisance_terms, "offset(offset_term)"),
            collapse = " + "
          )
        ),
        env = environment()
      )
      captured_warnings <- character(0)
      nuisance_fit <- withCallingHandlers(
        survival::coxph(
          nuisance_formula,
          data = nuisance_data,
          ties = "breslow",
          control = survival::coxph.control(
            eps = 1e-09,
            toler.chol = .Machine$double.eps^0.75,
            iter.max = 50L
          )
        ),
        warning = function(warning_condition) {
          captured_warnings <<- c(
            captured_warnings,
            conditionMessage(warning_condition)
          )
          invokeRestart("muffleWarning")
        }
      )
      assert_true(
        length(captured_warnings) == 0L,
        paste0(
          label, ": profile nuisance coxph emitted warning(s): ",
          paste(captured_warnings, collapse = "; "), "."
        )
      )
      nuisance_coefficients <- stats::coef(nuisance_fit)
      full_beta <- c(bound, unname(nuisance_coefficients))
      evaluated <- nco_eval_breslow_cox(
        beta = full_beta,
        X = reference$X,
        time = reference$data$time,
        status = reference$data$status
      )
      profile_loglik <- evaluated$loglik
    }
    drop_value <- reference$loglik - profile_loglik
    assert_true(
      is.finite(drop_value) &&
        abs(drop_value - target_drop) <= profile_tolerance,
      paste0(
        label, ": ", bound_name, " profile-likelihood bound must meet ",
        "the 95% chi-square cutoff within ", profile_tolerance,
        " (drop ", drop_value, ", target ", target_drop, ")."
      )
    )
  }
  invisible(NULL)
}

nco_compare_scalar <- function(observed, expected, label, tolerance = 1e-12) {
  assert_true(
    is.numeric(observed) && length(observed) == 1L &&
      is.finite(as.numeric(observed)) &&
      abs(as.numeric(observed) - as.numeric(expected)) <=
        tolerance * max(1, abs(as.numeric(expected))),
    paste0(
      label, ": expected ", format(as.numeric(expected), digits = 16),
      ", observed ", format(as.numeric(observed), digits = 16), "."
    )
  )
  invisible(TRUE)
}

nco_verify_empirical_agreement <- function(result, primary, label) {
  ok <- result$nco_estimates[
    result$nco_estimates$status == "OK",
    ,
    drop = FALSE
  ]
  reference_null <- EmpiricalCalibration::fitNull(
    logRr = ok$log_hr,
    seLogRr = ok$se_log_hr
  )
  assert_true(
    inherits(result$null, "null") && is.numeric(result$null) &&
      length(result$null) == 2L &&
      all(c("mean", "sd") %in% names(result$null)) &&
      is.finite(result$null[["mean"]]) &&
      is.finite(result$null[["sd"]]) &&
      result$null[["sd"]] >= 0,
    paste0(label, ": fitted null must be a finite EmpiricalCalibration null.")
  )
  nco_compare_scalar(
    result$null[["mean"]],
    reference_null[["mean"]],
    paste0(label, " null mean")
  )
  nco_compare_scalar(
    result$null[["sd"]],
    reference_null[["sd"]],
    paste0(label, " null sd")
  )
  reference_error <- EmpiricalCalibration::convertNullToErrorModel(
    null = reference_null
  )
  assert_true(
    inherits(result$error_model, "systematicErrorModel") &&
      is.numeric(result$error_model) &&
      length(result$error_model) == 4L &&
      identical(names(result$error_model), names(reference_error)) &&
      all(is.finite(result$error_model)),
    paste0(
      label,
      ": error_model must be a finite systematicErrorModel."
    )
  )
  for (field in names(reference_error)) {
    nco_compare_scalar(
      result$error_model[[field]],
      reference_error[[field]],
      paste0(label, " error_model ", field)
    )
  }
  reference_ci <- EmpiricalCalibration::calibrateConfidenceInterval(
    logRr = as.numeric(primary$log_hr[[1L]]),
    seLogRr = as.numeric(primary$se_log_hr[[1L]]),
    model = reference_error,
    ciWidth = 0.95
  )
  reference_p <- EmpiricalCalibration::calibrateP(
    null = reference_null,
    logRr = as.numeric(primary$log_hr[[1L]]),
    seLogRr = as.numeric(primary$se_log_hr[[1L]]),
    twoSided = TRUE
  )
  calibrated <- result$calibrated
  nco_compare_scalar(
    calibrated$null_mean[[1L]],
    reference_null[["mean"]],
    paste0(label, " calibrated null_mean")
  )
  nco_compare_scalar(
    calibrated$null_sd[[1L]],
    reference_null[["sd"]],
    paste0(label, " calibrated null_sd")
  )
  nco_compare_scalar(
    calibrated$calibrated_hr[[1L]],
    exp(reference_ci$logRr[[1L]]),
    paste0(label, " calibrated_hr")
  )
  nco_compare_scalar(
    calibrated$calibrated_ci_lower[[1L]],
    exp(reference_ci$logLb95Rr[[1L]]),
    paste0(label, " calibrated_ci_lower")
  )
  nco_compare_scalar(
    calibrated$calibrated_ci_upper[[1L]],
    exp(reference_ci$logUb95Rr[[1L]]),
    paste0(label, " calibrated_ci_upper")
  )
  nco_compare_scalar(
    calibrated$calibrated_log_hr[[1L]],
    reference_ci$logRr[[1L]],
    paste0(label, " calibrated_log_hr")
  )
  nco_compare_scalar(
    calibrated$calibrated_se_log_hr[[1L]],
    reference_ci$seLogRr[[1L]],
    paste0(label, " calibrated_se_log_hr")
  )
  nco_compare_scalar(
    calibrated$calibrated_p[[1L]],
    reference_p[[1L]],
    paste0(label, " calibrated_p")
  )
  expected_uncalibrated_p <- 2 * stats::pnorm(
    -abs(as.numeric(primary$log_hr[[1L]]) /
      as.numeric(primary$se_log_hr[[1L]]))
  )
  nco_compare_scalar(
    calibrated$uncalibrated_p[[1L]],
    expected_uncalibrated_p,
    paste0(label, " uncalibrated_p")
  )
  invisible(TRUE)
}

nco_verify_result_contract <- function(
    result, method, follow_up_mode, risk_window_start, min_estimable,
    primary, expected_status = "OK", label = "NCO result") {
  assert_true(
    is.list(result) &&
      identical(
        names(result),
        c(
          "nco_estimates", "null", "error_model",
          "calibrated", "calibration_diagnostics"
        )
      ),
    paste0(label, ": result must have the five planned list names.")
  )
  nco_estimates <- result$nco_estimates
  assert_true(
    is.data.frame(nco_estimates) &&
      identical(names(nco_estimates), nco_expected_nco_estimate_columns()),
    paste0(
      label,
      ": nco_estimates must have the enumerated planned fields."
    )
  )
  assert_true(
    is.integer(nco_estimates$outcome_id) &&
      is.integer(nco_estimates$concept_id) &&
      is.character(nco_estimates$concept_name) &&
      is.character(nco_estimates$status) &&
      is.character(nco_estimates$skip_reason) &&
      is.character(nco_estimates$skip_detail) &&
      is.integer(nco_estimates$celecoxib_n) &&
      is.integer(nco_estimates$celecoxib_events) &&
      is.integer(nco_estimates$comparator_n) &&
      is.integer(nco_estimates$comparator_events) &&
      all(vapply(
        nco_estimates[c(
          "log_hr", "se_log_hr", "hazard_ratio",
          "ci_95_lower", "ci_95_upper"
        )],
        is.numeric,
        logical(1)
      )),
    paste0(label, ": nco_estimates columns must have planned types.")
  )
  if (nrow(nco_estimates) > 0L) {
    assert_true(
      all(nco_estimates$status %in% c("OK", "SKIPPED")) &&
        all(diff(nco_estimates$outcome_id) > 0L) &&
        identical(
          nco_estimates$outcome_id,
          as.integer(1000L + seq_len(nrow(nco_estimates)))
        ),
      paste0(label, ": nco_estimates must be ordered audited rows.")
    )
  }
  calibrated <- result$calibrated
  assert_true(
    is.data.frame(calibrated) && nrow(calibrated) == 1L &&
      identical(names(calibrated), nco_expected_calibrated_columns()),
    paste0(label, ": calibrated must be one row with planned columns.")
  )
  assert_true(
    is.character(calibrated$method) &&
      identical(calibrated$method[[1L]], method) &&
      is.character(calibrated$status) &&
      identical(calibrated$status[[1L]], expected_status) &&
      is.character(calibrated$status_reason) &&
      is.character(calibrated$follow_up_mode) &&
      identical(calibrated$follow_up_mode[[1L]], follow_up_mode) &&
      is.integer(calibrated$risk_window_start) &&
      calibrated$risk_window_start[[1L]] == as.integer(risk_window_start) &&
      is.integer(calibrated$n_nco_total) &&
      calibrated$n_nco_total[[1L]] == as.integer(nrow(nco_estimates)) &&
      is.integer(calibrated$n_nco_estimable) &&
      calibrated$n_nco_estimable[[1L]] ==
        as.integer(sum(nco_estimates$status == "OK")) &&
      is.integer(calibrated$n_nco_skipped) &&
      calibrated$n_nco_skipped[[1L]] ==
        as.integer(sum(nco_estimates$status == "SKIPPED")) &&
      is.integer(calibrated$min_estimable) &&
      calibrated$min_estimable[[1L]] == as.integer(min_estimable),
    paste0(label, ": calibrated metadata/counts must match the request.")
  )
  estimate_fields <- c(
    "null_mean", "null_sd", "uncalibrated_hr", "uncalibrated_ci_lower",
    "uncalibrated_ci_upper", "uncalibrated_log_hr",
    "uncalibrated_se_log_hr", "uncalibrated_p", "calibrated_hr",
    "calibrated_ci_lower", "calibrated_ci_upper", "calibrated_log_hr",
    "calibrated_se_log_hr", "calibrated_p"
  )
  assert_true(
    all(vapply(
      calibrated[estimate_fields],
      is.numeric,
      logical(1)
    )),
    paste0(label, ": calibrated numeric fields must be numeric.")
  )
  nco_compare_scalar(
    calibrated$uncalibrated_hr[[1L]],
    as.numeric(primary$hazard_ratio[[1L]]),
    paste0(label, " uncalibrated_hr")
  )
  nco_compare_scalar(
    calibrated$uncalibrated_ci_lower[[1L]],
    as.numeric(primary$ci_95_lower[[1L]]),
    paste0(label, " uncalibrated_ci_lower")
  )
  nco_compare_scalar(
    calibrated$uncalibrated_ci_upper[[1L]],
    as.numeric(primary$ci_95_upper[[1L]]),
    paste0(label, " uncalibrated_ci_upper")
  )
  nco_compare_scalar(
    calibrated$uncalibrated_log_hr[[1L]],
    as.numeric(primary$log_hr[[1L]]),
    paste0(label, " uncalibrated_log_hr")
  )
  nco_compare_scalar(
    calibrated$uncalibrated_se_log_hr[[1L]],
    as.numeric(primary$se_log_hr[[1L]]),
    paste0(label, " uncalibrated_se_log_hr")
  )
  nco_compare_scalar(
    calibrated$uncalibrated_p[[1L]],
    2 * stats::pnorm(
      -abs(as.numeric(primary$log_hr[[1L]]) /
        as.numeric(primary$se_log_hr[[1L]]))
    ),
    paste0(label, " uncalibrated_p")
  )
  diagnostics <- result$calibration_diagnostics
  assert_true(
    is.list(diagnostics) &&
      identical(
        names(diagnostics),
        nco_expected_diagnostic_fields()
      ),
    paste0(label, ": calibration_diagnostics must have planned fields.")
  )
  assert_true(
    identical(diagnostics$method, method) &&
      identical(diagnostics$status, expected_status) &&
      identical(diagnostics$follow_up_mode, follow_up_mode) &&
      is.integer(diagnostics$risk_window_start) &&
      diagnostics$risk_window_start == as.integer(risk_window_start) &&
      is.integer(diagnostics$n_nco_total) &&
      diagnostics$n_nco_total == calibrated$n_nco_total[[1L]] &&
      is.integer(diagnostics$n_nco_estimable) &&
      diagnostics$n_nco_estimable == calibrated$n_nco_estimable[[1L]] &&
      is.integer(diagnostics$n_nco_skipped) &&
      diagnostics$n_nco_skipped == calibrated$n_nco_skipped[[1L]] &&
      is.integer(diagnostics$min_estimable) &&
      diagnostics$min_estimable == as.integer(min_estimable) &&
      is.character(diagnostics$reason) && length(diagnostics$reason) == 1L &&
      is.character(diagnostics$staged_table_name) &&
      length(diagnostics$staged_table_name) == 1L &&
      is.character(diagnostics$stratum_input_source) &&
      length(diagnostics$stratum_input_source) == 1L &&
      is.integer(diagnostics$n_aligned_subjects) &&
      length(diagnostics$n_aligned_subjects) == 1L &&
      !is.na(diagnostics$n_aligned_subjects) &&
      diagnostics$n_aligned_subjects >= 0L,
    paste0(label, ": diagnostic fields must match result metadata.")
  )
  skip_counts <- diagnostics$skip_reason_counts
  assert_true(
    is.data.frame(skip_counts) &&
      identical(names(skip_counts), c("skip_reason", "n")) &&
      is.character(skip_counts$skip_reason) &&
      is.integer(skip_counts$n),
    paste0(
      label,
      ": skip_reason_counts must be a data.frame(skip_reason, n)."
    )
  )
  skipped <- nco_estimates[nco_estimates$status == "SKIPPED", , drop = FALSE]
  if (nrow(skipped) == 0L) {
    assert_true(
      nrow(skip_counts) == 0L,
      paste0(label, ": skip_reason_counts must be empty when none skipped.")
    )
  } else {
    reason_table <- as.data.frame(
      table(skipped$skip_reason),
      stringsAsFactors = FALSE
    )
    names(reason_table) <- c("skip_reason", "n")
    reason_table$n <- as.integer(reason_table$n)
    reason_table <- reason_table[
      order(reason_table$skip_reason, method = "radix"),
      ,
      drop = FALSE
    ]
    rownames(reason_table) <- NULL
    assert_true(
      identical(skip_counts$skip_reason, reason_table$skip_reason) &&
        identical(skip_counts$n, reason_table$n),
      paste0(label, ": skip_reason_counts must match skipped controls.")
    )
  }
  ok_calibrated_fields <- c(
    "null_mean", "null_sd", "calibrated_hr", "calibrated_ci_lower",
    "calibrated_ci_upper", "calibrated_log_hr", "calibrated_se_log_hr",
    "calibrated_p"
  )
  if (identical(expected_status, "OK")) {
    assert_true(
      is.na(calibrated$status_reason[[1L]]) &&
        inherits(result$null, "null") &&
        inherits(result$error_model, "systematicErrorModel") &&
        all(vapply(
          calibrated[ok_calibrated_fields],
          function(column) all(is.finite(column)),
          logical(1)
        )) &&
        calibrated$null_sd[[1L]] >= 0 &&
        calibrated$calibrated_hr[[1L]] > 0 &&
        calibrated$calibrated_ci_lower[[1L]] > 0 &&
        calibrated$calibrated_ci_upper[[1L]] > 0 &&
        calibrated$calibrated_ci_lower[[1L]] <
          calibrated$calibrated_ci_upper[[1L]] &&
        calibrated$calibrated_p[[1L]] >= 0 &&
        calibrated$calibrated_p[[1L]] <= 1,
      paste0(label, ": OK calibration fields must be finite and valid.")
    )
  } else {
    assert_true(
      is.null(result$null) &&
        is.null(result$error_model) &&
        !is.na(calibrated$status_reason[[1L]]) &&
        nzchar(calibrated$status_reason[[1L]]) &&
        nzchar(diagnostics$reason) &&
        all(vapply(
          calibrated[ok_calibrated_fields],
          function(column) all(is.na(column)),
          logical(1)
        )),
      paste0(
        label,
        ": INSUFFICIENT_CONTROLS must report structured NA diagnostics."
      )
    )
  }
  if (nrow(nco_estimates) > 0L) {
    ok <- nco_estimates$status == "OK"
    skipped_mask <- nco_estimates$status == "SKIPPED"
    assert_true(
      all(is.na(nco_estimates$skip_reason[ok])) &&
        all(is.na(nco_estimates$skip_detail[ok])) &&
        all(is.finite(as.matrix(nco_estimates[ok, c(
          "log_hr", "se_log_hr", "hazard_ratio",
          "ci_95_lower", "ci_95_upper"
        )]))) &&
        all(nco_estimates$se_log_hr[ok] > 0) &&
        all(nco_estimates$hazard_ratio[ok] > 0) &&
        all(nco_estimates$ci_95_lower[ok] > 0) &&
        all(nco_estimates$ci_95_upper[ok] > 0) &&
        all(
          nco_estimates$ci_95_lower[ok] <
            nco_estimates$ci_95_upper[ok]
        ) &&
        all(
          abs(
            nco_estimates$hazard_ratio[ok] -
              exp(nco_estimates$log_hr[ok])
          ) <= 1e-8 * pmax(1, nco_estimates$hazard_ratio[ok])
        ) &&
        all(
          nco_estimates$skip_reason[skipped_mask] %in% c(
            "zero_events_in_arm", "no_informative_strata",
            "zero_events_in_covariate_level",
            "unidentifiable_or_separated", "outcome_model_failed"
          )
        ) &&
        all(nzchar(nco_estimates$skip_detail[skipped_mask])) &&
        all(is.na(as.matrix(nco_estimates[skipped_mask, c(
          "log_hr", "se_log_hr", "hazard_ratio",
          "ci_95_lower", "ci_95_upper"
        )]))),
      paste0(label, ": per-control audit status fields are invalid.")
    )
  }
  invisible(TRUE)
}

nco_expected_skip_status <- function(
    result, outcome_id, status, skip_reason = NULL, label = "NCO") {
  row <- result$nco_estimates[
    result$nco_estimates$outcome_id == as.integer(outcome_id),
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(row) == 1L && identical(row$status[[1L]], status),
    paste0(
      label, ": control ", outcome_id, " must have status ", status,
      "; observed ", if (nrow(row) == 1L) row$status[[1L]] else "<none>",
      "."
    )
  )
  if (!is.null(skip_reason) && identical(status, "SKIPPED")) {
    assert_true(
      row$skip_reason[[1L]] %in% skip_reason,
      paste0(
        label, ": control ", outcome_id, " skip_reason must be one of [",
        paste(skip_reason, collapse = ", "), "]; observed ",
        row$skip_reason[[1L]], "."
      )
    )
  }
  invisible(row)
}

nco_assert_identical_core <- function(
    actual, expected, label, check_calibrated = TRUE) {
  assert_true(
    identical(actual$nco_estimates, expected$nco_estimates) &&
      identical(actual$null, expected$null) &&
      identical(actual$error_model, expected$error_model) &&
      (!check_calibrated || identical(actual$calibrated, expected$calibrated)),
    paste0(
      label,
      ": repeated/alignment-equivalent calibration must be identical."
    )
  )
  invisible(TRUE)
}

nco_create_minimal_concept_db <- function(path, rows) {
  if (file.exists(path)) {
    stop("Minimal concept database already exists: ", path, call. = FALSE)
  }
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = path
  )
  tryCatch(
    {
      DBI::dbExecute(
        connection,
        paste(
          "CREATE TABLE main.concept (",
          "concept_id INTEGER, concept_name VARCHAR, domain_id VARCHAR)"
        )
      )
      if (nrow(rows) > 0L) {
        DBI::dbAppendTable(
          connection,
          DBI::Id(schema = "main", table = "concept"),
          rows
        )
      }
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(path, ".wal")),
    paste0("Minimal concept database must not have a WAL: ", path, ".")
  )
  Sys.chmod(path, "0444")
  path
}

nco_verify_concepts_table <- function(concepts, expected, label) {
  assert_true(
    is.data.frame(concepts) &&
      identical(
        names(concepts),
        c("outcome_id", "concept_id", "concept_name")
      ) &&
      is.integer(concepts$outcome_id) &&
      is.integer(concepts$concept_id) &&
      is.character(concepts$concept_name) &&
      nrow(concepts) == nrow(expected) &&
      identical(concepts$outcome_id, expected$outcome_id) &&
      identical(concepts$concept_id, expected$concept_id) &&
      identical(concepts$concept_name, expected$concept_name),
    paste0(label, ": discovered concepts must match expected sorted rows.")
  )
  invisible(TRUE)
}

nco_verify_direct_staging <- function(
    rich_fixture, rich_db_path, scratch_root) {
  staging_db <- file.path(scratch_root, "nco-direct-staging.duckdb")
  copied <- file.copy(
    rich_db_path,
    staging_db,
    overwrite = TRUE,
    copy.mode = FALSE
  )
  assert_true(
    isTRUE(copied) && file.exists(staging_db),
    "Could not copy rich fixture for direct staging checks."
  )
  Sys.chmod(staging_db, "0644")
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = staging_db
  )
  on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)
  concepts <- discover_negative_control_concepts(
    connection = connection,
    min_controls = 5L,
    cdm_schema = "main"
  )
  nco_verify_concepts_table(
    concepts,
    rich_fixture$nco_concepts,
    "Direct staging discovery"
  )
  staged_count <- stage_negative_control_outcomes(
    connection = connection,
    nco_concepts = concepts,
    results_schema = "results",
    table_name = "dag_nco_outcomes",
    cdm_schema = "main"
  )
  expected_count <- as.integer(nrow(rich_fixture$nco_occurrences))
  assert_true(
    is.integer(staged_count) && length(staged_count) == 1L &&
      staged_count == expected_count,
    paste0(
      "Direct staging must return exact staged row count ",
      expected_count, "; observed ", staged_count, "."
    )
  )
  staged_rows <- DBI::dbGetQuery(
    connection,
    paste(
      "SELECT CAST(cohort_definition_id AS INTEGER) AS outcome_id,",
      "CAST(subject_id AS VARCHAR) AS person_id,",
      "CAST(cohort_start_date AS VARCHAR) AS start_date,",
      "CAST(cohort_end_date AS VARCHAR) AS end_date",
      "FROM results.dag_nco_outcomes"
    )
  )
  expected_dates <- as.Date(rich_fixture$eligible$index_date[
    match(
      rich_fixture$nco_occurrences$person_id,
      rich_fixture$eligible$person_id
    )
  ] + rich_fixture$nco_occurrences$offset)
  expected_rows <- data.frame(
    outcome_id = as.integer(rich_fixture$nco_occurrences$outcome_id),
    person_id = as.character(rich_fixture$nco_occurrences$person_id),
    start_date = format(expected_dates, "%Y-%m-%d"),
    end_date = format(expected_dates, "%Y-%m-%d"),
    stringsAsFactors = FALSE
  )
  sort_rows <- function(data) {
    ordered <- data[
      order(data$outcome_id, data$person_id, data$start_date),
      ,
      drop = FALSE
    ]
    rownames(ordered) <- NULL
    ordered
  }
  assert_true(
    identical(sort_rows(staged_rows), sort_rows(expected_rows)),
    "Direct staging must materialize exact point-event outcome rows."
  )
  expect_error_matching(
    stage_negative_control_outcomes(
      connection = connection,
      nco_concepts = concepts,
      results_schema = "results",
      table_name = "dag_nco_outcomes",
      cdm_schema = "main"
    ),
    pattern = "collision|exists|existing|already|table|view",
    message = "Second direct staging call must abort on table collision.",
    mentions = c("dag_nco_outcomes")
  )
  expect_error_matching(
    stage_negative_control_outcomes(
      connection = connection,
      nco_concepts = concepts,
      results_schema = "results",
      table_name = "DAG_NCO_OUTCOMES",
      cdm_schema = "main"
    ),
    pattern = "collision|exists|existing|already|table|view",
    message = "Direct staging collision check must be case-insensitive."
  )
  bad_concepts <- concepts
  bad_concepts$outcome_id[[1L]] <- 3L
  expect_error_matching(
    stage_negative_control_outcomes(
      connection = connection,
      nco_concepts = bad_concepts,
      results_schema = "results",
      table_name = "dag_nco_bad_reserved",
      cdm_schema = "main"
    ),
    pattern = "outcome[_ ]?id|reserved|primary|exposure|conflict|core|3",
    message = paste(
      "Direct staging must reject reserved primary/exposure",
      "outcome ID."
    )
  )
  reserved_exists <- DBI::dbGetQuery(
    connection,
    paste(
      "SELECT COUNT(*) AS n FROM information_schema.tables",
      "WHERE lower(table_schema) = 'results'",
      "AND lower(table_name) = 'dag_nco_bad_reserved'"
    )
  )$n[[1L]]
  assert_true(
    reserved_exists == 0L,
    "Rejected direct staging must not create a target table."
  )
  null_person <- rich_fixture$eligible$person_id[[1L]]
  null_concept <- concepts$concept_id[[1L]]
  max_id <- DBI::dbGetQuery(
    connection,
    paste(
      "SELECT COALESCE(MAX(condition_occurrence_id), 0) AS max_id",
      "FROM main.condition_occurrence"
    )
  )$max_id[[1L]]
  DBI::dbExecute(
    connection,
    paste0(
      "INSERT INTO main.condition_occurrence ",
      "(condition_occurrence_id, person_id, condition_concept_id, ",
      "condition_type_concept_id, condition_status_concept_id, ",
      "condition_start_date) VALUES (",
      format(as.numeric(max_id) + 1, scientific = FALSE),
      ", ", null_person, ", ", null_concept,
      ", 0, 0, NULL)"
    )
  )
  expect_error_matching(
    stage_negative_control_outcomes(
      connection = connection,
      nco_concepts = concepts,
      results_schema = "results",
      table_name = "dag_nco_bad_date",
      cdm_schema = "main"
    ),
    pattern = "NULL|missing|date|condition_start_date|invalid",
    message = "Direct staging must reject NULL condition_start_date.",
    mentions = c(as.character(null_concept), as.character(null_person))
  )
  bad_date_exists <- DBI::dbGetQuery(
    connection,
    paste(
      "SELECT COUNT(*) AS n FROM information_schema.tables",
      "WHERE lower(table_schema) = 'results'",
      "AND lower(table_name) = 'dag_nco_bad_date'"
    )
  )$n[[1L]]
  assert_true(
    bad_date_exists == 0L,
    "Rejected direct staging must not leave a partial target table."
  )
  invisible(TRUE)
}

nco_check_discovery_validation <- function(
    scratch_root, rich_db_path, rich_fixture) {
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = rich_db_path,
    read_only = TRUE
  )
  concepts <- tryCatch(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 5L,
      cdm_schema = "main"
    ),
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  nco_verify_concepts_table(
    concepts,
    rich_fixture$nco_concepts,
    "Rich source discovery"
  )
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = rich_db_path,
    read_only = TRUE
  )
  expect_error_matching(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 11L,
      cdm_schema = "main"
    ),
    pattern = "min_controls|required|found|insufficient|11",
    message = paste(
      "Discovery must fail closed when min_controls exceeds",
      "found count."
    ),
    mentions = c("10", "11", "main")
  )
  expect_error_matching(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = -1L,
      cdm_schema = "main"
    ),
    pattern = "min_controls|negative|nonnegative|whole",
    message = "Discovery must reject negative min_controls."
  )
  expect_error_matching(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 5L,
      cdm_schema = "main;bad"
    ),
    pattern = "schema|identifier|cdm_schema",
    message = "Discovery must reject malformed cdm_schema identifiers."
  )
  DBI::dbDisconnect(connection, shutdown = TRUE)

  closed_connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = rich_db_path,
    read_only = TRUE
  )
  DBI::dbDisconnect(closed_connection, shutdown = TRUE)
  expect_error_matching(
    discover_negative_control_concepts(
      connection = closed_connection,
      min_controls = 5L,
      cdm_schema = "main"
    ),
    pattern = "connection|open|valid|closed",
    message = "Discovery must fail closed on a closed connection."
  )

  empty_rows <- data.frame(
    concept_id = integer(0),
    concept_name = character(0),
    domain_id = character(0),
    stringsAsFactors = FALSE
  )
  empty_db <- nco_create_minimal_concept_db(
    path = file.path(scratch_root, "nco-empty-concepts.duckdb"),
    rows = empty_rows
  )
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = empty_db,
    read_only = TRUE
  )
  empty_concepts <- tryCatch(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 0L,
      cdm_schema = "main"
    ),
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  nco_verify_concepts_table(
    empty_concepts,
    data.frame(
      outcome_id = integer(0),
      concept_id = integer(0),
      concept_name = character(0),
      stringsAsFactors = FALSE
    ),
    "Empty discovery"
  )
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = empty_db,
    read_only = TRUE
  )
  expect_error_matching(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 1L,
      cdm_schema = "main"
    ),
    pattern = "min_controls|required|found|insufficient|0",
    message = "Discovery must fail closed when no controls are found.",
    mentions = c("0", "1", "main")
  )
  DBI::dbDisconnect(connection, shutdown = TRUE)

  duplicate_db <- nco_create_minimal_concept_db(
    path = file.path(scratch_root, "nco-duplicate-concepts.duckdb"),
    rows = data.frame(
      concept_id = c(8100001L, 8100001L),
      concept_name = c(
        "Synthetic control: duplicate A",
        "Synthetic control: duplicate B"
      ),
      domain_id = c("Condition", "Condition"),
      stringsAsFactors = FALSE
    )
  )
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = duplicate_db,
    read_only = TRUE
  )
  expect_error_matching(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 0L,
      cdm_schema = "main"
    ),
    pattern = "duplicate|unique|distinct",
    message = "Discovery must reject duplicate concept_id rows.",
    mentions = c("8100001")
  )
  DBI::dbDisconnect(connection, shutdown = TRUE)

  nonpositive_db <- nco_create_minimal_concept_db(
    path = file.path(scratch_root, "nco-nonpositive-concepts.duckdb"),
    rows = data.frame(
      concept_id = c(0L, 8100002L),
      concept_name = c(
        "Synthetic control: invalid zero",
        "Synthetic control: valid"
      ),
      domain_id = c("Condition", "Condition"),
      stringsAsFactors = FALSE
    )
  )
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = nonpositive_db,
    read_only = TRUE
  )
  expect_error_matching(
    discover_negative_control_concepts(
      connection = connection,
      min_controls = 0L,
      cdm_schema = "main"
    ),
    pattern = "concept[_ ]?id|positive|invalid|range|whole",
    message = "Discovery must reject non-positive concept_id rows."
  )
  DBI::dbDisconnect(connection, shutdown = TRUE)
  invisible(TRUE)
}

nco_verify_rich_estimates <- function(
    cal_ps, cal_dag, fixture, primary_ps, primary_dag, study,
    stratum_assignments, label) {
  nco_verify_result_contract(
    cal_ps,
    method = "ps_stratified",
    follow_up_mode = study$follow_up_mode,
    risk_window_start = study$risk_window_start,
    min_estimable = 5L,
    primary = primary_ps,
    expected_status = "OK",
    label = paste(label, "ps_stratified")
  )
  nco_verify_result_contract(
    cal_dag,
    method = "dag_adjusted",
    follow_up_mode = study$follow_up_mode,
    risk_window_start = study$risk_window_start,
    min_estimable = 5L,
    primary = primary_dag,
    expected_status = "OK",
    label = paste(label, "dag_adjusted")
  )
  assert_true(
    identical(
      cal_ps$nco_estimates$outcome_id,
      fixture$nco_concepts$outcome_id
    ) &&
      identical(
        cal_ps$nco_estimates$concept_id,
        fixture$nco_concepts$concept_id
      ) &&
      identical(
        cal_ps$nco_estimates$concept_name,
        fixture$nco_concepts$concept_name
      ) &&
      identical(
        cal_dag$nco_estimates$outcome_id,
        fixture$nco_concepts$outcome_id
      ) &&
      identical(
        cal_dag$nco_estimates$concept_id,
        fixture$nco_concepts$concept_id
      ) &&
      identical(
        cal_dag$nco_estimates$concept_name,
        fixture$nco_concepts$concept_name
      ),
    paste0(
      label,
      ": audited controls must preserve discovered outcome/concept metadata."
    )
  )
  assert_true(
    cal_ps$calibration_diagnostics$stratum_input_source ==
      "stratum_assignments" &&
      is.na(cal_dag$calibration_diagnostics$stratum_input_source),
    paste0(
      label,
      ": stratum_input_source must record the estimator input source."
    )
  )
  for (outcome_id in 1001:1006) {
    nco_expected_skip_status(
      cal_ps,
      outcome_id = outcome_id,
      status = "OK",
      label = paste(label, "ps_stratified")
    )
    nco_expected_skip_status(
      cal_dag,
      outcome_id = outcome_id,
      status = "OK",
      label = paste(label, "dag_adjusted")
    )
  }
  for (outcome_id in c(1007L, 1008L)) {
    nco_expected_skip_status(
      cal_ps,
      outcome_id = outcome_id,
      status = "SKIPPED",
      skip_reason = "zero_events_in_arm",
      label = paste(label, "ps_stratified")
    )
    nco_expected_skip_status(
      cal_dag,
      outcome_id = outcome_id,
      status = "SKIPPED",
      skip_reason = "zero_events_in_arm",
      label = paste(label, "dag_adjusted")
    )
  }
  nco_expected_skip_status(
    cal_ps,
    outcome_id = 1009L,
    status = "OK",
    label = paste(label, "ps_stratified")
  )
  sparse_dag <- nco_expected_skip_status(
    cal_dag,
    outcome_id = 1009L,
    status = "SKIPPED",
    skip_reason = "zero_events_in_covariate_level",
    label = paste(label, "dag_adjusted")
  )
  assert_true(
    grepl(
      "gi|bleed|4990|prior_gi",
      sparse_dag$skip_detail[[1L]],
      ignore.case = TRUE
    ),
    paste0(
      label,
      ": sparse-covariate skip_detail must name the affected covariate."
    )
  )
  separated_ps <- nco_expected_skip_status(
    cal_ps,
    outcome_id = 1010L,
    status = "SKIPPED",
    skip_reason = c(
      "no_informative_strata", "unidentifiable_or_separated",
      "outcome_model_failed"
    ),
    label = paste(label, "ps_stratified")
  )
  separated_dag <- nco_expected_skip_status(
    cal_dag,
    outcome_id = 1010L,
    status = "SKIPPED",
    skip_reason = c(
      "unidentifiable_or_separated", "outcome_model_failed"
    ),
    label = paste(label, "dag_adjusted")
  )
  for (skipped_detail in c(
      separated_ps$skip_detail[[1L]],
      separated_dag$skip_detail[[1L]])) {
    assert_true(
      grepl(
        paste(
          "separat|monotone|informative|stratum|strata|unidentifiable|",
          "converg|infinite|failure|model|reference|breslow|failed"
        ),
        skipped_detail,
        ignore.case = TRUE
      ),
      paste0(
        label,
        ": separated/uninformative skip_detail must be meaningful."
      )
    )
  }
  zero_detail <- cal_dag$nco_estimates$skip_detail[
    cal_dag$nco_estimates$outcome_id == 1007L
  ][[1L]]
  assert_true(
    grepl("comparator|arm|zero|event", zero_detail, ignore.case = TRUE),
    paste0(label, ": zero-event skip_detail must be meaningful.")
  )
  for (row_index in seq_len(nrow(cal_ps$nco_estimates))) {
    row <- cal_ps$nco_estimates[row_index, , drop = FALSE]
    pop_ps <- nco_expected_population(
      fixture = fixture,
      canonical = study$canonical,
      outcome_id = row$outcome_id[[1L]],
      risk_start = study$risk_window_start,
      method = "ps_stratified",
      stratum_assignments = stratum_assignments,
      follow_up_mode = study$follow_up_mode
    )
    nco_verify_control_agreement(
      row = row,
      population = pop_ps,
      method = "ps_stratified",
      label = paste0(label, " ps control ", row$outcome_id[[1L]])
    )
  }
  for (row_index in seq_len(nrow(cal_dag$nco_estimates))) {
    row <- cal_dag$nco_estimates[row_index, , drop = FALSE]
    pop_dag <- nco_expected_population(
      fixture = fixture,
      canonical = study$canonical,
      outcome_id = row$outcome_id[[1L]],
      risk_start = study$risk_window_start,
      method = "dag_adjusted",
      follow_up_mode = study$follow_up_mode
    )
    nco_verify_control_agreement(
      row = row,
      population = pop_dag,
      method = "dag_adjusted",
      label = paste0(label, " dag control ", row$outcome_id[[1L]])
    )
  }
  ok_ps <- cal_ps$nco_estimates[
    cal_ps$nco_estimates$status == "OK",
    ,
    drop = FALSE
  ]
  ok_dag <- cal_dag$nco_estimates[
    cal_dag$nco_estimates$status == "OK",
    ,
    drop = FALSE
  ]
  assert_true(
    any(ok_ps$log_hr > 0) && any(ok_ps$log_hr < 0) &&
      any(ok_dag$log_hr > 0) && any(ok_dag$log_hr < 0),
    paste0(
      label,
      ": estimable controls must include positive and negative effects."
    )
  )
  nco_verify_empirical_agreement(
    cal_ps,
    primary = primary_ps,
    label = paste(label, "ps_stratified")
  )
  nco_verify_empirical_agreement(
    cal_dag,
    primary = primary_dag,
    label = paste(label, "dag_adjusted")
  )
  stage_ps <- cal_ps$calibration_diagnostics$staged_table_name
  stage_dag <- cal_dag$calibration_diagnostics$staged_table_name
  assert_true(
    grepl("^dag_nco_outcomes_[0-9a-fA-F]{12}$", stage_ps) &&
      grepl("^dag_nco_outcomes_[0-9a-fA-F]{12}$", stage_dag) &&
      !identical(stage_ps, stage_dag),
    paste0(
      label,
      ": both calibrations must use distinct ephemeral staging tables."
    )
  )
  invisible(TRUE)
}

nco_verify_insufficient_case_a <- function(
    result, fixture, study, primary, label) {
  nco_verify_result_contract(
    result,
    method = "dag_adjusted",
    follow_up_mode = study$follow_up_mode,
    risk_window_start = study$risk_window_start,
    min_estimable = 5L,
    primary = primary,
    expected_status = "INSUFFICIENT_CONTROLS",
    label = label
  )
  assert_true(
    result$calibrated$n_nco_total[[1L]] == 7L &&
      result$calibrated$n_nco_estimable[[1L]] == 4L &&
      result$calibrated$n_nco_skipped[[1L]] == 3L &&
      nrow(result$nco_estimates) == 7L,
    paste0(label, ": Case A counts must be 7 total, 4 estimable, 3 skipped.")
  )
  for (outcome_id in 1001:1004) {
    nco_expected_skip_status(
      result,
      outcome_id = outcome_id,
      status = "OK",
      label = label
    )
    row <- result$nco_estimates[
      result$nco_estimates$outcome_id == outcome_id,
      ,
      drop = FALSE
    ]
    population <- nco_expected_population(
      fixture = fixture,
      canonical = study$canonical,
      outcome_id = outcome_id,
      risk_start = study$risk_window_start,
      method = "dag_adjusted",
      follow_up_mode = study$follow_up_mode
    )
    nco_verify_control_agreement(
      row = row,
      population = population,
      method = "dag_adjusted",
      label = paste0(label, " control ", outcome_id)
    )
  }
  zero_row <- nco_expected_skip_status(
    result,
    outcome_id = 1005L,
    status = "SKIPPED",
    skip_reason = "zero_events_in_arm",
    label = label
  )
  sparse_row <- nco_expected_skip_status(
    result,
    outcome_id = 1006L,
    status = "SKIPPED",
    skip_reason = "zero_events_in_covariate_level",
    label = label
  )
  separated_row <- nco_expected_skip_status(
    result,
    outcome_id = 1007L,
    status = "SKIPPED",
    skip_reason = c(
      "unidentifiable_or_separated", "outcome_model_failed"
    ),
    label = label
  )
  reasons <- c(
    zero_row$skip_reason[[1L]],
    sparse_row$skip_reason[[1L]],
    separated_row$skip_reason[[1L]]
  )
  assert_true(
    length(unique(reasons)) == 3L,
    paste0(label, ": Case A skipped controls must have distinct reasons.")
  )
  assert_true(
    nrow(result$calibration_diagnostics$skip_reason_counts) == 3L &&
      all(result$calibration_diagnostics$skip_reason_counts$n == 1L),
    paste0(label, ": Case A skip_reason_counts must have three distinct rows.")
  )
  reason_text <- result$calibrated$status_reason[[1L]]
  assert_true(
    grepl("insufficient|estimable", reason_text, ignore.case = TRUE) &&
      grepl("\\b4\\b", reason_text) &&
      grepl("\\b5\\b", reason_text),
    paste0(
      label,
      ": insufficient status_reason must explain the 4/5 control shortfall."
    )
  )
  assert_true(
    !is.na(result$calibration_diagnostics$staged_table_name) &&
      grepl(
        "^dag_nco_outcomes_[0-9a-fA-F]{12}$",
        result$calibration_diagnostics$staged_table_name
      ),
    paste0(
      label,
      ": Case A diagnostics must record the ephemeral staging table."
    )
  )
  invisible(TRUE)
}

nco_verify_insufficient_zero <- function(
    result, primary, follow_up_mode, risk_window_start, label) {
  nco_verify_result_contract(
    result,
    method = "dag_adjusted",
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    min_estimable = 5L,
    primary = primary,
    expected_status = "INSUFFICIENT_CONTROLS",
    label = label
  )
  assert_true(
    nrow(result$nco_estimates) == 0L &&
      result$calibrated$n_nco_total[[1L]] == 0L &&
      result$calibrated$n_nco_estimable[[1L]] == 0L &&
      result$calibrated$n_nco_skipped[[1L]] == 0L &&
      nrow(result$calibration_diagnostics$skip_reason_counts) == 0L &&
      is.na(result$calibration_diagnostics$staged_table_name) &&
      is.na(result$calibration_diagnostics$stratum_input_source) &&
      is.integer(result$calibration_diagnostics$n_aligned_subjects) &&
      length(result$calibration_diagnostics$n_aligned_subjects) == 1L &&
      !is.na(result$calibration_diagnostics$n_aligned_subjects) &&
      result$calibration_diagnostics$n_aligned_subjects >= 0L,
    paste0(
      label,
      ": zero-control result must report accurate non-fatal diagnostics."
    )
  )
  reason_text <- result$calibrated$status_reason[[1L]]
  assert_true(
    grepl("0", reason_text, fixed = TRUE) &&
      grepl("insufficient|estimable", reason_text, ignore.case = TRUE),
    paste0(
      label,
      ": zero-control status_reason must explain the 0-control shortfall."
    )
  )
  invisible(TRUE)
}

nco_verify_insufficient_three <- function(
    result, fixture, study, primary, label) {
  nco_verify_result_contract(
    result,
    method = "dag_adjusted",
    follow_up_mode = study$follow_up_mode,
    risk_window_start = study$risk_window_start,
    min_estimable = 5L,
    primary = primary,
    expected_status = "INSUFFICIENT_CONTROLS",
    label = label
  )
  assert_true(
    nrow(result$nco_estimates) == 3L &&
      result$calibrated$n_nco_total[[1L]] == 3L &&
      result$calibrated$n_nco_estimable[[1L]] == 3L &&
      result$calibrated$n_nco_skipped[[1L]] == 0L &&
      nrow(result$calibration_diagnostics$skip_reason_counts) == 0L &&
      all(result$nco_estimates$status == "OK"),
    paste0(
      label,
      ": three-estimable result must report 3 total and 3 estimable."
    )
  )
  for (outcome_id in 1001:1003) {
    row <- result$nco_estimates[
      result$nco_estimates$outcome_id == outcome_id,
      ,
      drop = FALSE
    ]
    population <- nco_expected_population(
      fixture = fixture,
      canonical = study$canonical,
      outcome_id = outcome_id,
      risk_start = study$risk_window_start,
      method = "dag_adjusted",
      follow_up_mode = study$follow_up_mode
    )
    nco_verify_control_agreement(
      row = row,
      population = population,
      method = "dag_adjusted",
      label = paste0(label, " control ", outcome_id)
    )
  }
  reason_text <- result$calibrated$status_reason[[1L]]
  assert_true(
    grepl("\\b3\\b", reason_text) &&
      grepl("\\b5\\b", reason_text) &&
      grepl("insufficient|estimable", reason_text, ignore.case = TRUE),
    paste0(
      label,
      ": three-estimable status_reason must explain the 3/5 shortfall."
    )
  )
  invisible(TRUE)
}

nco_verify_five_estimable <- function(
    result, fixture, study, primary, label) {
  nco_verify_result_contract(
    result,
    method = "dag_adjusted",
    follow_up_mode = study$follow_up_mode,
    risk_window_start = study$risk_window_start,
    min_estimable = 5L,
    primary = primary,
    expected_status = "OK",
    label = label
  )
  assert_true(
    nrow(result$nco_estimates) == 5L &&
      result$calibrated$n_nco_total[[1L]] == 5L &&
      result$calibrated$n_nco_estimable[[1L]] == 5L &&
      result$calibrated$n_nco_skipped[[1L]] == 0L &&
      all(result$nco_estimates$status == "OK"),
    paste0(
      label,
      ": exactly five estimable controls must yield status OK."
    )
  )
  for (outcome_id in 1001:1005) {
    row <- result$nco_estimates[
      result$nco_estimates$outcome_id == outcome_id,
      ,
      drop = FALSE
    ]
    population <- nco_expected_population(
      fixture = fixture,
      canonical = study$canonical,
      outcome_id = outcome_id,
      risk_start = study$risk_window_start,
      method = "dag_adjusted",
      follow_up_mode = study$follow_up_mode
    )
    nco_verify_control_agreement(
      row = row,
      population = population,
      method = "dag_adjusted",
      label = paste0(label, " control ", outcome_id)
    )
  }
  nco_verify_empirical_agreement(
    result,
    primary = primary,
    label = label
  )
  invisible(TRUE)
}

nco_run_mode_callback <- function(
    graph, db_path, fixture, proxy_settings, follow_up_mode,
    risk_window_start) {
  capture <- new.env(parent = emptyenv())
  with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      capture$working_path <- study$connection_details$server()
      assert_true(
        normalizePath(
          capture$working_path,
          mustWork = TRUE
        ) != normalizePath(db_path, mustWork = TRUE),
        paste0(
          follow_up_mode, " risk ", risk_window_start,
          ": callback must operate on a private DuckDB copy."
        )
      )
      direct <- fit_nsaid_outcome_models(study)
      ps_res <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = FALSE,
        seed = 42L
      )
      primary_ps <- ps_res$estimates[
        ps_res$estimates$model == "PS-stratified",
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
      assert_true(
        all(c("9007199254740995", "9007199254740997") %in%
          ps_res$stratum_assignments$person_id),
        paste0(
          follow_up_mode, " risk ", risk_window_start,
          ": stratum assignments must preserve 64-bit person IDs."
        )
      )
      tables_before <- nco_private_table_snapshot(
        study$connection_details
      )
      mode_label <- paste(
        "Mode", follow_up_mode, "risk", risk_window_start
      )
      borrowed_before <- nco_borrowed_cmd_snapshot(
        study$cohort_method_data,
        paste(mode_label, "before calibrations")
      )
      cal_ps <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_ps,
        method = "ps_stratified",
        stratum_assignments = ps_res$stratum_assignments
      )
      assert_true(
        identical(
          nco_private_table_snapshot(study$connection_details),
          tables_before
        ),
        paste0(
          mode_label,
          ": ps_stratified calibration leaked private tables."
        )
      )
      nco_assert_borrowed_cmd_unchanged(
        current = nco_borrowed_cmd_snapshot(
          study$cohort_method_data,
          paste(mode_label, "after ps_stratified")
        ),
        expected = borrowed_before,
        label = paste(mode_label, "after ps_stratified")
      )
      nco_assert_no_live_handles(
        cal_ps,
        paste(mode_label, "ps_stratified")
      )
      cal_dag <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_dag,
        method = "dag_adjusted"
      )
      assert_true(
        identical(
          nco_private_table_snapshot(study$connection_details),
          tables_before
        ),
        paste0(
          mode_label,
          ": dag_adjusted calibration leaked private tables."
        )
      )
      nco_assert_borrowed_cmd_unchanged(
        current = nco_borrowed_cmd_snapshot(
          study$cohort_method_data,
          paste(mode_label, "after dag_adjusted")
        ),
        expected = borrowed_before,
        label = paste(mode_label, "after dag_adjusted")
      )
      nco_assert_no_live_handles(
        cal_dag,
        paste(mode_label, "dag_adjusted")
      )
      nco_verify_rich_estimates(
        cal_ps = cal_ps,
        cal_dag = cal_dag,
        fixture = fixture,
        primary_ps = primary_ps,
        primary_dag = primary_dag,
        study = study,
        stratum_assignments = ps_res$stratum_assignments,
        label = paste0(
          "Mode ", follow_up_mode, " risk ", risk_window_start
        )
      )
      if (identical(as.integer(risk_window_start), 46L)) {
        probe <- fixture$nco_probes$day_1_45
        pre_index_ids <- fixture$nco_probes$pre_index_person_ids
        assert_true(
          identical(as.integer(probe$outcome_id), 1001L) &&
            length(probe$person_ids) == 2L &&
            identical(as.integer(probe$offsets), c(20L, 90L)),
          "Delayed-window fixture must define day 1-45 NCO probes."
        )
        occurrences_1001 <- fixture$nco_occurrences[
          fixture$nco_occurrences$outcome_id == 1001L,
          ,
          drop = FALSE
        ]
        probe_offsets_ok <- all(vapply(
          probe$person_ids,
          function(person_id) {
            setequal(
              occurrences_1001$offset[
                occurrences_1001$person_id == person_id
              ],
              probe$offsets
            )
          },
          logical(1)
        ))
        assert_true(
          probe_offsets_ok &&
            all(c(-30L, 0L) %in% occurrences_1001$offset[
              occurrences_1001$person_id %in% pre_index_ids
            ]),
          paste0(
            "Delayed-window fixture must place probe occurrences on ",
            "days 1-45 and day 90 and pre-index/index days."
          )
        )
        pop_ps <- nco_expected_population(
          fixture = fixture,
          canonical = study$canonical,
          outcome_id = 1001L,
          risk_start = 46L,
          method = "ps_stratified",
          stratum_assignments = ps_res$stratum_assignments,
          follow_up_mode = follow_up_mode
        )
        pop_dag <- nco_expected_population(
          fixture = fixture,
          canonical = study$canonical,
          outcome_id = 1001L,
          risk_start = 46L,
          method = "dag_adjusted",
          follow_up_mode = follow_up_mode
        )
        assert_true(
          !any(probe$person_ids %in% pop_ps$person_id) &&
            !any(probe$person_ids %in% pop_dag$person_id) &&
            all(pre_index_ids %in% pop_ps$person_id) &&
            all(pre_index_ids %in% pop_dag$person_id) &&
            all(
              pop_ps$status[pop_ps$person_id %in% pre_index_ids] == 0L
            ) &&
            all(
              pop_dag$status[pop_dag$person_id %in% pre_index_ids] == 0L
            ),
          paste0(
            "Delayed risk start must exclude day 1-45 NCO occurrences ",
            "while retaining pre-index/index-day occurrences."
          )
        )
        ps_row <- cal_ps$nco_estimates[
          cal_ps$nco_estimates$outcome_id == 1001L,
          ,
          drop = FALSE
        ]
        dag_row <- cal_dag$nco_estimates[
          cal_dag$nco_estimates$outcome_id == 1001L,
          ,
          drop = FALSE
        ]
        ps_baseline <- ps_res$stratum_assignments
        ps_baseline_arm <- as.integer(ps_baseline$treatment)
        canonical <- as.data.frame(study$canonical)
        canonical_risk_end <- as.integer(
          as.Date(canonical$available_follow_up_end_date) -
            as.Date(canonical$index_date)
        )
        dag_baseline <- canonical[
          canonical_risk_end >= 46L,
          ,
          drop = FALSE
        ]
        dag_baseline_arm <- as.integer(
          ifelse(dag_baseline$cohort_definition_id == 1L, 1, 0)
        )
        assert_true(
          all(c(probe$person_ids, pre_index_ids) %in%
            ps_baseline$person_id) &&
            all(c(probe$person_ids, pre_index_ids) %in%
              dag_baseline$person_id),
          paste0(
            "Delayed risk 46 must retain probe and pre-index subjects ",
            "in the baseline primary populations."
          )
        )
        ps_probe_arm <- ps_baseline_arm[
          match(probe$person_ids, ps_baseline$person_id)
        ]
        ps_pre_arm <- ps_baseline_arm[
          match(pre_index_ids, ps_baseline$person_id)
        ]
        dag_probe_arm <- dag_baseline_arm[
          match(probe$person_ids, dag_baseline$person_id)
        ]
        dag_pre_arm <- dag_baseline_arm[
          match(pre_index_ids, dag_baseline$person_id)
        ]
        probe_arms_balanced <- function(arms) {
          sum(arms == 1L) == 1L && sum(arms == 0L) == 1L
        }
        assert_true(
          probe_arms_balanced(ps_probe_arm) &&
            probe_arms_balanced(ps_pre_arm) &&
            probe_arms_balanced(dag_probe_arm) &&
            probe_arms_balanced(dag_pre_arm),
          paste0(
            "Delayed risk 46 probes must include one subject per arm."
          )
        )
        expected_ps_t <- sum(ps_baseline_arm == 1L) -
          sum(ps_probe_arm == 1L)
        expected_ps_c <- sum(ps_baseline_arm == 0L) -
          sum(ps_probe_arm == 0L)
        expected_dag_t <- sum(dag_baseline_arm == 1L) -
          sum(dag_probe_arm == 1L)
        expected_dag_c <- sum(dag_baseline_arm == 0L) -
          sum(dag_probe_arm == 0L)
        ps_probe_events_t <- sum(ps_probe_arm == 1L)
        ps_probe_events_c <- sum(ps_probe_arm == 0L)
        dag_probe_events_t <- sum(dag_probe_arm == 1L)
        dag_probe_events_c <- sum(dag_probe_arm == 0L)
        ps_expected_events_t <- sum(
          pop_ps$status == 1L & pop_ps$treatment == 1L
        )
        ps_expected_events_c <- sum(
          pop_ps$status == 1L & pop_ps$treatment == 0L
        )
        dag_expected_events_t <- sum(
          pop_dag$status == 1L & pop_dag$treatment == 1L
        )
        dag_expected_events_c <- sum(
          pop_dag$status == 1L & pop_dag$treatment == 0L
        )
        assert_true(
          all(canonical_risk_end[
            match(probe$person_ids, canonical$person_id)
          ] >= 90L),
          paste0(
            "Delayed risk 46 day-90 probe occurrences must lie ",
            "inside available follow-up."
          )
        )
        assert_true(
          ps_row$celecoxib_n[[1L]] == expected_ps_t &&
            ps_row$comparator_n[[1L]] == expected_ps_c &&
            dag_row$celecoxib_n[[1L]] == expected_dag_t &&
            dag_row$comparator_n[[1L]] == expected_dag_c,
          paste0(
            "Delayed risk start must report risk-set counts excluding ",
            "the day 1-45 probes."
          )
        )
        assert_true(
          ps_row$celecoxib_n[[1L]] !=
            expected_ps_t - sum(ps_pre_arm == 1L) &&
            ps_row$comparator_n[[1L]] !=
              expected_ps_c - sum(ps_pre_arm == 0L) &&
            dag_row$celecoxib_n[[1L]] !=
              expected_dag_t - sum(dag_pre_arm == 1L) &&
            dag_row$comparator_n[[1L]] !=
              expected_dag_c - sum(dag_pre_arm == 0L),
          paste0(
            "Delayed risk start must retain pre-index/index-day ",
            "probe subjects in risk-set counts."
          )
        )
        assert_true(
          ps_row$celecoxib_events[[1L]] == ps_expected_events_t &&
            ps_row$comparator_events[[1L]] == ps_expected_events_c &&
            dag_row$celecoxib_events[[1L]] == dag_expected_events_t &&
            dag_row$comparator_events[[1L]] == dag_expected_events_c,
          paste0(
            "Delayed risk start must report event counts after excluding ",
            "day 1-45 probe subjects."
          )
        )
        assert_true(
          ps_row$celecoxib_events[[1L]] !=
            ps_expected_events_t + ps_probe_events_t &&
            ps_row$comparator_events[[1L]] !=
              ps_expected_events_c + ps_probe_events_c &&
            dag_row$celecoxib_events[[1L]] !=
              dag_expected_events_t + dag_probe_events_t &&
            dag_row$comparator_events[[1L]] !=
              dag_expected_events_c + dag_probe_events_c,
          paste0(
            "Delayed risk start event counts must exclude the day 90 ",
            "occurrences of excluded day 1-45 probe subjects."
          )
        )
        expect_mode_clean_error <- function(
            expression, pattern, message, mentions = character(0)) {
          observed <- expect_error_matching(
            expression = expression,
            pattern = pattern,
            message = message,
            mentions = mentions
          )
          assert_true(
            identical(
              nco_private_table_snapshot(study$connection_details),
              tables_before
            ),
            paste0(message, ": private tables must remain unchanged.")
          )
          nco_assert_borrowed_cmd_unchanged(
            current = nco_borrowed_cmd_snapshot(
              study$cohort_method_data,
              message
            ),
            expected = borrowed_before,
            label = message
          )
          observed
        }
        bad_mode_treatment <- ps_res$stratum_assignments
        bad_mode_treatment$treatment[[1L]] <-
          1L - bad_mode_treatment$treatment[[1L]]
        expect_mode_clean_error(
          run_nsaid_negative_control_calibration(
            study,
            primary_estimate = primary_ps,
            method = "ps_stratified",
            stratum_assignments = bad_mode_treatment
          ),
          pattern = "treatment|mismatch|parity|stratum|canonical|conflict",
          message = paste0(
            "Risk 46 calibration must reject corrupted stratum treatment."
          )
        )
        bad_mode_date <- ps_res$stratum_assignments
        bad_mode_date$cohort_start_date[[1L]] <- as.Date(
          bad_mode_date$cohort_start_date[[1L]] + 1L
        )
        expect_mode_clean_error(
          run_nsaid_negative_control_calibration(
            study,
            primary_estimate = primary_ps,
            method = "ps_stratified",
            stratum_assignments = bad_mode_date
          ),
          pattern = paste(
            "cohort_start_date|cohortStartDate|date|mismatch|parity",
            "stratum|canonical"
          ),
          message = paste0(
            "Risk 46 calibration must reject corrupted stratum index date."
          )
        )
        dropped_mode_big <- ps_res$stratum_assignments[
          ps_res$stratum_assignments$person_id != "9007199254740995",
          ,
          drop = FALSE
        ]
        dropped_mode_error <- expect_mode_clean_error(
          run_nsaid_negative_control_calibration(
            study,
            primary_estimate = primary_ps,
            method = "ps_stratified",
            stratum_assignments = dropped_mode_big
          ),
          pattern = paste(
            "person|subject|parity|missing|unexpected|stratum|align|count"
          ),
          message = paste0(
            "Risk 46 calibration must reject a dropped big person_id."
          )
        )
        assert_true(
          grepl("9007199254740995", dropped_mode_error, fixed = TRUE),
          paste0(
            "Risk 46 dropped-person error must name the missing key: ",
            dropped_mode_error
          )
        )
        corrupted_mode_legacy <- ps_res$stratified_population
        corrupted_mode_legacy$rowId[[1L]] <- max(
          corrupted_mode_legacy$rowId
        ) + 1000000
        expect_mode_clean_error(
          run_nsaid_negative_control_calibration(
            study,
            primary_estimate = primary_ps,
            method = "ps_stratified",
            stratified_population = corrupted_mode_legacy
          ),
          pattern = paste(
            "rowId|row_id|parity|missing|unexpected|retained|population"
          ),
          message = paste0(
            "Risk 46 calibration must reject corrupted legacy lookup rowId."
          )
        )
      }
      nco_assert_borrowed_cmd_unchanged(
        current = nco_borrowed_cmd_snapshot(
          study$cohort_method_data,
          paste(mode_label, "after callback")
        ),
        expected = borrowed_before,
        label = paste(mode_label, "after callback")
      )
      capture$ps_status <- cal_ps$calibrated$status[[1L]]
      capture$dag_status <- cal_dag$calibrated$status[[1L]]
      capture$ps_mode <- cal_ps$calibrated$follow_up_mode[[1L]]
      capture$dag_mode <- cal_dag$calibrated$follow_up_mode[[1L]]
      capture$ps_risk <- cal_ps$calibrated$risk_window_start[[1L]]
      capture$dag_risk <- cal_dag$calibrated$risk_window_start[[1L]]
      invisible(NULL)
    }
  )
  capture
}

run_nsaid_negative_control_checks <- function() {
  required_packages <- c(
    "EmpiricalCalibration", "CohortMethod", "FeatureExtraction",
    "Cyclops", "Andromeda", "DatabaseConnector", "DBI", "duckdb", "dplyr",
    "survival", "fs", "openssl"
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
        paste(missing_packages, collapse = ", "), "."
      ),
      call. = FALSE
    )
  }
  scratch_root <- tempfile("nsaid-negative-controls-")
  dir.create(scratch_root, mode = "0700")
  Sys.chmod(scratch_root, mode = "0700")
  on.exit(
    unlink(scratch_root, recursive = TRUE, force = TRUE),
    add = TRUE
  )
  old_options <- options(errorReportFileLocation = tempdir())
  on.exit(options(old_options), add = TRUE)

  graph <- build_review_causal_graph()
  proxy_settings <- create_nsaid_proxy_covariate_settings()
  nco_check_dag_main_effect_validation()
  scratch_dirs_before <- list_dag_scratch_dirs()

  rich_db_path <- file.path(scratch_root, "nco-rich.duckdb")
  rich_fixture <- build_nco_fixture_db(
    db_path = rich_db_path,
    scenario = "rich"
  )
  assert_source_mode_read_only(rich_db_path, "Rich NCO fixture")
  assert_true(
    nrow(rich_fixture$nco_concepts) == 10L &&
      identical(
        rich_fixture$nco_concepts$outcome_id,
        as.integer(1001:1010)
      ) &&
      all(
        rich_fixture$nco_concepts$concept_id ==
          as.integer(8100001:8100010)
      ) &&
      all(c("9007199254740995", "9007199254740997") %in%
        rich_fixture$eligible$person_id),
    "Rich NCO fixture must expose ten ordered controls and 64-bit IDs."
  )
  rich_hash_before <- source_md5(rich_db_path)
  rich_snapshot_before <- read_source_snapshot(rich_db_path)
  assert_pristine_source_snapshot(
    rich_snapshot_before,
    "Rich NCO fixture"
  )

  nco_check_discovery_validation(
    scratch_root = scratch_root,
    rich_db_path = rich_db_path,
    rich_fixture = rich_fixture
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_hash_before,
    rich_snapshot_before,
    "Rich NCO fixture after discovery checks"
  )
  nco_verify_direct_staging(
    rich_fixture = rich_fixture,
    rich_db_path = rich_db_path,
    scratch_root = scratch_root
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_hash_before,
    rich_snapshot_before,
    "Rich NCO fixture after direct staging checks"
  )

  main_capture <- new.env(parent = emptyenv())
  with_nsaid_study_population(
    graph = graph,
    db_path = rich_db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      main_capture$working_path <- study$connection_details$server()
      assert_true(
        normalizePath(
          main_capture$working_path,
          mustWork = TRUE
        ) != normalizePath(rich_db_path, mustWork = TRUE),
        "Main NCO callback must operate on a private DuckDB copy."
      )
      main_capture$handle_valid_during <- isTRUE(
        Andromeda::isValidAndromeda(study$cohort_method_data)
      )
      direct <- fit_nsaid_outcome_models(study)
      assert_true(
        is.data.frame(direct$estimates) &&
          all(is.finite(direct$estimates$log_hr)),
        "Stage 4 fit must succeed before Stage 6 in the main callback."
      )
      ps_res <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = FALSE,
        seed = 42L
      )
      assert_true(
        all(c("9007199254740995", "9007199254740997") %in%
          ps_res$stratum_assignments$person_id),
        "Stage 5 handoff must preserve both 64-bit person IDs."
      )
      primary_ps <- ps_res$estimates[
        ps_res$estimates$model == "PS-stratified",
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
      borrowed_cmd_before <- nco_borrowed_cmd_snapshot(
        study$cohort_method_data,
        "Main callback before calibrations"
      )
      nco_create_sentinel_table(study$connection_details)
      tables_before <- nco_private_table_snapshot(
        study$connection_details
      )
      assert_true(
        "results.dag_nco_outcomes" %in% tables_before &&
          as.numeric(nco_private_scalar(
            study$connection_details,
            "SELECT sentinel FROM results.dag_nco_outcomes LIMIT 1"
          )) == 42,
        "Main callback must pre-create an unrelated sentinel NCO table."
      )
      check_clean_after_call <- function(label) {
        snapshot <- nco_private_table_snapshot(
          study$connection_details
        )
        assert_true(
          identical(snapshot, tables_before),
          paste0(
            label,
            ": calibration must leave the private table set unchanged."
          )
        )
        nco_assert_no_ephemeral_tables(snapshot, label)
        assert_true(
          as.numeric(nco_private_scalar(
            study$connection_details,
            "SELECT sentinel FROM results.dag_nco_outcomes LIMIT 1"
          )) == 42,
          paste0(label, ": unrelated sentinel table must remain untouched.")
        )
        nco_assert_borrowed_cmd_unchanged(
          current = nco_borrowed_cmd_snapshot(
            study$cohort_method_data,
            label
          ),
          expected = borrowed_cmd_before,
          label = label
        )
      }
      expect_clean_error <- function(
          expression, pattern, message, mentions = character(0)) {
        observed <- expect_error_matching(
          expression = expression,
          pattern = pattern,
          message = message,
          mentions = mentions
        )
        check_clean_after_call(message)
        observed
      }
      cal_ps <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_ps,
        method = "ps_stratified",
        stratum_assignments = ps_res$stratum_assignments
      )
      check_clean_after_call("Main ps_stratified calibration")
      nco_assert_no_live_handles(cal_ps, "Main ps_stratified calibration")
      cal_dag <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_dag,
        method = "dag_adjusted"
      )
      check_clean_after_call("Main dag_adjusted calibration")
      nco_assert_no_live_handles(cal_dag, "Main dag_adjusted calibration")
      nco_verify_rich_estimates(
        cal_ps = cal_ps,
        cal_dag = cal_dag,
        fixture = rich_fixture,
        primary_ps = primary_ps,
        primary_dag = primary_dag,
        study = study,
        stratum_assignments = ps_res$stratum_assignments,
        label = "Main rich on_treatment risk 1"
      )

      repeat_probe <- rich_fixture$nco_probes$repeat_distinct
      same_day_probe <- rich_fixture$nco_probes$same_day_duplicate
      pop_1002 <- nco_expected_population(
        fixture = rich_fixture,
        canonical = study$canonical,
        outcome_id = 1002L,
        risk_start = 1L,
        method = "dag_adjusted",
        follow_up_mode = study$follow_up_mode
      )
      repeat_row <- pop_1002[
        pop_1002$person_id == repeat_probe$person_id,
        ,
        drop = FALSE
      ]
      same_day_row <- pop_1002[
        pop_1002$person_id == same_day_probe$person_id,
        ,
        drop = FALSE
      ]
      assert_true(
        nrow(repeat_row) == 1L &&
          repeat_row$outcomeCount[[1L]] == 2L &&
          repeat_row$status[[1L]] == 1L &&
          repeat_row$survivalTime[[1L]] ==
            as.numeric(min(repeat_probe$offsets)) &&
          nrow(same_day_row) == 1L &&
          same_day_row$outcomeCount[[1L]] == 1L &&
          same_day_row$status[[1L]] == 1L &&
          same_day_row$survivalTime[[1L]] ==
            as.numeric(same_day_probe$offset),
        paste0(
          "Repeat distinct-date occurrences must yield first-event ",
          "binary status while same-day duplicates collapse to one date."
        )
      )
      pre_index_ids <- rich_fixture$nco_probes$pre_index_person_ids
      pop_1001 <- nco_expected_population(
        fixture = rich_fixture,
        canonical = study$canonical,
        outcome_id = 1001L,
        risk_start = 1L,
        method = "dag_adjusted",
        follow_up_mode = study$follow_up_mode
      )
      assert_true(
        all(pop_1001$status[pop_1001$person_id %in% pre_index_ids] == 0L) &&
          all(
            pop_1001$outcomeCount[
              pop_1001$person_id %in% pre_index_ids
            ] == 0L
          ) &&
          all(c("9007199254740995", "9007199254740997") %in%
            pop_1001$person_id),
        paste0(
          "Pre-index/index-day NCO occurrences must not be events and ",
          "64-bit subjects must remain aligned."
        )
      )

      permuted_assignments <- ps_res$stratum_assignments
      permuted_assignments$row_id <- rev(
        as.numeric(permuted_assignments$row_id)
      ) + 50000
      cal_ps_permuted <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_ps,
        method = "ps_stratified",
        stratum_assignments = permuted_assignments
      )
      check_clean_after_call("Permuted row_id calibration")
      nco_assert_identical_core(
        cal_ps_permuted,
        cal_ps,
        "Permuted row_id calibration"
      )
      assert_true(
        cal_ps_permuted$calibration_diagnostics$stratum_input_source ==
          "stratum_assignments",
        "Permuted row_id calibration must still use stratum_assignments."
      )
      nco_assert_no_live_handles(
        cal_ps_permuted,
        "Permuted row_id calibration"
      )
      cal_ps_legacy <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_ps,
        method = "ps_stratified",
        stratified_population = ps_res$stratified_population
      )
      check_clean_after_call("Legacy stratified_population calibration")
      nco_assert_identical_core(
        cal_ps_legacy,
        cal_ps,
        "Legacy stratified_population calibration"
      )
      assert_true(
        cal_ps_legacy$calibration_diagnostics$stratum_input_source ==
          "stratified_population",
        "Legacy calibration must record stratified_population input."
      )
      nco_assert_no_live_handles(
        cal_ps_legacy,
        "Legacy stratified_population calibration"
      )
      cal_ps_both <- run_nsaid_negative_control_calibration(
        study,
        primary_estimate = primary_ps,
        method = "ps_stratified",
        stratum_assignments = ps_res$stratum_assignments,
        stratified_population = ps_res$stratified_population
      )
      check_clean_after_call("Dual-input calibration")
      nco_assert_identical_core(
        cal_ps_both,
        cal_ps,
        "Dual-input calibration"
      )
      assert_true(
        cal_ps_both$calibration_diagnostics$stratum_input_source ==
          "both_verified",
        "Dual-input calibration must record both_verified source."
      )
      nco_assert_no_live_handles(cal_ps_both, "Dual-input calibration")

      corrupted_population <- ps_res$stratified_population
      corrupted_population$stratumId[[1L]] <- max(
        corrupted_population$stratumId
      ) + 1L
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = primary_ps,
          method = "ps_stratified",
          stratum_assignments = ps_res$stratum_assignments,
          stratified_population = corrupted_population
        ),
        pattern = "stratum|conflict|mismatch|agree|parity|differ",
        message = "Dual-input calibration must reject corrupted stratum_id."
      )

      bad_treatment <- ps_res$stratum_assignments
      bad_treatment$treatment[[1L]] <- 1L - bad_treatment$treatment[[1L]]
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = primary_ps,
          method = "ps_stratified",
          stratum_assignments = bad_treatment
        ),
        pattern = "treatment|mismatch|parity|stratum|canonical|conflict",
        message = "Calibration must reject corrupted stratum treatment."
      )
      bad_date <- ps_res$stratum_assignments
      bad_date$cohort_start_date[[1L]] <- as.Date(
        bad_date$cohort_start_date[[1L]] + 1L
      )
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = primary_ps,
          method = "ps_stratified",
          stratum_assignments = bad_date
        ),
        pattern = paste(
          "cohort_start_date|cohortStartDate|date|mismatch|parity",
          "stratum|canonical"
        ),
        message = "Calibration must reject corrupted stratum index date."
      )
      dropped_big <- ps_res$stratum_assignments[
        ps_res$stratum_assignments$person_id != "9007199254740995",
        ,
        drop = FALSE
      ]
      dropped_error <- expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = primary_ps,
          method = "ps_stratified",
          stratum_assignments = dropped_big
        ),
        pattern = paste(
          "person|subject|parity|missing|unexpected|stratum|align|count",
          "180|179"
        ),
        message = "Calibration must reject a dropped big person_id."
      )
      assert_true(
        grepl("9007199254740995", dropped_error, fixed = TRUE) ||
          grepl("179|180", dropped_error),
        paste0(
          "Dropped big person_id error must identify the parity failure: ",
          dropped_error
        )
      )
      substituted_big <- ps_res$stratum_assignments
      substitute_index <- match(
        "9007199254740995",
        substituted_big$person_id
      )
      substituted_big$person_id[[substitute_index]] <-
        "9007199254740996"
      substituted_error <- expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = primary_ps,
          method = "ps_stratified",
          stratum_assignments = substituted_big
        ),
        pattern = paste(
          "person|subject|parity|missing|unexpected|stratum|align|count",
          "unknown|9007199254740996"
        ),
        message = "Calibration must reject a substituted big person_id."
      )
      assert_true(
        grepl("9007199254740996", substituted_error, fixed = TRUE) ||
          grepl(
            "missing|unexpected|parity|align",
            substituted_error,
            ignore.case = TRUE
          ),
        paste0(
          "Substituted big person_id error must identify the mismatch: ",
          substituted_error
        )
      )

      bad_mode <- primary_ps
      bad_mode$follow_up_mode <- "itt_365"
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = bad_mode,
          method = "ps_stratified",
          stratum_assignments = ps_res$stratum_assignments
        ),
        pattern = "follow_up_mode|follow-up mode|mode|mismatch|match",
        message = "Calibration must reject mismatched primary follow_up_mode."
      )
      bad_risk <- primary_ps
      bad_risk$risk_window_start <- 46L
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = bad_risk,
          method = "ps_stratified",
          stratum_assignments = ps_res$stratum_assignments
        ),
        pattern = "risk_window_start|risk window|risk|mismatch|match",
        message = paste(
          "Calibration must reject mismatched primary",
          "risk_window_start."
        )
      )
      bad_status <- primary_ps
      bad_status$status <- "UNESTIMABLE"
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = bad_status,
          method = "ps_stratified",
          stratum_assignments = ps_res$stratum_assignments
        ),
        pattern = "status|OK|UNESTIMABLE",
        message = "Calibration must reject unestimable primary estimate."
      )
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          study,
          primary_estimate = primary_dag,
          method = "dag_adjusted",
          stratum_assignments = ps_res$stratum_assignments
        ),
        pattern = paste(
          "stratum|dag_adjusted|ps_stratified|method|non-NULL|must not",
          "not.*NULL|unexpected"
        ),
        message = "dag_adjusted must reject non-NULL stratum_assignments."
      )
      bad_dag_treatment_study <- study
      bad_dag_treatment_population <- study$population
      bad_dag_treatment_population$treatment[[1L]] <-
        1L - bad_dag_treatment_population$treatment[[1L]]
      bad_dag_treatment_study$population <- bad_dag_treatment_population
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          bad_dag_treatment_study,
          primary_estimate = primary_dag,
          method = "dag_adjusted"
        ),
        pattern = paste(
          "treatment|parity|population|canonical|mismatch|cohorts"
        ),
        message = paste(
          "dag_adjusted must reject corrupted study$population treatment."
        ),
        mentions = c("treatment")
      )
      bad_dag_date_study <- study
      bad_dag_date_population <- study$population
      bad_dag_date_population$cohortStartDate[[1L]] <- as.Date(
        bad_dag_date_population$cohortStartDate[[1L]] + 1L
      )
      bad_dag_date_study$population <- bad_dag_date_population
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          bad_dag_date_study,
          primary_estimate = primary_dag,
          method = "dag_adjusted"
        ),
        pattern = paste(
          "cohortStartDate|index_date|date|parity|population|mismatch"
        ),
        message = paste(
          "dag_adjusted must reject corrupted study$population index date."
        ),
        mentions = c("cohortStartDate")
      )
      bad_dag_row_study <- study
      bad_dag_row_population <- study$population
      unknown_population_row <- max(
        bad_dag_row_population$rowId
      ) + 1000000
      bad_dag_row_population$rowId[[1L]] <- unknown_population_row
      bad_dag_row_study$population <- bad_dag_row_population
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          bad_dag_row_study,
          primary_estimate = primary_dag,
          method = "dag_adjusted"
        ),
        pattern = paste(
          "rowId|row_id|absent|not present|unknown|population|parity|cohort"
        ),
        message = paste(
          "dag_adjusted must reject an unknown study$population rowId."
        ),
        mentions = c("rowId")
      )
      bad_dag_duplicate_study <- study
      bad_dag_duplicate_population <- study$population
      bad_dag_duplicate_population$rowId[[2L]] <-
        bad_dag_duplicate_population$rowId[[1L]]
      bad_dag_duplicate_study$population <- bad_dag_duplicate_population
      expect_clean_error(
        run_nsaid_negative_control_calibration(
          bad_dag_duplicate_study,
          primary_estimate = primary_dag,
          method = "dag_adjusted"
        ),
        pattern = "duplicate|rowId|row_id",
        message = paste(
          "dag_adjusted must reject duplicate study$population rowId values."
        ),
        mentions = c("duplicate", "rowId")
      )
      main_capture$extraction_failure <- nco_run_staged_extraction_failure(
        study = study,
        primary_estimate = primary_dag,
        exposure_table = "cohort_on_treatment",
        expected_staged_rows = nrow(rich_fixture$nco_occurrences),
        label = "Main staged extraction failure"
      )
      main_capture$cal_ps_status <- cal_ps$calibrated$status[[1L]]
      main_capture$cal_dag_status <- cal_dag$calibrated$status[[1L]]
      invisible(NULL)
    }
  )
  assert_true(
    identical(main_capture$cal_ps_status, "OK") &&
      identical(main_capture$cal_dag_status, "OK") &&
      isTRUE(main_capture$handle_valid_during),
    "Main rich callback must complete both calibrations with status OK."
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_hash_before,
    rich_snapshot_before,
    "Rich NCO fixture after main callback"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    paste(
      "No dag-baseline-covariates-* scratch directories may leak",
      "after main callback."
    )
  )

  mode_46 <- nco_run_mode_callback(
    graph = graph,
    db_path = rich_db_path,
    fixture = rich_fixture,
    proxy_settings = proxy_settings,
    follow_up_mode = "on_treatment",
    risk_window_start = 46L
  )
  assert_true(
    identical(mode_46$ps_status, "OK") &&
      identical(mode_46$dag_status, "OK") &&
      identical(mode_46$ps_mode, "on_treatment") &&
      identical(mode_46$dag_mode, "on_treatment") &&
      mode_46$ps_risk == 46L &&
      mode_46$dag_risk == 46L,
    "Delayed risk-window calibration must succeed for both methods."
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_hash_before,
    rich_snapshot_before,
    "Rich NCO fixture after risk_window_start = 46 checks"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    paste(
      "No dag-baseline-covariates-* scratch directories may leak",
      "after risk 46 checks."
    )
  )

  mode_itt <- nco_run_mode_callback(
    graph = graph,
    db_path = rich_db_path,
    fixture = rich_fixture,
    proxy_settings = proxy_settings,
    follow_up_mode = "itt_365",
    risk_window_start = 1L
  )
  assert_true(
    identical(mode_itt$ps_status, "OK") &&
      identical(mode_itt$dag_status, "OK") &&
      identical(mode_itt$ps_mode, "itt_365") &&
      identical(mode_itt$dag_mode, "itt_365") &&
      mode_itt$ps_risk == 1L &&
      mode_itt$dag_risk == 1L,
    "ITT-365 calibration must succeed for both methods."
  )
  assert_source_db_unchanged(
    rich_db_path,
    rich_hash_before,
    rich_snapshot_before,
    "Rich NCO fixture after itt_365 checks"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    paste(
      "No dag-baseline-covariates-* scratch directories may leak",
      "after itt checks."
    )
  )

  scenarios <- c(
    "insufficient_case_a",
    "three_estimable",
    "five_estimable",
    "zero_controls"
  )
  for (scenario in scenarios) {
    scenario_db_path <- file.path(
      scratch_root,
      paste0(scenario, ".duckdb")
    )
    scenario_fixture <- build_nco_fixture_db(
      db_path = scenario_db_path,
      scenario = scenario
    )
    assert_source_mode_read_only(
      scenario_db_path,
      paste("NCO scenario", scenario)
    )
    scenario_hash <- source_md5(scenario_db_path)
    scenario_snapshot <- read_source_snapshot(scenario_db_path)
    assert_pristine_source_snapshot(
      scenario_snapshot,
      paste("NCO scenario", scenario)
    )
    with_nsaid_study_population(
      graph = graph,
      db_path = scenario_db_path,
      follow_up_mode = "on_treatment",
      risk_window_start = 1L,
      run = function(study) {
        tables_before <- nco_private_table_snapshot(
          study$connection_details
        )
        direct <- fit_nsaid_outcome_models(study)
        primary <- direct$estimates[
          direct$estimates$model == "Adjusted",
          ,
          drop = FALSE
        ]
        rownames(primary) <- NULL
        borrowed_before <- nco_borrowed_cmd_snapshot(
          study$cohort_method_data,
          paste("NCO scenario", scenario, "before calibration")
        )
        if (identical(scenario, "three_estimable")) {
          harmless_run <- nco_with_fit_outcome_warning(
            warning_text = paste(
              "Low disk space in '/tmp/RtmpNCO'. Only 3.0 GB left.",
              "Use options(warnDiskSpaceThreshold = <n>) to set the",
              "number of bytes for this warning to trigger."
            ),
            expression = suppressWarnings(
              run_nsaid_negative_control_calibration(
                study,
                primary_estimate = primary,
                method = "dag_adjusted",
                min_estimable = 5L
              )
            ),
            warn_every = TRUE
          )
          result <- harmless_run$value
          assert_true(
            harmless_run$probe$calls > 0L &&
              harmless_run$probe$warned == harmless_run$probe$calls,
            paste(
              "three_estimable must inject the harmless warning",
              "during every successful control fit."
            )
          )
        } else if (identical(scenario, "insufficient_case_a")) {
          expected_1007 <- nco_expected_population(
            fixture = scenario_fixture,
            canonical = study$canonical,
            outcome_id = 1007L,
            risk_start = study$risk_window_start,
            method = "dag_adjusted",
            follow_up_mode = study$follow_up_mode
          )
          convergence_run <- nco_with_fit_outcome_warning(
            warning_text = paste(
              "Injected convergence warning: Loglik converged before",
              "variable 1; coefficient may be infinite."
            ),
            expression = suppressWarnings(
              run_nsaid_negative_control_calibration(
                study,
                primary_estimate = primary,
                method = "dag_adjusted",
                min_estimable = 5L
              )
            ),
            warn_every = FALSE,
            survival_sum = sum(as.numeric(expected_1007$survivalTime))
          )
          result <- convergence_run$value
          assert_true(
            convergence_run$probe$warned == 1L,
            paste(
              "insufficient_case_a must inject exactly one convergence",
              "warning during the separated control fit."
            )
          )
          convergence_row <- result$nco_estimates[
            result$nco_estimates$outcome_id == 1007L,
            ,
            drop = FALSE
          ]
          assert_true(
            nrow(convergence_row) == 1L &&
              identical(convergence_row$status[[1L]], "SKIPPED") &&
              identical(
                convergence_row$skip_reason[[1L]],
                "unidentifiable_or_separated"
              ) &&
              grepl(
                "Injected convergence warning",
                convergence_row$skip_detail[[1L]],
                fixed = TRUE
              ),
            paste(
              "Injected convergence warning must still produce an",
              "audited unidentifiable_or_separated skip."
            )
          )
        } else {
          result <- run_nsaid_negative_control_calibration(
            study,
            primary_estimate = primary,
            method = "dag_adjusted",
            min_estimable = 5L
          )
        }
        tables_after <- nco_private_table_snapshot(
          study$connection_details
        )
        assert_true(
          identical(tables_after, tables_before),
          paste(
            "NCO scenario", scenario,
            "must leave no ephemeral staging tables."
          )
        )
        nco_assert_no_ephemeral_tables(
          tables_after,
          paste("NCO scenario", scenario)
        )
        nco_assert_no_live_handles(
          result,
          paste("NCO scenario", scenario)
        )
        nco_assert_borrowed_cmd_unchanged(
          current = nco_borrowed_cmd_snapshot(
            study$cohort_method_data,
            paste("NCO scenario", scenario, "after calibration")
          ),
          expected = borrowed_before,
          label = paste("NCO scenario", scenario)
        )
        if (identical(scenario, "insufficient_case_a")) {
          nco_verify_insufficient_case_a(
            result = result,
            fixture = scenario_fixture,
            study = study,
            primary = primary,
            label = "Insufficient case A"
          )
        } else if (identical(scenario, "three_estimable")) {
          nco_verify_insufficient_three(
            result = result,
            fixture = scenario_fixture,
            study = study,
            primary = primary,
            label = "Insufficient three estimable"
          )
        } else if (identical(scenario, "five_estimable")) {
          nco_verify_five_estimable(
            result = result,
            fixture = scenario_fixture,
            study = study,
            primary = primary,
            label = "Threshold five estimable"
          )
        } else {
          nco_verify_insufficient_zero(
            result = result,
            primary = primary,
            follow_up_mode = study$follow_up_mode,
            risk_window_start = study$risk_window_start,
            label = "Insufficient zero controls"
          )
        }
        invisible(NULL)
      }
    )
    assert_source_db_unchanged(
      scenario_db_path,
      scenario_hash,
      scenario_snapshot,
      paste("NCO scenario", scenario)
    )
    assert_true(
      identical(list_dag_scratch_dirs(), scratch_dirs_before),
      paste(
        "No dag-baseline-covariates-* scratch directories may leak after",
        scenario, "checks."
      )
    )
  }

  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak."
  )
  assert_true(
    length(list.files(scratch_root, pattern = "\\.wal$")) == 0L,
    "No WAL files may remain in the test scratch directory."
  )
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_nsaid_negative_control_checks()
  cat("NSAID negative control checks passed.\n")
}
