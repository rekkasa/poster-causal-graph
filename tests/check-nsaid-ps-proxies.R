#!/usr/bin/env Rscript
#
# Acceptance checks for the Stage 5 NSAID propensity-score proxy workflow.
# Run from the restored project root with:
#   Rscript tests/check-nsaid-ps-proxies.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")
source("R/nsaid_outcome_models.R")
source("R/nsaid_ps_proxies.R")

fixture_env <- new.env(parent = globalenv())
sys.source("tests/check-nsaid-study-population.R", envir = fixture_env)
create_fixture_db <- fixture_env$create_fixture_db
fixture_derived <- fixture_env$fixture_derived
read_source_snapshot <- fixture_env$read_source_snapshot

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

list_dag_scratch_dirs <- function() {
  sort(list.files(
    tempdir(),
    pattern = "^dag-baseline-covariates-",
    full.names = TRUE
  ))
}

assert_source_mode_read_only <- function(db_path, label) {
  info <- file.info(db_path)
  mode_bits <- suppressWarnings(as.integer(info$mode))
  assert_true(
    nrow(info) == 1L &&
      !is.na(info$mode[[1L]]) &&
      !is.na(mode_bits[[1L]]) &&
      bitwAnd(mode_bits[[1L]], 511L) ==
        as.integer(strtoi("0444", base = 8L)),
    sprintf(
      "%s source fixture database must have read-only mode 0444; observed %s.",
      label,
      if (length(info$mode) == 0L || is.na(info$mode[[1L]])) {
        "<missing>"
      } else {
        as.character(info$mode[[1L]])
      }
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
      if (is.list(attribute) && contains_live_handle(attribute)) return(TRUE)
    }
  }
  FALSE
}

ps_proxy_condition_ids <- c(
  4027663L, 192671L, 320128L, 317576L, 313217L, 46271022L,
  443392L, 255573L, 316139L, 321052L, 201826L, 432867L, 443454L
)

ps_proxy_condition_names <- c(
  "Peptic ulcer", "GI hemorrhage", "Hypertension",
  "Coronary artery disease", "Atrial fibrillation",
  "Chronic kidney disease", "Malignant neoplasm", "COPD",
  "Heart failure", "Peripheral vascular disease", "Type 2 diabetes",
  "Hyperlipidemia", "Cerebral infarction"
)

ps_proxy_lab_specs <- data.frame(
  concept_id = c(3024561L, 3000963L, 1619025L, 3004249L, 3038553L),
  concept_name = c(
    "Albumin", "Hemoglobin", "Estimated GFR",
    "Systolic blood pressure", "Body mass index"
  ),
  unit_concept_id = c(8713L, 8713L, 720870L, 8876L, 9531L),
  unit_name = c("g/dL", "g/dL", "mL/min/1.73m2", "mmHg", "kg/m2"),
  stringsAsFactors = FALSE
)

ps_smoking_value_ids <- c(45879404L, 45881517L, 45883458L)
ps_smoking_value_names <- c(
  "Never smoker", "Current smoker", "Former smoker"
)
ps_nsaid_ingredient_ids <- c(1118084L, 1124300L, 1115008L, 1177480L)
ps_nsaid_descendant_ids <- c(
  19029025L, 40162359L, 19019273L, 19019072L
)
ps_custom_nsaid_descendant_id <- 19999991L
ps_non_nsaid_drug_ids <- c(1112807L, 1503297L, 923645L, 1310149L)
ps_non_nsaid_drug_names <- c(
  "Aspirin", "Metformin", "Omeprazole", "Warfarin"
)
ps_visit_concept_ids <- c(9201L, 9202L, 9203L)
ps_visit_concept_names <- c(
  "Inpatient visit", "Outpatient visit", "Emergency visit"
)

ps_fixture_det_u <- function(k, a, b = 0L) {
  value <- sin(
    as.numeric(k) * 12.9898 +
      as.numeric(a) * 78.233 +
      as.numeric(b) * 37.719
  ) * 43758.5453
  value <- value - floor(value)
  min(max(value, 1e-12), 1 - 1e-12)
}

ps_proxy_concept_table <- function() {
  frame <- function(ids, names, domain, vocabulary, concept_class) {
    data.frame(
      concept_id = as.integer(ids),
      concept_name = as.character(names),
      domain_id = as.character(domain),
      vocabulary_id = as.character(vocabulary),
      concept_class_id = as.character(concept_class),
      standard_concept = "S",
      concept_code = as.character(ids),
      valid_start_date = as.Date("1970-01-01"),
      valid_end_date = as.Date("2099-12-31"),
      invalid_reason = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  unit_specs <- ps_proxy_lab_specs[
    !duplicated(ps_proxy_lab_specs$unit_concept_id),
    ,
    drop = FALSE
  ]
  concepts <- rbind(
    frame(
      c(8507L, 8532L), c("Male", "Female"),
      "Gender", "Gender", "Gender"
    ),
    frame(
      ps_proxy_condition_ids, ps_proxy_condition_names,
      "Condition", "SNOMED", "Clinical Finding"
    ),
    frame(
      c(
        ps_nsaid_ingredient_ids, ps_nsaid_descendant_ids,
        ps_custom_nsaid_descendant_id
      ),
      c(
        "Celecoxib", "Diclofenac", "Naproxen", "Ibuprofen",
        "Celecoxib 200 MG", "Diclofenac sodium 75 MG",
        "Naproxen 500 MG", "Ibuprofen 400 MG",
        "Synthetic celecoxib descendant"
      ),
      "Drug", "RxNorm",
      c(rep("Ingredient", 4L), rep("Clinical Drug", 5L))
    ),
    frame(
      ps_non_nsaid_drug_ids, ps_non_nsaid_drug_names,
      "Drug", "RxNorm", "Ingredient"
    ),
    frame(
      ps_proxy_lab_specs$concept_id, ps_proxy_lab_specs$concept_name,
      "Measurement", "LOINC", "Clinical Observation"
    ),
    frame(
      unit_specs$unit_concept_id, unit_specs$unit_name,
      "Unit", "UCUM", "Unit"
    ),
    frame(
      c(43054909L, ps_smoking_value_ids),
      c("Tobacco smoking status", ps_smoking_value_names),
      "Observation", "SNOMED", "Clinical Observation"
    ),
    frame(
      ps_visit_concept_ids, ps_visit_concept_names,
      "Visit", "SNOMED", "Visit"
    ),
    frame(
      c(930001L, 930002L),
      c(
        "Synthetic post-index era condition A",
        "Synthetic post-index era condition B"
      ),
      "Condition", "SNOMED", "Clinical Finding"
    )
  )
  concepts[!duplicated(concepts$concept_id), , drop = FALSE]
}

ps_proxy_ancestor_table <- function(drop_self_ids = integer(0)) {
  concepts <- ps_proxy_concept_table()
  table <- data.frame(
    ancestor_concept_id = c(
      concepts$concept_id,
      1118084L, 1118084L,
      1124300L, 1115008L, 1177480L
    ),
    descendant_concept_id = c(
      concepts$concept_id,
      19029025L, ps_custom_nsaid_descendant_id,
      40162359L, 19019273L, 19019072L
    ),
    min_levels_of_separation = c(
      rep(0L, nrow(concepts)), rep(1L, 5L)
    ),
    max_levels_of_separation = c(
      rep(0L, nrow(concepts)), rep(1L, 5L)
    ),
    stringsAsFactors = FALSE
  )
  if (length(drop_self_ids) > 0L) {
    table <- table[
      !(table$ancestor_concept_id == table$descendant_concept_id &
        table$ancestor_concept_id %in% drop_self_ids),
      ,
      drop = FALSE
    ]
  }
  table
}

ps_make_event_specs <- function(
    arm_counts = c(`1` = 88L, `0` = 92L), profile = "rich") {
  rows <- list()
  index <- 0L
  event_times <- c(
    20L, 30L, 45L, 46L, 58L, 75L, 110L, 160L, 240L, 400L
  )
  n_levels <- min(45L, max(as.integer(arm_counts)))
  for (arm in c(1L, 0L)) {
    arm_count <- as.integer(arm_counts[[as.character(arm)]])
    for (i in seq_len(arm_count)) {
      index <- index + 1L
      level <- as.integer((i - 1L) %% n_levels)
      replicate_index <- as.integer((i - 1L) %/% n_levels)
      severity <- level / max(1L, n_levels - 1L)
      if (identical(profile, "separation")) {
        has_event <- TRUE
        event_day <- if (arm == 1L) 10L else 20L
      } else if (identical(profile, "one_arm_events")) {
        has_event <- arm == 1L
        event_day <- if (has_event) {
          event_times[(level + 5L * replicate_index) %% 10L + 1L]
        } else {
          NA_integer_
        }
      } else {
        has_event <- ps_fixture_det_u(index, 90L, arm) < 0.4
        event_day <- if (has_event) {
          event_index <- floor(
            ps_fixture_det_u(index, 91L, arm) * length(event_times)
          ) + 1L
          event_times[min(length(event_times), max(1L, event_index))]
        } else {
          NA_integer_
        }
      }
      rows[[index]] <- list(
        arm = arm,
        i = i,
        level = level,
        replicate_index = replicate_index,
        severity = severity,
        has_event = has_event,
        event_day = event_day,
        zero_exit = FALSE
      )
    }
  }
  if (!identical(profile, "separation") &&
      !identical(profile, "one_arm_events")) {
    for (target_arm in c(1L, 0L)) {
      for (k in seq_along(rows)) {
        spec <- rows[[k]]
        if (!isTRUE(spec$zero_exit) && spec$arm == target_arm &&
            isTRUE(spec$has_event) && spec$level >= n_levels / 2) {
          rows[[k]]$event_day <- 400L
          break
        }
      }
    }
  }
  for (arm in c(1L, 0L)) {
    index <- index + 1L
    rows[[index]] <- list(
      arm = arm, i = 0L, level = 0L, replicate_index = 0L,
      severity = 0, has_event = FALSE, event_day = NA_integer_,
      zero_exit = TRUE
    )
  }
  rows
}

ps_make_fixture_objects <- function(
    profile = c(
      "rich", "low_overlap", "separation", "one_arm_events",
      "self_mapping"
    )) {
  profile <- match.arg(profile)
  if (identical(profile, "rich")) {
    arm_counts <- c(`1` = 88L, `0` = 92L)
    condition_arm_coef <- 1.2
    visit_arm_coef <- 0.3
    lab_arm_shifts <- c(0.2, 0.4, 4, 2, 0.5)
  } else if (identical(profile, "low_overlap")) {
    arm_counts <- c(`1` = 56L, `0` = 64L)
    condition_arm_coef <- 1.6
    visit_arm_coef <- 1.35
    lab_arm_shifts <- c(0.44, 1.08, 10.5, 8.0, 2.2)
  } else if (identical(profile, "self_mapping")) {
    arm_counts <- c(`1` = 20L, `0` = 24L)
    condition_arm_coef <- 0.6
    visit_arm_coef <- 0.3
    lab_arm_shifts <- c(0.2, 0.4, 4, 2, 0.5)
  } else if (identical(profile, "separation")) {
    arm_counts <- c(`1` = 58L, `0` = 64L)
    condition_arm_coef <- 1.4
    visit_arm_coef <- 0.5
    lab_arm_shifts <- c(0.3, 0.6, 6, 3, 0.8)
  } else {
    arm_counts <- c(`1` = 28L, `0` = 32L)
    condition_arm_coef <- 0.8
    visit_arm_coef <- 0.3
    lab_arm_shifts <- c(0.2, 0.4, 4, 2, 0.5)
  }
  specs <- ps_make_event_specs(
    arm_counts = arm_counts, profile = profile
  )
  n <- length(specs)
  ids <- character(n)
  generated_counts <- c(`1` = 0L, `0` = 0L)
  for (k in seq_len(n)) {
    spec <- specs[[k]]
    if (isTRUE(spec$zero_exit)) {
      ids[k] <- if (spec$arm == 1L) "19901" else "29901"
    } else {
      arm_key <- as.character(spec$arm)
      generated_counts[[arm_key]] <- generated_counts[[arm_key]] + 1L
      ids[k] <- if (spec$arm == 1L) {
        sprintf("1%04d", generated_counts[[arm_key]])
      } else {
        sprintf("2%04d", generated_counts[[arm_key]])
      }
    }
  }
  treated_event <- which(vapply(specs, function(spec) {
    !isTRUE(spec$zero_exit) && spec$arm == 1L && isTRUE(spec$has_event)
  }, logical(1)))[1L]
  comparator_no_event <- which(vapply(specs, function(spec) {
    !isTRUE(spec$zero_exit) && spec$arm == 0L && !isTRUE(spec$has_event)
  }, logical(1)))[1L]
  if (!is.na(treated_event)) ids[treated_event] <- "9007199254740995"
  if (!is.na(comparator_no_event)) {
    ids[comparator_no_event] <- "9007199254740997"
  }

  condition_rows <- list()
  condition_era_rows <- list()
  drug_era_rows <- list()
  measurement_rows <- list()
  observation_rows <- list()
  visit_rows <- list()
  subject_rows <- vector("list", n)
  cov_specs <- vector("list", n)

  add_condition <- function(person_id, concept_id, event_date) {
    condition_rows[[length(condition_rows) + 1L]] <<- data.frame(
      person_id = person_id,
      condition_concept_id = as.integer(concept_id),
      condition_start_date = as.Date(event_date),
      stringsAsFactors = FALSE
    )
  }
  add_condition_era <- function(
      person_id, concept_id, start_date, end_date, occurrence_count = 1L) {
    condition_era_rows[[length(condition_era_rows) + 1L]] <<- data.frame(
      person_id = person_id,
      condition_concept_id = as.integer(concept_id),
      condition_era_start_date = as.Date(start_date),
      condition_era_end_date = as.Date(end_date),
      condition_occurrence_count = as.integer(occurrence_count),
      stringsAsFactors = FALSE
    )
  }
  add_drug_era <- function(person_id, concept_id, start_date, end_date) {
    drug_era_rows[[length(drug_era_rows) + 1L]] <<- data.frame(
      person_id = person_id,
      drug_concept_id = as.integer(concept_id),
      drug_era_start_date = as.Date(start_date),
      drug_era_end_date = as.Date(end_date),
      drug_exposure_count = 1L,
      days_supplied = as.integer(
        as.Date(end_date) - as.Date(start_date) + 1L
      ),
      stringsAsFactors = FALSE
    )
  }
  add_measurement <- function(
      person_id, concept_id, measurement_date, value, unit_id) {
    measurement_rows[[length(measurement_rows) + 1L]] <<- data.frame(
      person_id = person_id,
      measurement_concept_id = as.integer(concept_id),
      measurement_date = as.Date(measurement_date),
      value_as_number = as.numeric(value),
      unit_concept_id = as.integer(unit_id),
      stringsAsFactors = FALSE
    )
  }
  add_observation <- function(
      person_id, concept_id, observation_date, value_concept_id) {
    observation_rows[[length(observation_rows) + 1L]] <<- data.frame(
      person_id = person_id,
      observation_concept_id = as.integer(concept_id),
      observation_date = as.Date(observation_date),
      value_as_concept_id = as.integer(value_concept_id),
      stringsAsFactors = FALSE
    )
  }
  add_visit <- function(person_id, concept_id, start_date, end_date) {
    visit_rows[[length(visit_rows) + 1L]] <<- data.frame(
      person_id = person_id,
      visit_concept_id = as.integer(concept_id),
      visit_start_date = as.Date(start_date),
      visit_end_date = as.Date(end_date),
      visit_type_concept_id = 0L,
      stringsAsFactors = FALSE
    )
  }

  for (k in seq_len(n)) {
    spec <- specs[[k]]
    person_id <- ids[k]
    arm <- spec$arm
    severity <- spec$severity
    index_date <- as.Date("2020-01-01") +
      as.integer((k * 17L + arm * 5L) %% 1400L)
    if (isTRUE(spec$zero_exit)) {
      subject_rows[[k]] <- data.frame(
        person_id = person_id,
        cohort_definition_id = if (arm == 1L) 1L else 2L,
        index_date = as.Date("2020-06-01") +
          (if (arm == 1L) 0L else 100L),
        year_of_birth = 2020L - 55L,
        gender_concept_id = if (arm == 1L) 8507L else 8532L,
        obs_end_offset = 0L,
        death_offset = NA_integer_,
        first_era_end_offset = 0L,
        spell_style = "single",
        arm = if (arm == 1L) "celecoxib" else "non_selective_nsaid",
        stringsAsFactors = FALSE
      )
      subject_rows[[k]]$raw_gi_offsets <- list(integer(0))
      subject_rows[[k]]$raw_ulcer_offsets <- list(integer(0))
      subject_rows[[k]]$raw_hypertension_offsets <- list(integer(0))
      subject_rows[[k]]$raw_cad_offsets <- list(integer(0))
      cov_specs[[k]] <- list(
        person_id = person_id,
        arm = arm,
        zero_exit = TRUE
      )
      next
    }
    age_uniform <- ps_fixture_det_u(k, 55L, arm)
    age_power <- if (identical(profile, "low_overlap")) 0.32 else 0.45
    age_fraction <- if (arm == 1L) age_uniform^age_power else age_uniform
    age <- 60L + as.integer(floor(5 * age_fraction))
    age <- min(64L, max(60L, age))
    year_of_birth <- as.integer(format(index_date, "%Y")) - age
    gender_concept_id <- if ((k + arm) %% 2L == 0L) 8507L else 8532L
    horizon <- 365L
    if (isTRUE(spec$has_event) && !is.na(spec$event_day) &&
        spec$event_day > 365L) {
      horizon <- as.integer(spec$event_day) + 50L
    } else if (k %% 29L == 0L) {
      horizon <- 420L
    } else if (k %% 31L == 0L) {
      horizon <- 220L
    }
    obs_end_offset <- horizon
    first_era_end_offset <- horizon
    prior_offsets <- list()
    for (ci in seq_along(ps_proxy_condition_ids)) {
      concept_id <- ps_proxy_condition_ids[ci]
      if (identical(profile, "low_overlap")) {
        probability <- stats::plogis(
          -1.2 + 0.3 * severity + condition_arm_coef * arm +
            (ci - 7L) * 0.015
        )
      } else {
        key_condition <- ci %in% c(5L, 6L, 8L, 11L, 12L)
        arm_shift <- if (concept_id == 192671L) {
          0.25 * condition_arm_coef
        } else if (key_condition) {
          condition_arm_coef
        } else {
          0
        }
        base_probability <- if (concept_id == 192671L) {
          stats::plogis(
            -2.4 + 0.3 * severity + arm_shift * arm
          )
        } else {
          stats::plogis(
            -1.9 + 0.3 * severity + arm_shift * arm +
              (ci - 7L) * 0.06
          )
        }
        probability <- base_probability
      }
      present <- ps_fixture_det_u(k, ci, arm) < probability
      if (present) {
        offset <- -as.integer(
          5L + ((k * 13L + ci * 17L + arm * 3L) %% 300L)
        )
        add_condition(person_id, concept_id, index_date + offset)
        prior_offsets[[as.character(concept_id)]] <- offset
      }
    }
    for (ci in seq_along(ps_proxy_condition_ids)) {
      concept_id <- ps_proxy_condition_ids[ci]
      if (!is.null(prior_offsets[[as.character(concept_id)]])) next
      if ((k + ci) %% 11L == 0L) {
        add_condition(
          person_id, concept_id,
          index_date + (if (ci %% 2L == 0L) 0L else 5L)
        )
      }
    }
    raw_gi_offsets <- integer(0)
    if (!is.null(prior_offsets[["192671"]])) {
      raw_gi_offsets <- c(
        raw_gi_offsets, as.integer(prior_offsets[["192671"]])
      )
    }
    if (isTRUE(spec$has_event)) {
      raw_gi_offsets <- c(raw_gi_offsets, as.integer(spec$event_day))
      add_condition(
        person_id, 192671L, index_date + as.integer(spec$event_day)
      )
    }
    raw_ulcer_offsets <- if (!is.null(prior_offsets[["4027663"]])) {
      as.integer(prior_offsets[["4027663"]])
    } else {
      integer(0)
    }
    raw_hypertension_offsets <- if (!is.null(prior_offsets[["320128"]])) {
      as.integer(prior_offsets[["320128"]])
    } else {
      integer(0)
    }
    raw_cad_offsets <- if (!is.null(prior_offsets[["317576"]])) {
      as.integer(prior_offsets[["317576"]])
    } else {
      integer(0)
    }

    era_arm_shift <- if (identical(profile, "low_overlap")) 1.2 else 0.1
    n_era <- as.integer(floor(
      severity * 1.5 + era_arm_shift * arm +
        ps_fixture_det_u(k, 4L, arm) * 4
    ))
    n_era <- min(8L, max(0L, n_era))
    era_concepts <- integer(0)
    if (n_era > 0L) {
      chosen <- ps_proxy_condition_ids[
        ((k + seq_len(n_era) - 1L) %% 13L) + 1L
      ]
      era_concepts <- as.integer(chosen)
      for (m in seq_len(n_era)) {
        start_offset <- -as.integer(
          10L + ((k * 7L + m * 23L) %% 290L)
        )
        add_condition_era(
          person_id, era_concepts[m],
          index_date + start_offset,
          index_date + start_offset + 6L
        )
      }
    }
    add_condition_era(person_id, 930001L, index_date, index_date + 4L)
    if (k %% 2L == 0L) {
      add_condition_era(person_id, 930002L, index_date + 5L, index_date + 12L)
    }

    present_drugs <- integer(0)
    for (di in seq_along(ps_non_nsaid_drug_ids)) {
      probability <- if (identical(profile, "low_overlap")) {
        stats::plogis(
          -2.2 + 1.0 * severity + 0.6 * condition_arm_coef * arm +
            (di - 2.5) * 0.2
        )
      } else {
        stats::plogis(
          -1.6 + 1.0 * severity + 0.25 * condition_arm_coef * arm +
            (di - 2.5) * 0.2
        )
      }
      if (ps_fixture_det_u(k, 10L + di, arm) < probability) {
        concept_id <- ps_non_nsaid_drug_ids[di]
        present_drugs <- c(present_drugs, concept_id)
        start_offset <- -as.integer(
          10L + ((k * 11L + di * 19L) %% 280L)
        )
        add_drug_era(
          person_id, concept_id,
          index_date + start_offset, index_date + start_offset + 14L
        )
      }
    }
    if (!(1112807L %in% present_drugs) && k %% 13L == 0L) {
      add_drug_era(person_id, 1112807L, index_date, index_date + 20L)
    }
    nsaid_pool <- c(
      ps_nsaid_ingredient_ids, ps_nsaid_descendant_ids,
      ps_custom_nsaid_descendant_id
    )
    for (ni in seq_along(nsaid_pool)) {
      if ((k + ni) %% 4L == 0L) {
        start_offset <- -as.integer(
          5L + ((k * 3L + ni * 7L) %% 170L)
        )
        add_drug_era(
          person_id, nsaid_pool[ni],
          index_date + start_offset, index_date + start_offset + 10L
        )
      }
    }

    for (li in seq_len(nrow(ps_proxy_lab_specs))) {
      lab <- ps_proxy_lab_specs[li, , drop = FALSE]
      noise <- ps_fixture_det_u(k, 20L + li, arm) - 0.5
      value <- switch(
        li,
        round(
          4.4 - lab_arm_shifts[1] * arm - 0.35 * severity +
            noise * 1.2,
          2
        ),
        round(
          14.5 - lab_arm_shifts[2] * arm - 1.0 * severity +
            noise * 3.0,
          2
        ),
        round(
          100 - lab_arm_shifts[3] * arm - 16 * severity +
            noise * 40,
          1
        ),
        round(
          125 + lab_arm_shifts[4] * arm + 18 * severity +
            noise * 26,
          1
        ),
        round(
          25 + lab_arm_shifts[5] * arm + 4 * severity +
            noise * 5,
          1
        )
      )
      value <- max(0.1, value)
      date_offset <- -as.integer(
        2L + ((k * 7L + li * 13L) %% 300L)
      )
      add_measurement(
        person_id, lab$concept_id, index_date + date_offset,
        value, lab$unit_concept_id
      )
      add_measurement(
        person_id, lab$concept_id, index_date + 10L,
        999.9 + li, lab$unit_concept_id
      )
      if (k %% 2L == 0L) {
        add_measurement(
          person_id, lab$concept_id, index_date,
          888.8 + li, lab$unit_concept_id
        )
      }
    }
    if (k == 5L) {
      add_measurement(person_id, 3024561L, index_date - 280L, 3.1, 8713L)
      add_measurement(person_id, 3024561L, index_date - 20L, 4.2, 8713L)
      add_measurement(person_id, 3024561L, index_date, 888.8, 8713L)
    }
    if (k == 6L) {
      add_measurement(person_id, 3000963L, index_date - 400L, 13.0, 8713L)
    }

    smoke_uniform <- ps_fixture_det_u(k, 70L, arm)
    smoke_arm_shift <- if (identical(profile, "low_overlap")) {
      0.18
    } else {
      0.02
    }
    smoking_index <- if (smoke_uniform < 0.16 + smoke_arm_shift * arm) {
      2L
    } else if (smoke_uniform < 0.32 + 2 * smoke_arm_shift * arm) {
      3L
    } else {
      1L
    }
    smoking_value <- ps_smoking_value_ids[smoking_index]
    if ((k + 1L) %% 9L != 0L) {
      add_observation(
        person_id, 43054909L,
        index_date - as.integer(5L + ((k * 5L) %% 300L)),
        smoking_value
      )
    } else {
      add_observation(
        person_id, 43054909L,
        index_date + (if (k %% 2L == 0L) 0L else 10L),
        ps_smoking_value_ids[(k %% 3L) + 1L]
      )
    }
    if ((k + 1L) %% 9L != 0L && k %% 11L == 0L) {
      add_observation(
        person_id, 43054909L, index_date + 5L,
        ps_smoking_value_ids[
          (match(smoking_value, ps_smoking_value_ids) %% 3L) + 1L
        ]
      )
    }

    pre_visit_count <- as.integer(floor(
      severity * 1.5 + visit_arm_coef * arm +
        ps_fixture_det_u(k, 30L, arm) * 4
    ))
    pre_visit_count <- min(6L, max(0L, pre_visit_count))
    for (vi in seq_len(pre_visit_count)) {
      visit_concept <- ps_visit_concept_ids[(k + vi) %% 2L + 1L]
      start_offset <- -as.integer(
        2L + ((k * 9L + vi * 31L) %% 330L)
      )
      add_visit(
        person_id, visit_concept,
        index_date + start_offset, index_date + start_offset + 1L
      )
    }
    post_offset <- if (k %% 2L == 0L) 0L else 5L
    add_visit(
      person_id, 9203L,
      index_date + post_offset, index_date + post_offset + 1L
    )
    if (pre_visit_count == 0L) {
      add_visit(
        person_id, 9201L,
        index_date + post_offset + 2L,
        index_date + post_offset + 3L
      )
    }

    subject_rows[[k]] <- data.frame(
      person_id = person_id,
      cohort_definition_id = if (arm == 1L) 1L else 2L,
      index_date = index_date,
      year_of_birth = year_of_birth,
      gender_concept_id = gender_concept_id,
      obs_end_offset = obs_end_offset,
      death_offset = NA_integer_,
      first_era_end_offset = first_era_end_offset,
      spell_style = "single",
      arm = if (arm == 1L) "celecoxib" else "non_selective_nsaid",
      stringsAsFactors = FALSE
    )
    subject_rows[[k]]$raw_gi_offsets <- list(raw_gi_offsets)
    subject_rows[[k]]$raw_ulcer_offsets <- list(raw_ulcer_offsets)
    subject_rows[[k]]$raw_hypertension_offsets <- list(
      raw_hypertension_offsets
    )
    subject_rows[[k]]$raw_cad_offsets <- list(raw_cad_offsets)
    cov_specs[[k]] <- list(
      person_id = person_id,
      arm = arm,
      zero_exit = FALSE,
      condition_pre = names(prior_offsets),
      condition_era_count = length(unique(era_concepts)),
      non_nsaid_drugs = present_drugs,
      pre_visit_count = pre_visit_count
    )
  }

  subjects <- do.call(rbind, subject_rows)
  conditions <- do.call(rbind, condition_rows)
  conditions$condition_occurrence_id <- seq_len(nrow(conditions))
  condition_eras <- do.call(rbind, condition_era_rows)
  condition_eras$condition_era_id <- seq_len(nrow(condition_eras))
  drug_eras <- do.call(rbind, drug_era_rows)
  drug_eras$drug_era_id <- seq_len(nrow(drug_eras))
  measurements <- do.call(rbind, measurement_rows)
  measurements$measurement_id <- seq_len(nrow(measurements))
  observations <- do.call(rbind, observation_rows)
  observations$observation_id <- seq_len(nrow(observations))
  visits <- do.call(rbind, visit_rows)
  visits$visit_occurrence_id <- seq_len(nrow(visits))

  list(
    profile = profile,
    subjects = subjects,
    conditions = conditions,
    condition_eras = condition_eras,
    drug_eras = drug_eras,
    measurements = measurements,
    observations = observations,
    visits = visits,
    cov_specs = cov_specs,
    big_ids = c("9007199254740995", "9007199254740997")
  )
}

ps_populate_fixture_db <- function(
    db_path, fixture, drop_ancestor_self = integer(0)) {
  create_fixture_db(db_path = db_path, subjects = fixture$subjects)
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = db_path
  )
  tryCatch(
    {
      DBI::dbExecute(
        connection,
        "ALTER TABLE main.person ADD COLUMN care_site_id BIGINT"
      )
      DBI::dbExecute(
        connection,
        "ALTER TABLE main.person ADD COLUMN provider_id BIGINT"
      )
      DBI::dbExecute(
        connection,
        paste(
          "ALTER TABLE main.observation",
          "ADD COLUMN value_as_concept_id INTEGER"
        )
      )
      DBI::dbExecute(
        connection,
        paste(
          "ALTER TABLE main.visit_occurrence",
          "ADD COLUMN care_site_id BIGINT"
        )
      )
      DBI::dbExecute(
        connection,
        paste(
          "CREATE TABLE main.visit_detail (",
          "visit_detail_id BIGINT, person_id BIGINT,",
          "visit_detail_concept_id INTEGER,",
          "visit_detail_start_date DATE,",
          "visit_detail_end_date DATE,",
          "visit_occurrence_id BIGINT, care_site_id BIGINT,",
          "provider_id BIGINT)"
        )
      )
      DBI::dbExecute(
        connection,
        paste(
          "CREATE TABLE main.condition_era (",
          "condition_era_id BIGINT, person_id BIGINT,",
          "condition_concept_id INTEGER,",
          "condition_era_start_date DATE,",
          "condition_era_end_date DATE,",
          "condition_occurrence_count INTEGER)"
        )
      )
      for (table_name in c(
          "condition_occurrence", "drug_era", "measurement",
          "observation", "visit_occurrence", "concept",
          "concept_ancestor", "care_site", "provider")) {
        DBI::dbExecute(
          connection, sprintf("DELETE FROM main.%s", table_name)
        )
      }
      append_table <- function(table_name, data) {
        if (nrow(data) > 0L) {
          DBI::dbAppendTable(
            connection,
            DBI::Id(schema = "main", table = table_name),
            data
          )
        }
      }
      append_table("concept", ps_proxy_concept_table())
      append_table(
        "concept_ancestor",
        ps_proxy_ancestor_table(drop_self_ids = drop_ancestor_self)
      )
      n_subjects <- nrow(fixture$subjects)
      person_updates <- data.frame(
        person_id = fixture$subjects$person_id,
        care_site_id = ((seq_len(n_subjects) - 1L) %% 4L) + 1L,
        provider_id = ((seq_len(n_subjects) * 3L) %% 8L) + 1L,
        stringsAsFactors = FALSE
      )
      for (row_index in seq_len(nrow(person_updates))) {
        DBI::dbExecute(
          connection,
          sprintf(
            paste(
              "UPDATE main.person SET care_site_id = %d, provider_id = %d",
              "WHERE person_id = %s"
            ),
            person_updates$care_site_id[[row_index]],
            person_updates$provider_id[[row_index]],
            person_updates$person_id[[row_index]]
          )
        )
      }
      append_table(
        "care_site",
        data.frame(
          care_site_id = 1:4,
          care_site_name = paste("Synthetic care site", 1:4),
          place_of_service_concept_id = 0L,
          location_id = 0L,
          stringsAsFactors = FALSE
        )
      )
      append_table(
        "provider",
        data.frame(
          provider_id = 1:8,
          provider_name = paste("Synthetic provider", 1:8),
          gender_concept_id = c(8507L, 8532L),
          year_of_birth = 1970L,
          care_site_id = rep(1:4, each = 2L),
          stringsAsFactors = FALSE
        )
      )
      conditions <- fixture$conditions
      append_table(
        "condition_occurrence",
        data.frame(
          condition_occurrence_id = conditions$condition_occurrence_id,
          person_id = conditions$person_id,
          condition_concept_id = conditions$condition_concept_id,
          condition_type_concept_id = 0L,
          condition_status_concept_id = 0L,
          stop_reason = NA_character_,
          provider_id = 1L,
          visit_occurrence_id = NA_real_,
          condition_start_date = conditions$condition_start_date,
          condition_start_datetime = as.POSIXct(NA_character_, tz = "UTC"),
          condition_end_date = as.Date(NA),
          condition_end_datetime = as.POSIXct(NA_character_, tz = "UTC"),
          condition_source_value = NA_character_,
          condition_source_concept_id = NA_integer_,
          condition_status_source_value = NA_character_,
          stringsAsFactors = FALSE
        )
      )
      append_table("condition_era", fixture$condition_eras)
      append_table(
        "drug_era",
        fixture$drug_eras[, c(
          "drug_era_id", "person_id", "drug_concept_id",
          "drug_era_start_date", "drug_era_end_date",
          "drug_exposure_count", "days_supplied"
        )]
      )
      append_table(
        "measurement",
        data.frame(
          measurement_id = fixture$measurements$measurement_id,
          person_id = fixture$measurements$person_id,
          measurement_concept_id = fixture$measurements$measurement_concept_id,
          measurement_date = fixture$measurements$measurement_date,
          measurement_type_concept_id = 0L,
          value_as_number = fixture$measurements$value_as_number,
          unit_concept_id = fixture$measurements$unit_concept_id,
          stringsAsFactors = FALSE
        )
      )
      append_table(
        "observation",
        data.frame(
          observation_id = fixture$observations$observation_id,
          person_id = fixture$observations$person_id,
          observation_concept_id = fixture$observations$observation_concept_id,
          observation_date = fixture$observations$observation_date,
          observation_type_concept_id = 0L,
          value_as_concept_id = fixture$observations$value_as_concept_id,
          stringsAsFactors = FALSE
        )
      )
      append_table(
        "visit_occurrence",
        fixture$visits[, c(
          "visit_occurrence_id", "person_id", "visit_concept_id",
          "visit_start_date", "visit_end_date",
          "visit_type_concept_id"
        )]
      )
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(db_path, ".wal")),
    paste0("Closed proxy fixture database must not have a WAL: ", db_path, ".")
  )
  Sys.chmod(db_path, "0444")
  fixture$db_path <- db_path
  fixture$derived_itt <- fixture_derived(fixture$subjects, "itt_365")
  fixture$derived_on_treatment <- fixture_derived(
    fixture$subjects, "on_treatment"
  )
  fixture
}

build_ps_proxy_fixture_db <- function(
    db_path, profile = "rich", drop_ancestor_self = integer(0)) {
  fixture <- ps_make_fixture_objects(profile = profile)
  ps_populate_fixture_db(
    db_path = db_path,
    fixture = fixture,
    drop_ancestor_self = drop_ancestor_self
  )
}

ps_expected_estimation_columns <- function() {
  c(
    "model", "status", "status_reason", "follow_up_mode",
    "risk_window_start", "hazard_ratio", "ci_95_lower", "ci_95_upper",
    "log_hr", "se_log_hr", "celecoxib_n", "celecoxib_events",
    "comparator_n", "comparator_events", "max_abs_smd_before",
    "max_abs_smd_after", "equipoise_fraction"
  )
}

ps_expected_result_names <- function() {
  c(
    "estimates", "ps", "stratified_population", "stratum_assignments",
    "balance_stratified", "stratified_model", "matched_model",
    "matched_diagnostics", "ps_diagnostics"
  )
}

ps_expected_stratum_assignment_columns <- function() {
  c(
    "person_id", "row_id", "treatment", "cohort_start_date",
    "propensity_score", "preference_score", "stratum_id"
  )
}

ps_eval_stratified_breslow <- function(
    beta, treatment, time, status, stratum_id) {
  treatment <- as.numeric(treatment)
  time <- as.numeric(time)
  status <- as.integer(status)
  stratum_id <- as.integer(stratum_id)
  n <- length(treatment)
  assert_true(
    is.numeric(beta) && length(beta) == 1L && is.finite(beta) &&
      length(time) == n && length(status) == n &&
      length(stratum_id) == n && all(is.finite(time)) &&
      all(time > 0) && all(status %in% c(0L, 1L)) &&
      all(is.finite(treatment)) && !anyNA(stratum_id),
    "Independent stratified Breslow evaluator requires valid inputs."
  )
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
      info <- info + n_events * (
        s2 / s0 - mean_treatment^2
      )
    }
  }
  list(loglik = as.numeric(loglik), score = as.numeric(score),
       info = as.numeric(info))
}

ps_fit_independent_stratified_reference <- function(population, label) {
  population <- as.data.frame(population)
  required_columns <- c(
    "survivalTime", "outcomeCount", "treatment", "stratumId"
  )
  assert_true(
    all(required_columns %in% names(population)),
    paste0(
      label,
      ": population must contain survivalTime, outcomeCount, treatment and stratumId."
    )
  )
  df <- data.frame(
    time = as.numeric(population$survivalTime),
    status = as.integer(population$outcomeCount),
    treatment = as.numeric(population$treatment),
    stratumId = as.integer(population$stratumId),
    stringsAsFactors = FALSE
  )
  assert_true(
    nrow(df) > 0L && all(is.finite(df$time)) && all(df$time > 0) &&
      all(df$status %in% c(0L, 1L)) &&
      all(df$treatment %in% c(0, 1)) &&
      !anyNA(df$stratumId) &&
      all(c(0, 1) %in% df$treatment),
    paste0(label, ": population must be valid for stratified Cox fitting.")
  )
  strata_informative <- vapply(
    split(df, df$stratumId),
    function(part) {
      length(unique(part$treatment)) == 2L && any(part$status == 1L)
    },
    logical(1)
  )
  assert_true(
    any(strata_informative),
    paste0(
      label,
      ": at least one stratum must contain both arms and an event."
    )
  )
  captured_warnings <- character(0)
  fit <- withCallingHandlers(
    survival::coxph(
      survival::Surv(time, status) ~ treatment +
        survival::strata(stratumId),
      data = df,
      ties = "breslow",
      control = survival::coxph.control(
        eps = 1e-09,
        toler.chol = .Machine$double.eps^0.75,
        iter.max = 50L
      )
    ),
    warning = function(warning_condition) {
      captured_warnings <<- c(
        captured_warnings, conditionMessage(warning_condition)
      )
      invokeRestart("muffleWarning")
    }
  )
  assert_true(
    length(captured_warnings) == 0L,
    paste0(
      label,
      ": independent stratified Breslow reference emitted warning(s): ",
      paste(captured_warnings, collapse = "; "), "."
    )
  )
  coefficients <- stats::coef(fit)
  assert_true(
    is.numeric(coefficients) && "treatment" %in% names(coefficients) &&
      is.finite(unname(coefficients[["treatment"]])),
    paste0(label, ": independent reference must estimate treatment.")
  )
  beta <- unname(coefficients[["treatment"]])
  loglik <- unname(fit$loglik[[2L]])
  evaluated <- ps_eval_stratified_breslow(
    beta = beta,
    treatment = df$treatment,
    time = df$time,
    status = df$status,
    stratum_id = df$stratumId
  )
  n_events <- sum(df$status)
  assert_true(
    is.finite(loglik) && is.finite(evaluated$loglik) &&
      abs(evaluated$loglik - loglik) <= 1e-6 * max(1, abs(loglik)) &&
      abs(evaluated$score) <= 1e-4 * max(1, n_events) &&
      is.finite(evaluated$info) && evaluated$info > 1e-6,
    paste0(
      label,
      ": independent reference MLE must be stationary and informative."
    )
  )
  list(
    beta = beta,
    loglik = loglik,
    score = evaluated$score,
    info = evaluated$info,
    data = df,
    fit = fit,
    n_events = as.integer(n_events),
    n_informative_strata = as.integer(sum(strata_informative))
  )
}

ps_verify_profile_ci <- function(
    row, reference, label, tolerance = 5e-3) {
  target_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  bounds <- c(
    lower = log(as.numeric(row$ci_95_lower[[1L]])),
    upper = log(as.numeric(row$ci_95_upper[[1L]]))
  )
  residuals <- vapply(bounds, function(bound) {
    evaluated <- ps_eval_stratified_breslow(
      beta = bound,
      treatment = reference$data$treatment,
      time = reference$data$time,
      status = reference$data$status,
      stratum_id = reference$data$stratumId
    )
    abs((reference$loglik - evaluated$loglik) - target_drop)
  }, numeric(1))
  assert_true(
    all(is.finite(residuals)) && all(residuals <= tolerance),
    sprintf(
      "%s: both profile-likelihood CI bounds must satisfy the stratified Breslow cutoff within %.3g (residuals %.6g, %.6g).",
      label, tolerance, residuals[[1L]], residuals[[2L]]
    )
  )
  invisible(residuals)
}

ps_verify_cause_specific_row <- function(
    row, model, population, reference, follow_up_mode,
    risk_window_start, label) {
  population <- as.data.frame(population)
  assert_true(
    is.data.frame(row) && nrow(row) == 1L &&
      identical(row$status[[1L]], "OK") &&
      is.na(row$status_reason[[1L]]) &&
      identical(row$follow_up_mode[[1L]], follow_up_mode) &&
      identical(as.integer(row$risk_window_start[[1L]]),
        as.integer(risk_window_start)),
    paste0(label, ": OK estimate row metadata must match requested analysis.")
  )
  numeric_fields <- c(
    "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr", "se_log_hr"
  )
  values <- vapply(numeric_fields, function(field) {
    value <- row[[field]][[1L]]
    assert_true(
      is.numeric(value) && length(value) == 1L && is.finite(value),
      paste0(label, ": ", field, " must be one finite numeric value.")
    )
    as.numeric(value)
  }, numeric(1))
  assert_true(
    all(values > 0 | names(values) %in% c("log_hr", "se_log_hr")) &&
      values[["se_log_hr"]] > 0 &&
      values[["ci_95_lower"]] < values[["hazard_ratio"]] &&
      values[["hazard_ratio"]] < values[["ci_95_upper"]] &&
      values[["ci_95_lower"]] < values[["ci_95_upper"]],
    paste0(label, ": hazard ratio and profile CI must be finite and ordered.")
  )
  assert_true(
    abs(values[["hazard_ratio"]] - exp(values[["log_hr"]])) <= 1e-10,
    paste0(label, ": exp(log_hr) must equal hazard_ratio within 1e-10.")
  )
  expected_se <- (
    log(values[["ci_95_upper"]]) - log(values[["ci_95_lower"]])
  ) / (2 * stats::qnorm(0.975))
  assert_true(
    abs(values[["se_log_hr"]] - expected_se) <= 1e-10,
    paste0(
      label,
      ": se_log_hr must equal the profile-CI width convention within 1e-10."
    )
  )
  expected_counts <- c(
    celecoxib_n = sum(as.integer(population$treatment) == 1L),
    celecoxib_events = sum(
      as.integer(population$treatment) == 1L &
        as.integer(population$outcomeCount) == 1L
    ),
    comparator_n = sum(as.integer(population$treatment) == 0L),
    comparator_events = sum(
      as.integer(population$treatment) == 0L &
        as.integer(population$outcomeCount) == 1L
    )
  )
  for (field in names(expected_counts)) {
    observed <- row[[field]][[1L]]
    assert_true(
      is.integer(observed) && length(observed) == 1L &&
        observed == as.integer(expected_counts[[field]]),
      sprintf(
        "%s: %s must equal population count %d.",
        label, field, as.integer(expected_counts[[field]])
      )
    )
  }
  assert_true(
    inherits(model, "OutcomeModel") &&
      identical(model$outcomeModelStatus, "OK") &&
      isTRUE(model$outcomeModelStratified) &&
      isFALSE(model$outcomeModelUseCovariates),
    paste0(label, ": outcome model must be an OK unadjusted stratified Cox.")
  )
  treatment_id <- model$outcomeModelTreatmentVarId
  assert_true(
    is.numeric(treatment_id) && length(treatment_id) == 1L &&
      is.finite(treatment_id),
    paste0(label, ": outcome model treatment ID must be one finite number.")
  )
  coefficient_names <- names(model$outcomeModelCoefficients)
  assert_true(
    length(coefficient_names) == 1L &&
      identical(coefficient_names, as.character(treatment_id)) &&
      is.numeric(model$outcomeModelCoefficients) &&
      is.finite(unname(model$outcomeModelCoefficients[[1L]])),
    paste0(
      label,
      ": outcome model must contain only the single treatment coefficient."
    )
  )
  model_log_hr <- stats::coef(model)
  assert_true(
    is.numeric(model_log_hr) && length(model_log_hr) == 1L &&
      is.finite(model_log_hr) &&
      abs(as.numeric(model_log_hr) - values[["log_hr"]]) <=
        1e-8 * max(1, abs(values[["log_hr"]])),
    paste0(label, ": stats::coef(model) must match estimate log_hr.")
  )
  log_ci <- stats::confint(model, level = 0.95)
  assert_true(
    is.numeric(log_ci) && length(log_ci) == 2L &&
      all(is.finite(log_ci)),
    paste0(label, ": stats::confint(model) must be finite.")
  )
  assert_true(
    abs(exp(as.numeric(log_ci[[1L]])) - values[["ci_95_lower"]]) <=
      1e-8 * max(1, values[["ci_95_lower"]]) &&
      abs(exp(as.numeric(log_ci[[2L]])) - values[["ci_95_upper"]]) <=
        1e-8 * max(1, values[["ci_95_upper"]]),
    paste0(label, ": stats::confint(model) must match profile CI bounds.")
  )
  treatment_estimate <- model$outcomeModelTreatmentEstimate
  assert_true(
    is.data.frame(treatment_estimate) &&
      nrow(treatment_estimate) == 1L &&
      "seLogRr" %in% names(treatment_estimate) &&
      is.numeric(treatment_estimate$seLogRr) &&
      length(treatment_estimate$seLogRr) == 1L &&
      is.finite(treatment_estimate$seLogRr[[1L]]) &&
      treatment_estimate$seLogRr[[1L]] > 0 &&
      abs(treatment_estimate$seLogRr[[1L]] - values[["se_log_hr"]]) <=
        1e-6 * max(1, expected_se),
    paste0(
      label,
      ": outcomeModelTreatmentEstimate$seLogRr must agree with profile CI width."
    )
  )
  model_loglik <- model$outcomeModelLogLikelihood
  assert_true(
    is.numeric(model_loglik) && length(model_loglik) == 1L &&
      is.finite(model_loglik) &&
      abs(model_loglik - reference$loglik) <=
        1e-4 * max(1, abs(reference$loglik)) &&
      abs(values[["log_hr"]] - reference$beta) <=
        1e-4 * max(1, abs(reference$beta)),
    paste0(
      label,
      ": stratified Cox log-HR and log-likelihood must agree with independent Breslow reference."
    )
  )
  ps_verify_profile_ci(row = row, reference = reference, label = label)
  population_counts <- model$populationCounts
  outcome_counts <- model$outcomeCounts
  expected_population_counts <- c(
    targetPersons = expected_counts[["celecoxib_n"]],
    targetExposures = expected_counts[["celecoxib_n"]],
    comparatorPersons = expected_counts[["comparator_n"]],
    comparatorExposures = expected_counts[["comparator_n"]]
  )
  person_key <- if ("personSeqId" %in% names(population)) {
    population$personSeqId
  } else {
    population$rowId
  }
  expected_outcome_counts <- c(
    targetPersons = length(unique(
      person_key[
        as.integer(population$treatment) == 1L &
          as.integer(population$outcomeCount) == 1L
      ]
    )),
    comparatorPersons = length(unique(
      person_key[
        as.integer(population$treatment) == 0L &
          as.integer(population$outcomeCount) == 1L
      ]
    )),
    targetExposures = expected_counts[["celecoxib_events"]],
    comparatorExposures = expected_counts[["comparator_events"]],
    targetOutcomes = expected_counts[["celecoxib_events"]],
    comparatorOutcomes = expected_counts[["comparator_events"]]
  )
  for (count_spec in list(
      list(
        table = population_counts,
        expected = expected_population_counts,
        label = "populationCounts"
      ),
      list(
        table = outcome_counts,
        expected = expected_outcome_counts,
        label = "outcomeCounts"
      ))) {
    table <- count_spec$table
    expected <- count_spec$expected
    assert_true(
      is.data.frame(table) && nrow(table) == 1L &&
        all(names(expected) %in% names(table)) &&
        all(vapply(names(expected), function(field) {
          value <- table[[field]][[1L]]
          is.numeric(value) && length(value) == 1L &&
            is.finite(value) &&
            value == as.numeric(expected[[field]])
        }, logical(1))),
      paste0(
        label, ": model ", count_spec$label,
        " must reconcile exactly to the fitted population."
      )
    )
  }
  invisible(values)
}

ps_balances_deterministically_equal <- function(
    left, right, tolerance = 1e-10) {
  if (!is.data.frame(left) || !is.data.frame(right) ||
      !identical(names(left), names(right)) ||
      nrow(left) != nrow(right)) {
    return(FALSE)
  }
  ordered_left <- left[order(left$covariateId), , drop = FALSE]
  ordered_right <- right[order(right$covariateId), , drop = FALSE]
  rownames(ordered_left) <- NULL
  rownames(ordered_right) <- NULL
  if (!identical(
      ordered_left$covariateId, ordered_right$covariateId
    )) {
    return(FALSE)
  }
  for (column_name in names(ordered_left)) {
    column_left <- ordered_left[[column_name]]
    column_right <- ordered_right[[column_name]]
    if (is.numeric(column_left) && is.numeric(column_right)) {
      if (!identical(class(column_left), class(column_right))) {
        return(FALSE)
      }
      finite_left <- is.finite(column_left)
      finite_right <- is.finite(column_right)
      if (!identical(finite_left, finite_right) ||
          !identical(
            column_left[!finite_left], column_right[!finite_right]
          )) {
        return(FALSE)
      }
      if (any(abs(column_left[finite_left] - column_right[finite_right]) >
          tolerance * pmax(1, abs(column_left[finite_left])))) {
        return(FALSE)
      }
    } else if (!identical(column_left, column_right)) {
      return(FALSE)
    }
  }
  isTRUE(all.equal(
    ordered_left, ordered_right,
    tolerance = tolerance, check.attributes = TRUE
  ))
}

ps_max_abs_finite_smd <- function(balance, column, label) {
  assert_true(
    is.data.frame(balance) && nrow(balance) > 0L &&
      column %in% names(balance),
    paste0(label, ": balance must be a nonempty data.frame with ", column, ".")
  )
  values <- as.numeric(balance[[column]])
  assert_true(
    !any(is.infinite(values)) && any(is.finite(values)),
    paste0(label, ": ", column, " must contain finite values and no infinities.")
  )
  max(abs(values[is.finite(values)]))
}

ps_verify_balance_summary <- function(
    balance, estimates_row, ps_diagnostics, label) {
  before <- ps_max_abs_finite_smd(
    balance, "beforeMatchingStdDiff", label
  )
  after <- ps_max_abs_finite_smd(
    balance, "afterMatchingStdDiff", label
  )
  fields <- c("max_abs_smd_before", "max_abs_smd_after")
  values <- c(before, after)
  for (index in seq_along(fields)) {
    field <- fields[[index]]
    observed <- estimates_row[[field]][[1L]]
    assert_true(
      is.numeric(observed) && length(observed) == 1L &&
        is.finite(observed) &&
        abs(observed - values[[index]]) <= 1e-12 *
          max(1, abs(values[[index]])),
      paste0(label, ": estimate ", field, " must match balance table.")
    )
    if (!is.null(ps_diagnostics)) {
      diag_value <- ps_diagnostics[[field]]
      assert_true(
        is.numeric(diag_value) && length(diag_value) == 1L &&
          is.finite(diag_value) &&
          abs(diag_value - values[[index]]) <= 1e-12 *
            max(1, abs(values[[index]])),
        paste0(
          label, ": ps_diagnostics$", field,
          " must match balance table."
        )
      )
    }
  }
  list(before = before, after = after)
}

ps_verify_stratum_assignments <- function(
    assignments, stratified_population, canonical, label,
    expected_big_ids = c("9007199254740995", "9007199254740997")) {
  assert_true(
    is.data.frame(assignments) &&
      identical(names(assignments), ps_expected_stratum_assignment_columns()),
    paste0(
      label,
      ": stratum_assignments must have the planned 7 columns in order."
    )
  )
  assert_true(
    is.character(assignments$person_id) &&
      !anyNA(assignments$person_id) &&
      !anyDuplicated(assignments$person_id),
    paste0(label, ": stratum_assignments person_id keys must be unique strings.")
  )
  assert_true(
    is.numeric(assignments$row_id) &&
      all(is.finite(assignments$row_id)) &&
      !anyNA(assignments$row_id) &&
      is.integer(assignments$treatment) &&
      all(assignments$treatment %in% c(0L, 1L)) &&
      inherits(assignments$cohort_start_date, "Date") &&
      is.numeric(assignments$propensity_score) &&
      all(is.finite(assignments$propensity_score)) &&
      is.numeric(assignments$preference_score) &&
      all(is.finite(assignments$preference_score)) &&
      is.integer(assignments$stratum_id) &&
      !anyNA(assignments$stratum_id),
    paste0(
      label,
      ": stratum_assignments columns must have the planned types and finite values."
    )
  )
  assert_true(
    identical(
      assignments$person_id,
      assignments$person_id[order(assignments$person_id, method = "radix")]
    ),
    paste0(
      label,
      ": stratum_assignments must be ordered by character person_id."
    )
  )
  assert_true(
    all(expected_big_ids %in% assignments$person_id),
    paste0(
      label,
      ": stratum_assignments must preserve both 64-bit BIGINT person_id keys."
    )
  )
  canonical <- as.data.frame(canonical)
  retained_canonical <- canonical[
    canonical$person_id %in% assignments$person_id,
    ,
    drop = FALSE
  ]
  assert_true(
    all(assignments$person_id %in% canonical$person_id) &&
      setequal(assignments$person_id, retained_canonical$person_id) &&
      nrow(assignments) == nrow(retained_canonical),
    paste0(
      label,
      ": stratum_assignments must have 1:1 parity with the retained canonical subjects."
    )
  )
  canonical_match <- match(
    assignments$person_id, canonical$person_id
  )
  assert_true(
    !anyNA(canonical_match) &&
      identical(
        assignments$treatment,
        as.integer(
          ifelse(
            canonical$cohort_definition_id[canonical_match] == 1L,
            1L, 0L
          )
        )
      ) &&
      identical(
        assignments$cohort_start_date,
        as.Date(canonical$index_date[canonical_match])
      ),
    paste0(
      label,
      ": stratum_assignments treatment and index date must match canonical subjects."
    )
  )
  stratified_population <- as.data.frame(stratified_population)
  assert_true(
    setequal(assignments$row_id, stratified_population$rowId) &&
      nrow(assignments) == nrow(stratified_population),
    paste0(
      label,
      ": stratum_assignments row_id set must match stratified_population."
    )
  )
  population_match <- match(
    assignments$row_id, stratified_population$rowId
  )
  assert_true(
    !anyNA(population_match) &&
      isTRUE(all.equal(
        assignments$propensity_score,
        as.numeric(stratified_population$propensityScore[population_match]),
        tolerance = 0
      )) &&
      isTRUE(all.equal(
        assignments$preference_score,
        as.numeric(stratified_population$preferenceScore[population_match]),
        tolerance = 0
      )) &&
      identical(
        assignments$stratum_id,
        as.integer(stratified_population$stratumId[population_match])
      ) &&
      identical(
        assignments$treatment,
        as.integer(stratified_population$treatment[population_match])
      ),
    paste0(
      label,
      ": stratum_assignments scores, stratum_id and treatment must match stratified_population."
    )
  )
  invisible(TRUE)
}

ps_tidy_estimate_types <- function(estimates) {
  assert_true(
    is.data.frame(estimates) &&
      identical(names(estimates), ps_expected_estimation_columns()),
    "estimates must be a data.frame with the exact planned 17 columns."
  )
  assert_true(
    is.character(estimates$model) &&
      is.character(estimates$status) &&
      is.character(estimates$status_reason) &&
      is.character(estimates$follow_up_mode) &&
      is.integer(estimates$risk_window_start) &&
      all(vapply(
        estimates[c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper",
          "log_hr", "se_log_hr", "max_abs_smd_before",
          "max_abs_smd_after", "equipoise_fraction"
        )],
        is.double, logical(1)
      )) &&
      all(vapply(
        estimates[c(
          "celecoxib_n", "celecoxib_events",
          "comparator_n", "comparator_events"
        )],
        is.integer, logical(1)
      )),
    "estimates columns must use the planned character/integer/double types."
  )
  invisible(TRUE)
}

ps_assert_presence_equal <- function(observed_ids, expected_ids, label) {
  observed <- sort(unique(as.character(observed_ids)))
  expected <- sort(unique(as.character(expected_ids)))
  assert_true(
    identical(observed, expected),
    sprintf(
      "%s: extracted subject set must match pre-index fixture rows (observed %d, expected %d; missing [%s], extra [%s]).",
      label, length(observed), length(expected),
      paste(setdiff(expected, observed), collapse = ", "),
      paste(setdiff(observed, expected), collapse = ", ")
    )
  )
  invisible(TRUE)
}

ps_verify_fixture_design <- function(fixture, label) {
  subjects <- fixture$subjects
  eligible <- subjects$obs_end_offset > 0L
  assert_true(
    sum(eligible) == 180L &&
      sum(!eligible) == 2L &&
      all(as.integer(table(subjects$cohort_definition_id[eligible])) ==
        c(88L, 92L)) &&
      sum(!eligible & subjects$cohort_definition_id == 1L) == 1L &&
      sum(!eligible & subjects$cohort_definition_id == 2L) == 1L &&
      all(c("9007199254740995", "9007199254740997") %in%
        subjects$person_id[eligible]),
    paste0(
      label,
      ": rich fixture must contain 180 eligible subjects (88/92 arms, deliberately unbalanced), two zero-day exits and two BIGINT IDs."
    )
  )
  assert_true(
    all(as.numeric(c("9007199254740995", "9007199254740997")) > 2^53),
    paste0(label, ": BIGINT fixture IDs must exceed 2^53.")
  )
  derived_itt <- fixture$derived_itt
  derived_on <- fixture$derived_on_treatment
  assert_true(
    sum(derived_itt$available_end_offset == 0L) == 2L &&
      sum(derived_on$available_end_offset == 0L) == 2L &&
      max(derived_itt$available_end_offset) == 365L &&
      max(derived_on$available_end_offset) > 365L,
    paste0(
      label,
      ": fixture must have two zero-day exits, ITT cap at 365 and on-treatment follow-up beyond 365."
    )
  )
  itt_events <- derived_itt$recorded_bleed_offset[
    !is.na(derived_itt$recorded_bleed_offset)
  ]
  on_events <- derived_on$recorded_bleed_offset[
    !is.na(derived_on$recorded_bleed_offset)
  ]
  assert_true(
    all(c(1L, 2L) %in% derived_itt$cohort_definition_id[
      !is.na(derived_itt$recorded_gi_bleed_date)
    ]) &&
      all(c(1L, 2L) %in% derived_on$cohort_definition_id[
        !is.na(derived_on$recorded_gi_bleed_date)
      ]) &&
      any(itt_events < 46L) && any(itt_events >= 46L) &&
      anyDuplicated(itt_events) > 0L &&
      any(on_events > 365L),
    paste0(
      label,
      ": fixture events must cover both arms, pre/post day 46, ties, and on-treatment beyond 365 days."
    )
  )
  indices <- stats::setNames(
    as.Date(subjects$index_date), subjects$person_id
  )
  eligible_ids <- subjects$person_id[eligible]
  conditions <- fixture$conditions
  conditions$index_date <- as.Date(
    unname(indices[conditions$person_id])
  )
  has_pre_condition <- vapply(
    ps_proxy_condition_ids,
    function(concept_id) {
      any(
        conditions$person_id %in% eligible_ids &
          conditions$condition_concept_id == concept_id &
          conditions$condition_start_date < conditions$index_date
      )
    },
    logical(1)
  )
  assert_true(
    all(has_pre_condition) &&
      any(
        conditions$person_id %in% eligible_ids &
          conditions$condition_start_date == conditions$index_date
      ) &&
      any(
        conditions$person_id %in% eligible_ids &
          conditions$condition_start_date == conditions$index_date + 5L
      ),
    paste0(
      label,
      ": fixture must contain all 13 pre-index proxy conditions plus day-0/+5 decoys."
    )
  )
  eras <- fixture$condition_eras
  eras$index_date <- as.Date(unname(indices[eras$person_id]))
  assert_true(
    any(
      eras$person_id %in% eligible_ids &
        eras$condition_era_start_date >= eras$index_date - 365L &
        eras$condition_era_start_date <= eras$index_date - 1L &
        eras$condition_era_end_date <= eras$index_date - 1L
    ) &&
      any(
        eras$person_id %in% eligible_ids &
          eras$condition_era_start_date >= eras$index_date
      ),
    paste0(
      label,
      ": condition_era fixture must include pre-index rows and post-index decoys."
    )
  )
  drugs <- fixture$drug_eras
  drugs$index_date <- as.Date(unname(indices[drugs$person_id]))
  all_nsaid <- c(
    ps_nsaid_ingredient_ids, ps_nsaid_descendant_ids,
    ps_custom_nsaid_descendant_id
  )
  assert_true(
    all(vapply(ps_non_nsaid_drug_ids, function(concept_id) {
      any(
        drugs$person_id %in% eligible_ids &
          drugs$drug_concept_id == concept_id &
          drugs$drug_era_start_date < drugs$index_date
      )
    }, logical(1))) &&
      all(vapply(all_nsaid, function(concept_id) {
        any(
          drugs$person_id %in% eligible_ids &
            drugs$drug_concept_id == concept_id &
            drugs$drug_era_start_date < drugs$index_date
        )
      }, logical(1))) &&
      any(
        drugs$person_id %in% eligible_ids &
          drugs$drug_concept_id %in% ps_non_nsaid_drug_ids &
          drugs$drug_era_start_date >= drugs$index_date
      ),
    paste0(
      label,
      ": fixture must have pre-index non-NSAID and study-NSAID drug_era rows plus post decoys."
    )
  )
  measurements <- fixture$measurements
  measurements$index_date <- as.Date(
    unname(indices[measurements$person_id])
  )
  assert_true(
    all(measurements$unit_concept_id > 0L) &&
      all(is.finite(measurements$value_as_number)) &&
      all(vapply(seq_len(nrow(ps_proxy_lab_specs)), function(li) {
        any(
          measurements$person_id %in% eligible_ids &
            measurements$measurement_concept_id ==
              ps_proxy_lab_specs$concept_id[li] &
            measurements$measurement_date < measurements$index_date
        )
      }, logical(1))) &&
      any(measurements$measurement_date == measurements$index_date) &&
      any(measurements$measurement_date == measurements$index_date + 10L),
    paste0(
      label,
      ": fixture must contain all five pre-index labs with units plus day-0/+10 decoys."
    )
  )
  observations <- fixture$observations
  observations$index_date <- as.Date(
    unname(indices[observations$person_id])
  )
  assert_true(
    all(vapply(ps_smoking_value_ids, function(value_id) {
      any(
        observations$person_id %in% eligible_ids &
          observations$observation_concept_id == 43054909L &
          observations$value_as_concept_id == value_id &
          observations$observation_date < observations$index_date
      )
    }, logical(1))) &&
      any(observations$observation_date == observations$index_date) &&
      any(observations$observation_date == observations$index_date + 10L),
    paste0(
      label,
      ": fixture must contain all three pre-index smoking values plus day-0/+10 decoys."
    )
  )
  visits <- fixture$visits
  visits$index_date <- as.Date(unname(indices[visits$person_id]))
  assert_true(
    all(vapply(c(9201L, 9202L), function(concept_id) {
      any(
        visits$person_id %in% eligible_ids &
          visits$visit_concept_id == concept_id &
          visits$visit_start_date < visits$index_date
      )
    }, logical(1))) &&
      any(
        visits$visit_concept_id == 9203L &
          visits$visit_start_date >= visits$index_date
      ) &&
      !any(
        visits$visit_concept_id == 9203L &
          visits$visit_start_date < visits$index_date
      ),
    paste0(
      label,
      ": fixture must contain pre-index visits and post-index visit decoys."
    )
  )
  invisible(TRUE)
}

ps_verify_proxy_extraction <- function(study, fixture, label) {
  cmd <- study$cohort_method_data
  cohorts <- as.data.frame(dplyr::collect(cmd$cohorts))
  covariates <- as.data.frame(dplyr::collect(cmd$covariates))
  covariate_ref <- as.data.frame(dplyr::collect(cmd$covariateRef))
  analysis_ref <- as.data.frame(dplyr::collect(cmd$analysisRef))
  population <- as.data.frame(study$population)
  assert_true(
    is.data.frame(cohorts) && is.data.frame(covariates) &&
      is.data.frame(covariate_ref) && is.data.frame(analysis_ref) &&
      nrow(population) == 180L,
    paste0(label, ": extraction must return standard CohortMethodData tables.")
  )
  cohort_map <- stats::setNames(
    as.character(cohorts$personId), as.character(cohorts$rowId)
  )
  pop_person <- unname(cohort_map[as.character(population$rowId)])
  assert_true(
    !anyNA(pop_person) && !anyDuplicated(pop_person),
    paste0(label, ": every retained population rowId must map to one personId.")
  )
  extracted <- covariates[
    covariates$rowId %in% population$rowId,
    ,
    drop = FALSE
  ]
  extracted$person_id <- unname(
    cohort_map[as.character(extracted$rowId)]
  )
  assert_true(
    !anyNA(extracted$person_id),
    paste0(label, ": every extracted covariate row must map to a personId.")
  )
  assert_true(
    isTRUE(assert_no_instrument_or_exposure_covariates(cmd)),
    paste0(
      label,
      ": extracted cohort_method_data must pass the forbidden-covariate guard."
    )
  )
  expected_analysis_ids <- c(
    1L, 2L, 3L, 101L, 401L, 701L, 706L, 805L, 905L, 920L, 923L, 990L
  )
  assert_true(
    all(expected_analysis_ids %in% analysis_ref$analysisId) &&
      !any(analysis_ref$analysisId %in%
        c(9L, 10L, 12L, 205L, 213L, 405L, 413L)) &&
      !any(grepl(
        "care[[:space:]_-]*site|provider",
        analysis_ref$domainId, ignore.case = TRUE
      )) &&
      !any(grepl(
        "care[[:space:]_-]*site|provider",
        analysis_ref$analysisName, ignore.case = TRUE
      )) &&
      !any(grepl(
        "care[[:space:]_-]*site|provider|celecoxib|diclofenac|naproxen|ibuprofen",
        covariate_ref$covariateName, ignore.case = TRUE
      )),
    paste0(
      label,
      ": extracted analysisRef/covariateRef must contain all proxy families and no forbidden rows."
    )
  )
  assert_true(
    !anyDuplicated(covariate_ref$covariateId),
    paste0(label, ": covariateRef covariateId values must be unique.")
  )
  indices <- stats::setNames(
    as.Date(fixture$subjects$index_date), fixture$subjects$person_id
  )
  # Proxy conditions (analysis 101).
  conditions <- fixture$conditions
  conditions$index_date <- as.Date(
    unname(indices[conditions$person_id])
  )
  pre_conditions <- conditions[
    conditions$person_id %in% pop_person &
      conditions$condition_concept_id != 0L &
      conditions$condition_start_date < conditions$index_date,
    ,
    drop = FALSE
  ]
  assert_true(
    setequal(
      unique(covariate_ref$conceptId[covariate_ref$analysisId == 101L]),
      ps_proxy_condition_ids
    ),
    paste0(
      label,
      ": analysis 101 must extract exactly the 13 curated proxy conditions."
    )
  )
  for (concept_id in ps_proxy_condition_ids) {
    covariate_id <- concept_id * 1000 + 101
    ps_assert_presence_equal(
      extracted$person_id[extracted$covariateId == covariate_id],
      pre_conditions$person_id[
        pre_conditions$condition_concept_id == concept_id
      ],
      sprintf(
        "%s: analysis 101 condition concept %s", label, concept_id
      )
    )
  }
  assert_true(
    sum(extracted$covariateId %in% covariate_ref$covariateId[
      covariate_ref$analysisId == 101L
    ]) == nrow(pre_conditions),
    paste0(
      label,
      ": day-0 and post-index condition decoys must not be extracted."
    )
  )
  # Prior non-NSAID drugs (analysis 401) and study NSAID exclusion.
  drugs <- fixture$drug_eras
  drugs$index_date <- as.Date(unname(indices[drugs$person_id]))
  pre_drugs <- drugs[
    drugs$person_id %in% pop_person &
      drugs$drug_concept_id != 0L &
      drugs$drug_era_start_date < drugs$index_date,
    ,
    drop = FALSE
  ]
  assert_true(
    setequal(
      unique(covariate_ref$conceptId[covariate_ref$analysisId == 401L]),
      ps_non_nsaid_drug_ids
    ),
    paste0(
      label,
      ": analysis 401 must extract exactly the four non-NSAID prior drugs."
    )
  )
  for (concept_id in ps_non_nsaid_drug_ids) {
    covariate_id <- concept_id * 1000 + 401
    ps_assert_presence_equal(
      extracted$person_id[extracted$covariateId == covariate_id],
      pre_drugs$person_id[pre_drugs$drug_concept_id == concept_id],
      sprintf("%s: analysis 401 drug concept %s", label, concept_id)
    )
  }
  nsaid_pool <- c(
    ps_nsaid_ingredient_ids, ps_nsaid_descendant_ids,
    ps_custom_nsaid_descendant_id
  )
  for (concept_id in nsaid_pool) {
    assert_true(
      any(
        pre_drugs$drug_concept_id == concept_id &
          pre_drugs$person_id %in% pop_person
      ),
      paste0(
        label,
        ": retained fixture must contain pre-index study NSAID rows for concept ",
        concept_id, "."
      )
    )
    assert_true(
      !any(covariate_ref$conceptId == concept_id) &&
        !any(covariate_ref$covariateId == concept_id * 1000 + 401) &&
        !any(extracted$covariateId == concept_id * 1000 + 401),
      paste0(
        label,
        ": study NSAID concept ",
        concept_id,
        " must be excluded from extracted covariates."
      )
    )
  }
  # Measurements presence (701) and value (706).
  measurements <- fixture$measurements
  measurements$index_date <- as.Date(
    unname(indices[measurements$person_id])
  )
  pre_measurements <- measurements[
    measurements$person_id %in% pop_person &
      measurements$measurement_date < measurements$index_date,
    ,
    drop = FALSE
  ]
  window_measurements <- pre_measurements[
    pre_measurements$measurement_date >=
      pre_measurements$index_date - 365L,
    ,
    drop = FALSE
  ]
  ordered_measurements <- window_measurements[
    order(
      window_measurements$person_id,
      window_measurements$measurement_concept_id,
      -as.integer(window_measurements$measurement_date)
    ),
    ,
    drop = FALSE
  ]
  latest_measurements <- ordered_measurements[
    !duplicated(ordered_measurements[c(
      "person_id", "measurement_concept_id"
    )]),
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(covariate_ref[covariate_ref$analysisId == 706L, , drop = FALSE]) ==
      5L &&
      setequal(
        unique(covariate_ref$conceptId[covariate_ref$analysisId == 701L]),
        ps_proxy_lab_specs$concept_id
      ) &&
      setequal(
        unique(covariate_ref$conceptId[covariate_ref$analysisId == 706L]),
        ps_proxy_lab_specs$concept_id
      ),
    paste0(
      label,
      ": analyses 701 and 706 must extract all five curated labs once each."
    )
  )
  for (lab_index in seq_len(nrow(ps_proxy_lab_specs))) {
    lab <- ps_proxy_lab_specs[lab_index, , drop = FALSE]
    presence_id <- lab$concept_id * 1000 + 701
    ps_assert_presence_equal(
      extracted$person_id[extracted$covariateId == presence_id],
      pre_measurements$person_id[
        pre_measurements$measurement_concept_id == lab$concept_id
      ],
      sprintf(
        "%s: analysis 701 lab concept %s", label, lab$concept_id
      )
    )
    value_id <- lab$concept_id * 1000000 +
      (lab$unit_concept_id - floor(lab$unit_concept_id / 1000) * 1000) *
        1000 + 706
    expected_values <- latest_measurements[
      latest_measurements$measurement_concept_id == lab$concept_id,
      ,
      drop = FALSE
    ]
    observed_values <- extracted[
      extracted$covariateId == value_id,
      ,
      drop = FALSE
    ]
    ps_assert_presence_equal(
      observed_values$person_id,
      expected_values$person_id,
      sprintf(
        "%s: analysis 706 lab concept %s", label, lab$concept_id
      )
    )
    matched_values <- expected_values$value_as_number[
      match(observed_values$person_id, expected_values$person_id)
    ]
    assert_true(
      all(abs(observed_values$covariateValue - matched_values) <= 1e-8),
      sprintf(
        "%s: analysis 706 latest pre-index lab values must match fixture for concept %s.",
        label, lab$concept_id
      )
    )
  }
  expected_measurement_pairs <- unique(pre_measurements[c(
    "person_id", "measurement_concept_id"
  )])
  assert_true(
    sum(extracted$covariateId %in% covariate_ref$covariateId[
      covariate_ref$analysisId == 701L
    ]) == nrow(expected_measurement_pairs),
    paste0(
      label,
      ": day-0/+10 measurement decoys must not be extracted into 701."
    )
  )
  # Observation smoking values (analysis 805).
  obs_ref <- covariate_ref[
    covariate_ref$analysisId == 805L,
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(obs_ref) == 3L &&
      all(obs_ref$conceptId == 43054909L) &&
      all(vapply(ps_smoking_value_names, function(value_name) {
        sum(grepl(value_name, obs_ref$covariateName, fixed = TRUE)) == 1L
      }, logical(1))),
    paste0(
      label,
      ": analysis 805 must extract exactly the three smoking value categories."
    )
  )
  observations <- fixture$observations
  observations$index_date <- as.Date(
    unname(indices[observations$person_id])
  )
  pre_observations <- observations[
    observations$person_id %in% pop_person &
      observations$observation_concept_id == 43054909L &
      observations$observation_date < observations$index_date,
    ,
    drop = FALSE
  ]
  for (value_index in seq_along(ps_smoking_value_ids)) {
    value_id <- ps_smoking_value_ids[value_index]
    value_name <- ps_smoking_value_names[value_index]
    matched_ref <- obs_ref[
      grepl(value_name, obs_ref$covariateName, fixed = TRUE),
      ,
      drop = FALSE
    ]
    assert_true(
      nrow(matched_ref) == 1L,
      paste0(label, ": one analysis 805 row must map to ", value_name, ".")
    )
    ps_assert_presence_equal(
      extracted$person_id[
        extracted$covariateId == matched_ref$covariateId[[1L]]
      ],
      pre_observations$person_id[
        pre_observations$value_as_concept_id == value_id
      ],
      sprintf(
        "%s: analysis 805 smoking value %s", label, value_id
      )
    )
  }
  assert_true(
    sum(extracted$covariateId %in% obs_ref$covariateId) ==
      nrow(pre_observations),
    paste0(
      label,
      ": day-0/+10 observation decoys must not be extracted."
    )
  )
  # Distinct condition count (analysis 905).
  eras <- fixture$condition_eras
  eras$index_date <- as.Date(unname(indices[eras$person_id]))
  active_eras <- eras[
    eras$person_id %in% pop_person &
      eras$condition_concept_id != 0L &
      eras$condition_era_start_date < eras$index_date &
      eras$condition_era_end_date >= eras$index_date - 365L,
    ,
    drop = FALSE
  ]
  active_era_pairs <- unique(active_eras[c(
    "person_id", "condition_concept_id"
  )])
  expected_era_counts <- as.integer(table(factor(
    active_era_pairs$person_id, levels = pop_person
  )))
  names(expected_era_counts) <- pop_person
  era_covariates <- extracted[
    extracted$covariateId == 1905,
    ,
    drop = FALSE
  ]
  assert_true(
    !anyDuplicated(era_covariates$person_id),
    paste0(label, ": analysis 905 must have at most one row per subject.")
  )
  for (person_id in pop_person) {
    expected_count <- expected_era_counts[[person_id]]
    observed_rows <- era_covariates$covariateValue[
      era_covariates$person_id == person_id
    ]
    if (expected_count > 0L) {
      assert_true(
        length(observed_rows) == 1L &&
          abs(observed_rows[[1L]] - expected_count) <= 1e-8,
        sprintf(
          "%s: analysis 905 expected %d pre-index condition_era concepts for %s, observed [%s].",
          label, expected_count, person_id,
          paste(observed_rows, collapse = ", ")
        )
      )
    } else {
      assert_true(
        length(observed_rows) == 0L || observed_rows[[1L]] == 0,
        sprintf(
          "%s: analysis 905 must not include post-index-only condition_era rows for %s.",
          label, person_id
        )
      )
    }
  }
  # Visit counts (920) and visit concept counts (923).
  visits <- fixture$visits
  visits$index_date <- as.Date(unname(indices[visits$person_id]))
  pre_visits <- visits[
    visits$person_id %in% pop_person &
      visits$visit_concept_id != 0L &
      visits$visit_start_date < visits$index_date &
      visits$visit_end_date >= visits$index_date - 365L,
    ,
    drop = FALSE
  ]
  observed_visit_rows <- extracted[
    extracted$covariateId == 1920,
    ,
    drop = FALSE
  ]
  assert_true(
    !anyDuplicated(observed_visit_rows$person_id),
    paste0(label, ": analysis 920 must have at most one row per subject.")
  )
  for (person_id in pop_person) {
    expected_count <- sum(pre_visits$person_id == person_id)
    observed_rows <- observed_visit_rows$covariateValue[
      observed_visit_rows$person_id == person_id
    ]
    if (expected_count > 0L) {
      assert_true(
        length(observed_rows) == 1L &&
          abs(observed_rows[[1L]] - expected_count) <= 1e-8,
        sprintf(
          "%s: analysis 920 expected %d pre-index visits for %s, observed [%s].",
          label, expected_count, person_id,
          paste(observed_rows, collapse = ", ")
        )
      )
    } else {
      assert_true(
        length(observed_rows) == 0L || observed_rows[[1L]] == 0,
        sprintf(
          "%s: analysis 920 must not count post-index visits for %s.",
          label, person_id
        )
      )
    }
  }
  visit_ref <- covariate_ref[
    covariate_ref$analysisId == 923L,
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(visit_ref) == 2L &&
      setequal(
        visit_ref$covariateId,
        c(9201L * 1000 + 923, 9202L * 1000 + 923)
      ) &&
      !any(grepl("Emergency", covariate_ref$covariateName, ignore.case = TRUE)),
    paste0(
      label,
      ": analysis 923 must extract only pre-index visit concepts 9201/9202."
    )
  )
  for (concept_id in c(9201L, 9202L)) {
    covariate_id <- concept_id * 1000 + 923
    expected_counts <- table(factor(
      pre_visits$person_id[
        pre_visits$visit_concept_id == concept_id
      ],
      levels = pop_person
    ))
    observed_rows <- extracted[
      extracted$covariateId == covariate_id,
      ,
      drop = FALSE
    ]
    ps_assert_presence_equal(
      observed_rows$person_id,
      names(expected_counts)[expected_counts > 0L],
      sprintf(
        "%s: analysis 923 visit concept %s", label, concept_id
      )
    )
    matched_counts <- as.integer(expected_counts[observed_rows$person_id])
    assert_true(
      all(abs(observed_rows$covariateValue - matched_counts) <= 1e-8),
      sprintf(
        "%s: analysis 923 counts must match pre-index visits for concept %s.",
        label, concept_id
      )
    )
  }
  # Demographics and Stage 2 DAG covariates.
  gender_ref <- covariate_ref[
    covariate_ref$analysisId == 1L,
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(gender_ref) == 2L &&
      setequal(gender_ref$conceptId, c(8507L, 8532L)) &&
      all(c(1002, 1990, 2990, 3990, 4990) %in%
        covariate_ref$covariateId),
    paste0(
      label,
      ": demographics and the five Stage 2 DAG covariates must be present."
    )
  )
  for (gender_id in c(8507L, 8532L)) {
    gender_covariate <- gender_id * 1000 + 1
    expected_ids <- fixture$subjects$person_id[
      fixture$subjects$person_id %in% pop_person &
        fixture$subjects$gender_concept_id == gender_id
    ]
    ps_assert_presence_equal(
      extracted$person_id[extracted$covariateId == gender_covariate],
      expected_ids,
      sprintf("%s: gender covariate %s", label, gender_id)
    )
  }
  age_group_rows <- extracted[
    extracted$covariateId %in% covariate_ref$covariateId[
      covariate_ref$analysisId == 3L
    ],
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(age_group_rows) == nrow(population) &&
      !anyDuplicated(age_group_rows$rowId),
    paste0(
      label,
      ": every retained subject must have exactly one age-group covariate."
    )
  )
  invisible(TRUE)
}

ps_verify_unestimable_matched_row <- function(
    row, diagnostics, label, expected_reason_pattern = NULL) {
  assert_true(
    is.data.frame(row) && nrow(row) == 1L &&
      identical(row$model[[1L]], "PS-matched") &&
      identical(row$status[[1L]], "UNESTIMABLE") &&
      is.character(row$status_reason[[1L]]) &&
      length(row$status_reason[[1L]]) == 1L &&
      !is.na(row$status_reason[[1L]]) &&
      nzchar(trimws(row$status_reason[[1L]])),
    paste0(
      label,
      ": UNESTIMABLE PS-matched row must have a nonempty status_reason."
    )
  )
  for (field in c(
      "hazard_ratio", "ci_95_lower", "ci_95_upper",
      "log_hr", "se_log_hr")) {
    value <- row[[field]][[1L]]
    assert_true(
      is.double(value) && length(value) == 1L && is.na(value),
      paste0(
        label, ": UNESTIMABLE PS-matched ", field, " must be NA_real_."
      )
    )
  }
  assert_true(
    is.list(diagnostics) &&
      identical(diagnostics$status, "UNESTIMABLE") &&
      is.character(diagnostics$reason) &&
      length(diagnostics$reason) == 1L &&
      !is.na(diagnostics$reason) &&
      nzchar(trimws(diagnostics$reason)) &&
      identical(diagnostics$reason, row$status_reason[[1L]]),
    paste0(
      label,
      ": matched_diagnostics must carry UNESTIMABLE status and matching reason."
    )
  )
  if (!is.null(expected_reason_pattern)) {
    assert_true(
      grepl(
        expected_reason_pattern, diagnostics$reason, ignore.case = TRUE
      ),
      sprintf(
        "%s: matched reason '%s' must match '%s'.",
        label, diagnostics$reason, expected_reason_pattern
      )
    )
  }
  assert_true(
    is.character(diagnostics$raw_outcome_model_status) &&
      length(diagnostics$raw_outcome_model_status) == 1L,
    paste0(
      label,
      ": raw_outcome_model_status must be a length-one character value."
    )
  )
  matched_population <- diagnostics$matched_population
  balance_matched <- diagnostics$balance_matched
  if (!is.null(matched_population)) {
    assert_true(
      is.data.frame(matched_population),
      paste0(label, ": matched_population must be a data.frame or NULL.")
    )
    n_cel <- sum(as.integer(matched_population$treatment) == 1L)
    n_comp <- sum(as.integer(matched_population$treatment) == 0L)
    ev_cel <- sum(
      as.integer(matched_population$treatment) == 1L &
        as.integer(matched_population$outcomeCount) == 1L
    )
    ev_comp <- sum(
      as.integer(matched_population$treatment) == 0L &
        as.integer(matched_population$outcomeCount) == 1L
    )
    n_strata <- length(unique(matched_population$stratumId))
  } else {
    n_cel <- 0L
    n_comp <- 0L
    ev_cel <- 0L
    ev_comp <- 0L
    n_strata <- 0L
  }
  expected_diag_counts <- c(
    n_matched_celecoxib = n_cel,
    n_matched_comparator = n_comp,
    n_events_celecoxib = ev_cel,
    n_events_comparator = ev_comp,
    n_matched_strata = n_strata
  )
  for (field in names(expected_diag_counts)) {
    value <- diagnostics[[field]]
    assert_true(
      is.integer(value) && length(value) == 1L &&
        value == as.integer(expected_diag_counts[[field]]),
      sprintf(
        "%s: matched_diagnostics$%s must be observed count %d.",
        label, field, as.integer(expected_diag_counts[[field]])
      )
    )
  }
  expected_row_counts <- c(
    celecoxib_n = n_cel,
    celecoxib_events = ev_cel,
    comparator_n = n_comp,
    comparator_events = ev_comp
  )
  for (field in names(expected_row_counts)) {
    value <- row[[field]][[1L]]
    assert_true(
      is.integer(value) && length(value) == 1L &&
        value == as.integer(expected_row_counts[[field]]),
      sprintf(
        "%s: UNESTIMABLE row %s must preserve observed count %d.",
        label, field, as.integer(expected_row_counts[[field]])
      )
    )
  }
  if (!is.null(balance_matched)) {
    assert_true(
      is.data.frame(balance_matched) && nrow(balance_matched) > 0L,
      paste0(label, ": balance_matched must be a nonempty data.frame.")
    )
    before <- ps_max_abs_finite_smd(
      balance_matched, "beforeMatchingStdDiff", label
    )
    after <- ps_max_abs_finite_smd(
      balance_matched, "afterMatchingStdDiff", label
    )
    for (pair in list(
        list(field = "max_abs_smd_before", expected = before),
        list(field = "max_abs_smd_after", expected = after))) {
      row_value <- row[[pair$field]][[1L]]
      diag_value <- diagnostics[[pair$field]]
      assert_true(
        is.double(row_value) && length(row_value) == 1L &&
          is.finite(row_value) &&
          is.double(diag_value) && length(diag_value) == 1L &&
          is.finite(diag_value) &&
          abs(row_value - pair$expected) <= 1e-12 *
            max(1, abs(pair$expected)) &&
          abs(diag_value - pair$expected) <= 1e-12 *
            max(1, abs(pair$expected)),
        sprintf(
          "%s: %s must preserve matched balance SMD.",
          label, pair$field
        )
      )
    }
  } else {
    for (field in c("max_abs_smd_before", "max_abs_smd_after")) {
      assert_true(
        is.double(row[[field]][[1L]]) && length(row[[field]][[1L]]) == 1L &&
          is.na(row[[field]][[1L]]) &&
          is.double(diagnostics[[field]]) &&
          length(diagnostics[[field]]) == 1L &&
          is.na(diagnostics[[field]]),
        sprintf(
          "%s: %s must be NA_real_ when matched balance is unavailable.",
          label, field
        )
      )
    }
  }
  invisible(TRUE)
}

ps_verify_matched_diagnostics <- function(
    result, study, fixture, label, expected_status = NULL) {
  diagnostics <- result$matched_diagnostics
  expected_fields <- c(
    "status", "reason", "n_matched_celecoxib", "n_matched_comparator",
    "n_events_celecoxib", "n_events_comparator", "n_matched_strata",
    "max_abs_smd_before", "max_abs_smd_after", "matched_population",
    "balance_matched", "raw_outcome_model_status"
  )
  assert_true(
    is.list(diagnostics) && all(expected_fields %in% names(diagnostics)),
    paste0(
      label,
      ": matched_diagnostics must contain the planned diagnostic fields."
    )
  )
  if (!is.null(expected_status)) {
    assert_true(
      identical(diagnostics$status, expected_status),
      sprintf(
        "%s: matched_diagnostics$status must be '%s'; observed '%s'.",
        label, expected_status, as.character(diagnostics$status)
      )
    )
  }
  estimates <- result$estimates
  matched_rows <- estimates[estimates$model == "PS-matched", , drop = FALSE]
  primary_row <- estimates[estimates$model == "PS-stratified", , drop = FALSE]
  if (identical(diagnostics$status, "NOT_REQUESTED")) {
    assert_true(
      nrow(matched_rows) == 0L &&
        is.null(result$matched_model) &&
        identical(diagnostics$reason, "include_matched = FALSE") &&
        is.na(diagnostics$n_matched_celecoxib) &&
        is.integer(diagnostics$n_matched_celecoxib) &&
        is.na(diagnostics$n_matched_comparator) &&
        is.integer(diagnostics$n_matched_comparator) &&
        is.na(diagnostics$n_events_celecoxib) &&
        is.integer(diagnostics$n_events_celecoxib) &&
        is.na(diagnostics$n_events_comparator) &&
        is.integer(diagnostics$n_events_comparator) &&
        is.na(diagnostics$n_matched_strata) &&
        is.integer(diagnostics$n_matched_strata) &&
        is.na(diagnostics$max_abs_smd_before) &&
        is.double(diagnostics$max_abs_smd_before) &&
        is.na(diagnostics$max_abs_smd_after) &&
        is.double(diagnostics$max_abs_smd_after) &&
        is.null(diagnostics$matched_population) &&
        is.null(diagnostics$balance_matched) &&
        is.na(diagnostics$raw_outcome_model_status) &&
        is.character(diagnostics$raw_outcome_model_status) &&
        nrow(primary_row) == 1L &&
        identical(primary_row$status[[1L]], "OK"),
      paste0(
        label,
        ": include_matched = FALSE must omit PS-matched and report NOT_REQUESTED."
      )
    )
    return(invisible(TRUE))
  }
  assert_true(
    nrow(matched_rows) == 1L,
    paste0(
      label,
      ": include_matched = TRUE must emit one PS-matched estimate row."
    )
  )
  matched_row <- matched_rows[1L, , drop = FALSE]
  if (identical(diagnostics$status, "OK")) {
    assert_true(
      is.null(diagnostics$reason) ||
        (is.character(diagnostics$reason) &&
          length(diagnostics$reason) == 1L &&
          is.na(diagnostics$reason)),
      paste0(label, ": OK matched_diagnostics$reason must be NA_character_.")
    )
    assert_true(
      inherits(result$matched_model, "OutcomeModel") &&
        identical(diagnostics$raw_outcome_model_status, "OK") &&
        is.data.frame(diagnostics$matched_population) &&
        is.data.frame(diagnostics$balance_matched),
      paste0(
        label,
        ": OK matching must return matched_model, matched_population and balance_matched."
      )
    )
    matched_population <- diagnostics$matched_population
    matched_balance <- diagnostics$balance_matched
    assert_true(
      identical(matched_row$status[[1L]], "OK") &&
        identical(matched_row$model[[1L]], "PS-matched") &&
        identical(matched_row$follow_up_mode[[1L]], study$follow_up_mode) &&
        identical(
          as.integer(matched_row$risk_window_start[[1L]]),
          as.integer(study$risk_window_start)
        ),
      paste0(
        label,
        ": OK PS-matched row must carry status OK and requested metadata."
      )
    )
    matched_smd <- ps_verify_balance_summary(
      matched_balance, matched_row, NULL, label
    )
    for (pair in list(
        list(field = "max_abs_smd_before", expected = matched_smd$before),
        list(field = "max_abs_smd_after", expected = matched_smd$after))) {
      diag_value <- diagnostics[[pair$field]]
      assert_true(
        is.double(diag_value) && length(diag_value) == 1L &&
          is.finite(diag_value) &&
          abs(diag_value - pair$expected) <= 1e-12 *
            max(1, abs(pair$expected)),
        sprintf(
          "%s: matched_diagnostics$%s must match balance_matched.",
          label, pair$field
        )
      )
    }
    expected_counts <- c(
      n_matched_celecoxib = sum(
        as.integer(matched_population$treatment) == 1L
      ),
      n_matched_comparator = sum(
        as.integer(matched_population$treatment) == 0L
      ),
      n_events_celecoxib = sum(
        as.integer(matched_population$treatment) == 1L &
          as.integer(matched_population$outcomeCount) == 1L
      ),
      n_events_comparator = sum(
        as.integer(matched_population$treatment) == 0L &
          as.integer(matched_population$outcomeCount) == 1L
      ),
      n_matched_strata = length(unique(matched_population$stratumId))
    )
    for (field in names(expected_counts)) {
      value <- diagnostics[[field]]
      assert_true(
        is.integer(value) && length(value) == 1L &&
          value == as.integer(expected_counts[[field]]),
        sprintf(
          "%s: matched_diagnostics$%s must match matched population.",
          label, field
        )
      )
    }
    reference <- ps_fit_independent_stratified_reference(
      matched_population, paste0(label, " matched")
    )
    ps_verify_cause_specific_row(
      row = matched_row,
      model = result$matched_model,
      population = matched_population,
      reference = reference,
      follow_up_mode = study$follow_up_mode,
      risk_window_start = study$risk_window_start,
      label = paste0(label, " PS-matched")
    )
  } else if (identical(diagnostics$status, "UNESTIMABLE")) {
    assert_true(
      is.null(result$matched_model),
      paste0(
        label,
        ": UNESTIMABLE matching must set matched_model to NULL."
      )
    )
    ps_verify_unestimable_matched_row(
      row = matched_row, diagnostics = diagnostics, label = label
    )
  } else {
    stop(
      paste0(
        label,
        ": unexpected matched_diagnostics$status '",
        as.character(diagnostics$status), "'."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

ps_verify_fit_result <- function(
    result, study, fixture, expected_mode, expected_risk, label,
    expected_strata = 5L, include_matched = TRUE,
    min_auc = 0.5, max_auc = 0.99, check_assignments = TRUE,
    expected_matched_status = NULL, require_all_strata_events = TRUE) {
  assert_true(
    is.list(result) && identical(names(result), ps_expected_result_names()),
    paste0(
      label,
      ": fit_nsaid_ps_proxy_models() must return the exact 9-field result list."
    )
  )
  assert_true(
    !contains_live_handle(result),
    paste0(
      label,
      ": fit_nsaid_ps_proxy_models() result must contain no live DB/Andromeda handles."
    )
  )
  assert_true(
    isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)),
    paste0(
      label,
      ": fitting must not close the borrowed cohort_method_data handle."
    )
  )
  estimates <- result$estimates
  ps_tidy_estimate_types(estimates)
  assert_true(
    nrow(estimates) == if (include_matched) 2L else 1L &&
      identical(
        estimates$model,
        if (include_matched) c("PS-stratified", "PS-matched") else
          "PS-stratified"
      ) &&
      all(estimates$follow_up_mode == expected_mode) &&
      all(estimates$risk_window_start == as.integer(expected_risk)),
    paste0(
      label,
      ": estimates must have the requested rows, modes and risk windows."
    )
  )

  ps <- result$ps
  population <- as.data.frame(study$population)
  assert_true(
    is.data.frame(ps) &&
      nrow(ps) == nrow(population) &&
      setequal(ps$rowId, population$rowId) &&
      !anyDuplicated(ps$rowId) &&
      is.numeric(ps$propensityScore) &&
      is.numeric(ps$preferenceScore) &&
      all(is.finite(ps$propensityScore)) &&
      all(is.finite(ps$preferenceScore)) &&
      all(ps$propensityScore >= 0 & ps$propensityScore <= 1) &&
      all(ps$preferenceScore >= 0 & ps$preferenceScore <= 1),
    paste0(
      label,
      ": ps must contain finite propensity and preference scores in [0, 1] for every subject."
    )
  )
  metadata <- attr(ps, "metaData")
  assert_true(
    is.list(metadata) && identical(metadata$psError, "OK"),
    paste0(label, ": ps metadata must report psError == 'OK'.")
  )
  ps_diagnostics <- result$ps_diagnostics
  expected_diag_names <- c(
    "follow_up_mode", "risk_window_start", "seed", "ps_auc",
    "equipoise_fraction", "number_of_strata_requested",
    "number_of_strata_created", "n_covariates_extracted",
    "n_nonzero_ps_coefficients", "ps_prior_variance",
    "max_abs_smd_before", "max_abs_smd_after"
  )
  assert_true(
    is.list(ps_diagnostics) &&
      all(expected_diag_names %in% names(ps_diagnostics)) &&
      identical(ps_diagnostics$follow_up_mode, expected_mode) &&
      identical(
        as.integer(ps_diagnostics$risk_window_start),
        as.integer(expected_risk)
      ) &&
      is.integer(ps_diagnostics$number_of_strata_requested) &&
      ps_diagnostics$number_of_strata_requested ==
        as.integer(expected_strata) &&
      is.integer(ps_diagnostics$number_of_strata_created) &&
      ps_diagnostics$number_of_strata_created >= 2L &&
      is.integer(ps_diagnostics$seed) &&
      ps_diagnostics$seed == 42L,
    paste0(
      label,
      ": ps_diagnostics must carry planned fields and requested metadata."
    )
  )
  ps_auc <- as.double(CohortMethod::computePsAuc(ps))
  equipoise <- as.double(CohortMethod::computeEquipoise(
    ps, equipoiseBounds = c(0.3, 0.7)
  ))
  assert_true(
    is.finite(ps_auc) && ps_auc >= 0 && ps_auc <= 1 &&
      ps_auc > min_auc && ps_auc < max_auc &&
      is.finite(equipoise) && equipoise >= 0 && equipoise <= 1 &&
      abs(as.numeric(ps_diagnostics$ps_auc) - ps_auc) <= 1e-12 &&
      abs(as.numeric(ps_diagnostics$equipoise_fraction) - equipoise) <=
        1e-12,
    sprintf(
      "%s: ps_auc (%.6g, required (%.3g, %.3g)) and equipoise_fraction (%.6g) must match CohortMethod recomputation.",
      label, ps_auc, min_auc, max_auc, equipoise
    )
  )
  primary_equipoise <- estimates$equipoise_fraction[
    estimates$model == "PS-stratified"
  ]
  assert_true(
    is.finite(primary_equipoise) &&
      abs(primary_equipoise - equipoise) <= 1e-12,
    paste0(
      label,
      ": PS-stratified equipoise_fraction must match computeEquipoise()."
    )
  )
  covariates_table <- as.data.frame(dplyr::collect(
    study$cohort_method_data$covariates
  ))
  expected_covariate_count <- length(unique(covariates_table$covariateId[
    covariates_table$rowId %in% population$rowId
  ]))
  assert_true(
    is.integer(ps_diagnostics$n_covariates_extracted) &&
      ps_diagnostics$n_covariates_extracted ==
        as.integer(expected_covariate_count) &&
      expected_covariate_count > 0L,
    paste0(
      label,
      ": ps_diagnostics$n_covariates_extracted must match population covariates."
    )
  )
  assert_true(
    is.integer(ps_diagnostics$n_nonzero_ps_coefficients) &&
      ps_diagnostics$n_nonzero_ps_coefficients >= 0L &&
      is.double(ps_diagnostics$ps_prior_variance) &&
      is.finite(ps_diagnostics$ps_prior_variance) &&
      ps_diagnostics$ps_prior_variance > 0,
    paste0(
      label,
      ": ps_diagnostics coefficient and prior variance fields must be valid."
    )
  )
  if (!is.null(metadata$psModelPriorVariance)) {
    assert_true(
      abs(
        as.numeric(metadata$psModelPriorVariance) -
          as.numeric(ps_diagnostics$ps_prior_variance)
      ) <= 1e-12 * max(1, as.numeric(ps_diagnostics$ps_prior_variance)),
      paste0(
        label,
        ": ps_diagnostics$ps_prior_variance must match ps metadata."
      )
    )
  }
  if (!is.null(metadata$psModelCoef)) {
    coefficients <- as.numeric(metadata$psModelCoef)
    coefficient_names <- names(metadata$psModelCoef)
    intercept_index <- if (!is.null(coefficient_names) &&
        any(grepl(
          "intercept", coefficient_names, ignore.case = TRUE
        ))) {
      which(grepl("intercept", coefficient_names, ignore.case = TRUE))[[1L]]
    } else {
      1L
    }
    nonzero <- if (length(coefficients) > 1L) {
      sum(coefficients[-intercept_index] != 0)
    } else {
      0L
    }
    assert_true(
      ps_diagnostics$n_nonzero_ps_coefficients == as.integer(nonzero),
      paste0(
        label,
        ": ps_diagnostics$n_nonzero_ps_coefficients must match psModelCoef."
      )
    )
  }

  stratified_population <- as.data.frame(result$stratified_population)
  assert_true(
    is.data.frame(stratified_population) &&
      nrow(stratified_population) == nrow(ps) &&
      setequal(stratified_population$rowId, ps$rowId) &&
      !anyDuplicated(stratified_population$rowId) &&
      !is.null(attr(result$stratified_population, "metaData")) &&
      !is.null(attr(result$stratified_population, "strata")) &&
      is.integer(stratified_population$stratumId) &&
      !anyNA(stratified_population$stratumId) &&
      all(is.finite(stratified_population$stratumId)),
    paste0(
      label,
      ": stratified_population must retain metadata/strata and integer stratumId."
    )
  )
  n_strata_created <- length(unique(stratified_population$stratumId))
  assert_true(
    n_strata_created == as.integer(expected_strata) &&
      ps_diagnostics$number_of_strata_created == as.integer(n_strata_created),
    sprintf(
      "%s: expected %d PS strata, observed %d.",
      label, as.integer(expected_strata), n_strata_created
    )
  )
  if (isTRUE(require_all_strata_events) && !is.null(expected_strata) &&
      expected_strata == 5L && identical(fixture$profile, "rich")) {
    strata_summary <- lapply(
      split(stratified_population, stratified_population$stratumId),
      function(part) {
        list(
          both_arms = length(unique(part$treatment)) == 2L,
          events = sum(as.integer(part$outcomeCount) == 1L)
        )
      }
    )
    assert_true(
      all(vapply(strata_summary, function(summary) {
        isTRUE(summary$both_arms) && summary$events > 0L
      }, logical(1))),
      paste0(
        label,
        ": all five PS strata must contain both arms and at least one event."
      )
    )
  }
  balance_stratified <- as.data.frame(result$balance_stratified)
  primary_row <- estimates[estimates$model == "PS-stratified", , drop = FALSE]
  ps_verify_balance_summary(
    balance_stratified, primary_row, ps_diagnostics, label
  )
  reference <- ps_fit_independent_stratified_reference(
    stratified_population, paste0(label, " PS-stratified")
  )
  ps_verify_cause_specific_row(
    row = primary_row,
    model = result$stratified_model,
    population = stratified_population,
    reference = reference,
    follow_up_mode = expected_mode,
    risk_window_start = expected_risk,
    label = paste0(label, " PS-stratified")
  )
  if (check_assignments) {
    ps_verify_stratum_assignments(
      assignments = result$stratum_assignments,
      stratified_population = stratified_population,
      canonical = study$canonical,
      label = label
    )
  }
  ps_verify_matched_diagnostics(
    result = result,
    study = study,
    fixture = fixture,
    label = label,
    expected_status = if (include_matched) {
      expected_matched_status
    } else {
      "NOT_REQUESTED"
    }
  )
  invisible(TRUE)
}

ps_setting_flag <- function(settings, flag) {
  candidates <- c(flag, paste0("use", flag))
  present <- candidates[candidates %in% names(settings)]
  if (length(present) == 0L) return(FALSE)
  isTRUE(settings[[present[[1L]]]])
}

ps_setting_value <- function(settings, name, default = NULL) {
  if (name %in% names(settings)) settings[[name]] else default
}

ps_assert_proxy_settings <- function(settings) {
  assert_true(
    is.list(settings) && !inherits(settings, "covariateSettings") &&
      identical(
        names(settings),
        c("demographics", "conditions", "drugs_util", "obs_labs")
      ) &&
      all(vapply(settings, function(element) {
        inherits(element, "covariateSettings")
      }, logical(1))),
    "create_nsaid_proxy_covariate_settings() must return a 4-element named list of covariateSettings."
  )
  for (name in names(settings)) {
    element <- settings[[name]]
    assert_true(
      !ps_setting_flag(element, "CareSiteId") &&
        length(ps_setting_value(element, "endDays")) == 1L &&
        as.integer(ps_setting_value(element, "endDays")) == -1L,
      paste0(
        "Proxy covariate settings '", name,
        "' must disable care-site IDs and set endDays = -1L."
      )
    )
  }
  demographics <- settings$demographics
  assert_true(
    ps_setting_flag(demographics, "DemographicsGender") &&
      ps_setting_flag(demographics, "DemographicsAgeGroup") &&
      !ps_setting_flag(demographics, "DemographicsAge") &&
      length(ps_setting_value(
        demographics, "includedCovariateConceptIds"
      )) == 0L,
    "Demographics proxy settings must keep gender and age groups without concept filtering or duplicate age covariate."
  )
  conditions <- settings$conditions
  assert_true(
    ps_setting_flag(conditions, "ConditionOccurrenceAnyTimePrior") &&
      setequal(
        as.integer(ps_setting_value(
          conditions, "includedCovariateConceptIds"
        )),
        ps_proxy_condition_ids
      ) &&
      !isTRUE(ps_setting_value(
        conditions, "addDescendantsToInclude", FALSE
      )),
    "Condition proxy settings must include exactly the 13 curated conditions with endDays = -1L."
  )
  drugs_util <- settings$drugs_util
  assert_true(
    ps_setting_flag(drugs_util, "DrugEraAnyTimePrior") &&
      ps_setting_flag(drugs_util, "DistinctConditionCountLongTerm") &&
      ps_setting_flag(drugs_util, "VisitCountLongTerm") &&
      ps_setting_flag(drugs_util, "VisitConceptCountLongTerm") &&
      as.integer(ps_setting_value(drugs_util, "longTermStartDays")) ==
        -365L &&
      setequal(
        as.integer(ps_setting_value(
          drugs_util, "excludedCovariateConceptIds"
        )),
        ps_nsaid_ingredient_ids
      ) &&
      isTRUE(ps_setting_value(
        drugs_util, "addDescendantsToExclude", FALSE
      )),
    "Drug/utilization proxy settings must exclude study NSAIDs and descendants and use a 365-day long-term window."
  )
  obs_labs <- settings$obs_labs
  assert_true(
    ps_setting_flag(obs_labs, "ObservationValueAsConceptAnyTimePrior") &&
      ps_setting_flag(obs_labs, "MeasurementAnyTimePrior") &&
      ps_setting_flag(obs_labs, "MeasurementValueLongTerm") &&
      as.integer(ps_setting_value(obs_labs, "longTermStartDays")) ==
        -365L &&
      setequal(
        as.integer(ps_setting_value(
          obs_labs, "includedCovariateConceptIds"
        )),
        c(43054909L, ps_proxy_lab_specs$concept_id)
      ) &&
      !isTRUE(ps_setting_value(
        obs_labs, "addDescendantsToInclude", FALSE
      )),
    "Observation/lab proxy settings must include smoking and the five curated labs within the planned windows."
  )
  invisible(TRUE)
}

ps_clone_cohort_method_data <- function(
    cmd, covariate_ref_transform = NULL, analysis_ref_transform = NULL) {
  cohorts <- as.data.frame(dplyr::collect(cmd$cohorts))
  outcomes <- as.data.frame(dplyr::collect(cmd$outcomes))
  covariates <- as.data.frame(dplyr::collect(cmd$covariates))
  covariate_ref <- as.data.frame(dplyr::collect(cmd$covariateRef))
  analysis_ref <- as.data.frame(dplyr::collect(cmd$analysisRef))
  if (!is.null(covariate_ref_transform)) {
    covariate_ref <- covariate_ref_transform(covariate_ref)
  }
  if (!is.null(analysis_ref_transform)) {
    analysis_ref <- analysis_ref_transform(analysis_ref)
  }
  clone <- Andromeda::andromeda(
    cohorts = cohorts,
    outcomes = outcomes,
    covariates = covariates,
    covariateRef = covariate_ref,
    analysisRef = analysis_ref
  )
  class(clone) <- "CohortMethodData"
  attr(class(clone), "package") <- "CohortMethod"
  clone
}

ps_inject_covariate_ref <- function(
    covariate_ref, covariate_id, covariate_name, analysis_id, concept_id) {
  template <- covariate_ref[1L, , drop = FALSE]
  template$covariateId <- as.numeric(covariate_id)
  template$covariateName <- as.character(covariate_name)
  template$analysisId <- as.numeric(analysis_id)
  template$conceptId <- as.numeric(concept_id)
  if ("valueAsConceptId" %in% names(template)) {
    template$valueAsConceptId <- NA_real_
  }
  if ("collisions" %in% names(template)) {
    template$collisions <- NA_real_
  }
  result <- rbind(covariate_ref, template)
  rownames(result) <- NULL
  result
}

ps_inject_analysis_ref <- function(
    analysis_ref, analysis_id, analysis_name, domain_id,
    end_day = -1L) {
  template <- analysis_ref[1L, , drop = FALSE]
  template$analysisId <- as.numeric(analysis_id)
  template$analysisName <- as.character(analysis_name)
  template$domainId <- as.character(domain_id)
  if ("startDay" %in% names(template)) template$startDay <- NA_real_
  template$endDay <- end_day
  if ("isBinary" %in% names(template)) template$isBinary <- "Y"
  if ("missingMeansZero" %in% names(template)) {
    template$missingMeansZero <- NA_character_
  }
  result <- rbind(analysis_ref, template)
  rownames(result) <- NULL
  result
}

ps_run_mode_checks <- function(
    graph, fixture_db, fixture, follow_up_mode, risk_window_start, label,
    source_hash_before, source_snapshot_before, scratch_dirs_before) {
  capture <- new.env(parent = emptyenv())
  with_nsaid_study_population(
    graph = graph,
    db_path = fixture_db,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    extra_covariate_settings = create_nsaid_proxy_covariate_settings(),
    run = function(study) {
      capture$working_path <- study$connection_details$server()
      population <- as.data.frame(study$population)
      if (identical(follow_up_mode, "on_treatment") &&
          risk_window_start == 1L) {
        assert_true(
          any(
            population$outcomeCount == 1L & population$survivalTime > 365
          ),
          paste0(
            label,
            ": on-treatment risk 1 population must retain follow-up beyond 365 days with a late event."
          )
        )
      }
      if (identical(follow_up_mode, "itt_365")) {
        assert_true(
          all(population$survivalTime <= 365) &&
            !any(population$survivalTime > 365),
          paste0(
            label,
            ": ITT risk 1 population must cap survival time at 365 days."
          )
        )
      }
      if (risk_window_start == 46L) {
        assert_true(
          all(population$riskStart == 46L) &&
            nrow(study$excluded_before_risk_start) > 0L &&
            any(
              study$excluded_before_risk_start$exclusion_reason ==
                "bleed_before_risk_start"
            ),
          paste0(
            label,
            ": risk 46 population must start at day 46 and exclude early bleeds."
          )
        )
      }
      result <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      )
      ps_verify_fit_result(
        result = result,
        study = study,
        fixture = fixture,
        expected_mode = follow_up_mode,
        expected_risk = risk_window_start,
        label = label,
        expected_strata = 5L,
        include_matched = TRUE,
        min_auc = 0,
        max_auc = 1.01,
        check_assignments = TRUE,
        require_all_strata_events = FALSE
      )
      capture$result <- result
      invisible(NULL)
    }
  )
  assert_true(
    !file.exists(capture$working_path) &&
      !dir.exists(dirname(capture$working_path)),
    paste0(
      label,
      ": private study scratch directory must be removed after callback."
    )
  )
  assert_source_db_unchanged(
    fixture_db, source_hash_before, source_snapshot_before, label
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    paste0(
      label,
      ": no dag-baseline-covariates-* scratch directories may leak."
    )
  )
  invisible(capture$result)
}

ps_expect_guard_abort_in_callback <- function(
    graph, fixture_db, extra_settings, label, source_hash_before,
    source_snapshot_before, scratch_dirs_before, pattern,
    mentions = character(0), extra_check = NULL) {
  capture <- new.env(parent = emptyenv())
  observed <- expect_error_matching(
    with_nsaid_study_population(
      graph = graph,
      db_path = fixture_db,
      follow_up_mode = "on_treatment",
      risk_window_start = 1L,
      extra_covariate_settings = extra_settings,
      run = function(study) {
        capture$guard_error <- expect_error_matching(
          assert_no_instrument_or_exposure_covariates(
            study$cohort_method_data
          ),
          pattern = pattern,
          message = paste0(
            label,
            ": assert_no_instrument_or_exposure_covariates() must abort."
          ),
          mentions = mentions
        )
        fit_nsaid_ps_proxy_models(study)
      }
    ),
    pattern = pattern,
    message = paste0(
      label,
      ": fit_nsaid_ps_proxy_models() must fail closed with the same guard."
    ),
    mentions = mentions
  )
  assert_true(
    is.character(capture$guard_error) &&
      length(capture$guard_error) == 1L &&
      nzchar(capture$guard_error),
    paste0(
      label,
      ": guard helper must abort before fit_nsaid_ps_proxy_models()."
    )
  )
  if (!is.null(extra_check)) {
    assert_true(
      isTRUE(extra_check(observed)),
      paste0(label, ": error message did not satisfy the guard check.")
    )
  }
  assert_source_db_unchanged(
    fixture_db, source_hash_before, source_snapshot_before, label
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    paste0(
      label,
      ": failed study callback must not leak dag-baseline-covariates-* scratch directories."
    )
  )
  assert_true(
    length(list.files(dirname(fixture_db), pattern = "\\.wal$")) == 0L,
    paste0(label, ": no WAL file may remain after a failing run.")
  )
  invisible(observed)
}

run_stage5_helper_checks <- function() {
  treatment <- c(1, 0, 1, 0, 1, 0, 1, 0, 0, 1)
  time <- c(5, 5, 10, 10, 10, 20, 20, 30, 15, 15)
  status <- c(1, 0, 1, 1, 0, 1, 0, 1, 0, 1)
  stratum_id <- c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2)
  for (beta in c(-0.7, 0, 0.4)) {
    implementation <- .ps_eval_stratified_breslow_cox(
      beta = beta,
      treatment = treatment,
      time = time,
      status = status,
      stratum_id = stratum_id
    )
    reference <- ps_eval_stratified_breslow(
      beta = beta,
      treatment = treatment,
      time = time,
      status = status,
      stratum_id = stratum_id
    )
    assert_true(
      all(is.finite(unlist(implementation))) &&
        abs(implementation$loglik - reference$loglik) <= 1e-10 &&
        abs(implementation$score - reference$score) <= 1e-10 &&
        abs(implementation$info - reference$info) <= 1e-10,
      "Internal stratified Breslow evaluator must agree with the independent test evaluator on tied event times."
    )
  }

  build_malformed <- function(population, label) {
    result <- tryCatch(
      .ps_build_unestimable_matched_result(
        follow_up_mode = "on_treatment",
        risk_window_start = 46L,
        equipoise_fraction = 0.35,
        reason = paste0("malformed matched population: ", label),
        matched_population = population,
        balance_matched = NULL,
        balance_summary = NULL,
        raw_outcome_model_status = NA_character_
      ),
      error = function(error) error
    )
    assert_true(
      !inherits(result, "error"),
      paste0(
        "UNESTIMABLE builder must not abort for malformed matched population (",
        label,
        "): ",
        if (inherits(result, "error")) conditionMessage(result) else ""
      )
    )
    assert_true(
      is.list(result) &&
        all(c("estimate_row", "matched_model", "diagnostics") %in%
          names(result)) &&
        is.null(result$matched_model),
      paste0(
        label,
        ": malformed unestimable result must preserve structured return shape."
      )
    )
    row <- result$estimate_row
    diagnostics <- result$diagnostics
    reason_text <- paste0("malformed matched population: ", label)
    assert_true(
      is.data.frame(row) && nrow(row) == 1L &&
        identical(row$model[[1L]], "PS-matched") &&
        identical(row$status[[1L]], "UNESTIMABLE") &&
        identical(row$status_reason[[1L]], reason_text) &&
        identical(row$follow_up_mode[[1L]], "on_treatment") &&
        identical(as.integer(row$risk_window_start[[1L]]), 46L) &&
        abs(row$equipoise_fraction[[1L]] - 0.35) <= 1e-12,
      paste0(
        label,
        ": malformed UNESTIMABLE row must retain metadata and reason."
      )
    )
    for (field in c(
        "hazard_ratio", "ci_95_lower", "ci_95_upper",
        "log_hr", "se_log_hr")) {
      assert_true(
        is.double(row[[field]][[1L]]) && length(row[[field]][[1L]]) == 1L &&
          is.na(row[[field]][[1L]]),
        paste0(
          label, ": malformed UNESTIMABLE ", field, " must be NA_real_."
        )
      )
    }
    assert_true(
      is.list(diagnostics) &&
        identical(diagnostics$status, "UNESTIMABLE") &&
        identical(diagnostics$reason, reason_text) &&
        identical(diagnostics$matched_population, population),
      paste0(
        label,
        ": malformed UNESTIMABLE diagnostics must preserve raw matched_population."
      )
    )
    result
  }

  missing_outcome_population <- data.frame(
    rowId = c(1, 2),
    treatment = c(1, 0),
    stratumId = c(1, 1),
    stringsAsFactors = FALSE
  )
  missing_outcome_result <- build_malformed(
    missing_outcome_population, "missing outcomeCount"
  )
  missing_outcome_row <- missing_outcome_result$estimate_row
  missing_outcome_diag <- missing_outcome_result$diagnostics
  assert_true(
    missing_outcome_row$celecoxib_n[[1L]] == 1L &&
      missing_outcome_row$comparator_n[[1L]] == 1L &&
      missing_outcome_diag$n_matched_celecoxib == 1L &&
      missing_outcome_diag$n_matched_comparator == 1L &&
      is.integer(missing_outcome_row$celecoxib_events) &&
      length(missing_outcome_row$celecoxib_events) == 1L &&
      is.na(missing_outcome_row$celecoxib_events) &&
      is.integer(missing_outcome_row$comparator_events) &&
      length(missing_outcome_row$comparator_events) == 1L &&
      is.na(missing_outcome_row$comparator_events) &&
      is.integer(missing_outcome_diag$n_events_celecoxib) &&
      length(missing_outcome_diag$n_events_celecoxib) == 1L &&
      is.na(missing_outcome_diag$n_events_celecoxib) &&
      is.integer(missing_outcome_diag$n_events_comparator) &&
      length(missing_outcome_diag$n_events_comparator) == 1L &&
      is.na(missing_outcome_diag$n_events_comparator),
    "Missing outcomeCount must report unknown event counts as NA_integer_, never fabricated zero."
  )

  malformed_strata_population <- data.frame(
    rowId = c(1, 2),
    treatment = c(1, 0),
    outcomeCount = c(1, 0),
    stratumId = c(NA_real_, 1),
    stringsAsFactors = FALSE
  )
  malformed_strata_result <- build_malformed(
    malformed_strata_population, "stratumId = c(NA_real_, 1)"
  )
  assert_true(
    malformed_strata_result$estimate_row$celecoxib_n[[1L]] == 1L &&
      malformed_strata_result$estimate_row$comparator_n[[1L]] == 1L &&
      malformed_strata_result$estimate_row$celecoxib_events[[1L]] == 1L &&
      malformed_strata_result$estimate_row$comparator_events[[1L]] == 0L &&
      is.integer(malformed_strata_result$diagnostics$n_matched_strata) &&
      length(malformed_strata_result$diagnostics$n_matched_strata) == 1L,
    "Malformed stratumId must not abort and must preserve observable treatment/event counts."
  )

  missing_treatment_population <- data.frame(
    rowId = c(1, 2),
    outcomeCount = c(1, 0),
    stratumId = c(1, 1),
    stringsAsFactors = FALSE
  )
  missing_treatment_result <- build_malformed(
    missing_treatment_population, "missing treatment"
  )
  assert_true(
    is.integer(missing_treatment_result$estimate_row$celecoxib_n) &&
      is.na(missing_treatment_result$estimate_row$celecoxib_n) &&
      is.integer(missing_treatment_result$estimate_row$comparator_n) &&
      is.na(missing_treatment_result$estimate_row$comparator_n) &&
      is.integer(missing_treatment_result$diagnostics$n_matched_celecoxib) &&
      is.na(missing_treatment_result$diagnostics$n_matched_celecoxib),
    "Missing treatment must report unknown subject counts as NA_integer_, not zero."
  )

  invalid_treatment_population <- data.frame(
    rowId = c(1, 2),
    treatment = c(1, NA_real_),
    outcomeCount = c(1, 0),
    stratumId = c(1, 1),
    stringsAsFactors = FALSE
  )
  invalid_treatment_result <- build_malformed(
    invalid_treatment_population, "invalid treatment NA"
  )
  assert_true(
    is.integer(invalid_treatment_result$estimate_row$celecoxib_n) &&
      is.na(invalid_treatment_result$estimate_row$celecoxib_n),
    "Invalid treatment values must report unknown subject counts as NA_integer_."
  )

  invalid_outcome_population <- data.frame(
    rowId = c(1, 2),
    treatment = c(1, 0),
    outcomeCount = c(1, NA_real_),
    stratumId = c(1, 1),
    stringsAsFactors = FALSE
  )
  invalid_outcome_result <- build_malformed(
    invalid_outcome_population, "invalid outcomeCount NA"
  )
  assert_true(
    invalid_outcome_result$estimate_row$celecoxib_n[[1L]] == 1L &&
      invalid_outcome_result$estimate_row$comparator_n[[1L]] == 1L &&
      is.integer(invalid_outcome_result$estimate_row$celecoxib_events) &&
      is.na(invalid_outcome_result$estimate_row$celecoxib_events) &&
      is.integer(invalid_outcome_result$estimate_row$comparator_events) &&
      is.na(invalid_outcome_result$estimate_row$comparator_events),
    "Invalid outcomeCount must preserve subject counts and report unknown event counts as NA_integer_."
  )

  missing_strata_population <- data.frame(
    rowId = c(1, 2),
    treatment = c(1, 0),
    outcomeCount = c(1, 0),
    stringsAsFactors = FALSE
  )
  missing_strata_result <- build_malformed(
    missing_strata_population, "missing stratumId column"
  )
  assert_true(
    missing_strata_result$estimate_row$celecoxib_n[[1L]] == 1L &&
      missing_strata_result$estimate_row$comparator_n[[1L]] == 1L &&
      missing_strata_result$estimate_row$celecoxib_events[[1L]] == 1L &&
      missing_strata_result$estimate_row$comparator_events[[1L]] == 0L &&
      is.integer(missing_strata_result$diagnostics$n_matched_strata) &&
      length(missing_strata_result$diagnostics$n_matched_strata) == 1L,
    "Missing stratumId column must not abort and must preserve treatment/event counts."
  )
  invisible(TRUE)
}

run_nsaid_ps_proxy_checks <- function() {
  required_packages <- c(
    "CausalGraph", "Capr", "CirceR", "CohortGenerator", "DatabaseConnector",
    "FeatureExtraction", "CohortMethod", "Cyclops", "Andromeda", "DBI",
    "duckdb", "dplyr", "survival", "fs", "openssl"
  )
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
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
  scratch_root <- tempfile("nsaid-ps-proxies-")
  dir.create(scratch_root, mode = "0700")
  Sys.chmod(scratch_root, mode = "0700")
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)
  old_options <- options(errorReportFileLocation = tempdir())
  on.exit(options(old_options), add = TRUE)

  graph <- build_review_causal_graph()
  scratch_dirs_before <- list_dag_scratch_dirs()

  run_stage5_helper_checks()
  proxy_settings <- create_nsaid_proxy_covariate_settings()
  ps_assert_proxy_settings(proxy_settings)

  rich_db_path <- file.path(scratch_root, "ps-proxy-rich.duckdb")
  rich_fixture <- build_ps_proxy_fixture_db(
    db_path = rich_db_path, profile = "rich"
  )
  ps_verify_fixture_design(rich_fixture, "Rich PS proxy fixture")
  assert_source_mode_read_only(rich_db_path, "Rich PS proxy fixture")
  rich_hash_before <- source_md5(rich_db_path)
  rich_snapshot_before <- read_source_snapshot(rich_db_path)
  assert_pristine_source_snapshot(
    rich_snapshot_before, "Rich PS proxy fixture"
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
      main_capture$handle_valid_during <- isTRUE(
        Andromeda::isValidAndromeda(study$cohort_method_data)
      )
      assert_true(
        normalizePath(main_capture$working_path, mustWork = TRUE) !=
          normalizePath(rich_db_path, mustWork = TRUE),
        "Main callback must operate on a private DuckDB copy."
      )
      ps_verify_proxy_extraction(
        study, rich_fixture, "Main proxy extraction"
      )
      population <- as.data.frame(study$population)
      assert_true(
        nrow(population) == 180L &&
          any(
            population$outcomeCount == 1L & population$survivalTime > 365
          ),
        "Main on-treatment risk 1 population must retain 180 subjects and late events beyond 365 days."
      )
      main_cmd_tables_before <- DBI::dbListTables(
        study$cohort_method_data
      )
      stage4_before <- fit_nsaid_outcome_models(study)
      assert_true(
        is.list(stage4_before) && is.data.frame(stage4_before$estimates) &&
          nrow(stage4_before$estimates) == 2L &&
          all(is.finite(stage4_before$estimates$log_hr)),
        "Stage 4 fit must succeed before Stage 5 in the shared proxy callback."
      )
      result <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      )
      ps_verify_fit_result(
        result = result,
        study = study,
        fixture = rich_fixture,
        expected_mode = "on_treatment",
        expected_risk = 1L,
        label = "Main on_treatment risk 1",
        expected_strata = 5L,
        include_matched = TRUE,
        min_auc = 0.5,
        max_auc = 0.99,
        check_assignments = TRUE,
        require_all_strata_events = TRUE
      )
      assert_true(
        identical(
          DBI::dbListTables(study$cohort_method_data),
          main_cmd_tables_before
        ),
        "PS fitting and balance wrappers must not leave temporary tables on the borrowed CohortMethodData handle."
      )

      result_repeat <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      )
      assert_true(
        identical(
          result_repeat$ps$propensityScore, result$ps$propensityScore
        ) &&
          identical(
            result_repeat$ps$preferenceScore, result$ps$preferenceScore
          ) &&
          identical(
            result_repeat$stratum_assignments,
            result$stratum_assignments
          ) &&
          identical(result_repeat$estimates, result$estimates) &&
          ps_balances_deterministically_equal(
            result_repeat$balance_stratified,
            result$balance_stratified
          ),
        "Repeated seed = 42L PS fitting must be deterministic for scores, handoff, estimates and covariateId-aligned balance."
      )

      result_no_match <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = FALSE,
        seed = 42L
      )
      ps_verify_fit_result(
        result = result_no_match,
        study = study,
        fixture = rich_fixture,
        expected_mode = "on_treatment",
        expected_risk = 1L,
        label = "Main on_treatment include_matched = FALSE",
        expected_strata = 5L,
        include_matched = FALSE,
        min_auc = 0.5,
        max_auc = 0.99,
        check_assignments = TRUE,
        require_all_strata_events = TRUE
      )
      primary_without_match <- result_no_match$estimates
      rownames(primary_without_match) <- NULL
      primary_with_match <- result$estimates[
        result$estimates$model == "PS-stratified", , drop = FALSE
      ]
      rownames(primary_with_match) <- NULL
      primary_comparison <- all.equal(
        primary_without_match, primary_with_match,
        tolerance = 1e-8, check.attributes = TRUE
      )
      assert_true(
        isTRUE(primary_comparison),
        paste0(
          "include_matched = FALSE must not change the primary PS-stratified estimates: ",
          paste(primary_comparison, collapse = "; ")
        )
      )

      expect_fit_error <- function(
          expression, pattern, message, mentions = character(0)) {
        expect_error_matching(
          expression,
          pattern = pattern,
          message = message,
          mentions = mentions
        )
      }
      for (value in list(1L, 0L, 2.5, NA_integer_, NA)) {
        expect_fit_error(
          fit_nsaid_ps_proxy_models(study, number_of_strata = value),
          pattern = "number_of_strata|number of strata|strata",
          message = sprintf(
            "Invalid number_of_strata %s must be rejected.",
            paste(as.character(value), collapse = ",")
          ),
          mentions = "number_of_strata"
        )
      }
      for (value in list(NA, "yes")) {
        expect_fit_error(
          fit_nsaid_ps_proxy_models(study, include_matched = value),
          pattern = "include_matched|logical|missing|invalid",
          message = "Invalid include_matched must be rejected.",
          mentions = "include_matched"
        )
      }
      for (value in list(NA_real_, 1.5)) {
        expect_fit_error(
          fit_nsaid_ps_proxy_models(study, seed = value),
          pattern = "seed|whole|integer|finite|invalid",
          message = "Invalid seed must be rejected.",
          mentions = "seed"
        )
      }
      for (value in list("on", "bad", NA_character_, NULL)) {
        bad_study <- study
        bad_study$follow_up_mode <- value
        expect_fit_error(
          fit_nsaid_ps_proxy_models(bad_study),
          pattern = "follow_up_mode|on_treatment|itt_365|missing|invalid",
          message = "Invalid study$follow_up_mode must be rejected.",
          mentions = "follow_up_mode"
        )
      }
      renamed_mode_study <- study
      names(renamed_mode_study)[
        names(renamed_mode_study) == "follow_up_mode"
      ] <- "follow_up_mode_extra"
      expect_fit_error(
        fit_nsaid_ps_proxy_models(renamed_mode_study),
        pattern = "follow_up_mode|missing|invalid",
        message = "Renamed study$follow_up_mode must be rejected without partial matching.",
        mentions = "follow_up_mode"
      )
      for (value in list(0L, -1L, 1.5, NA_real_, NULL)) {
        bad_study <- study
        bad_study$risk_window_start <- value
        expect_fit_error(
          fit_nsaid_ps_proxy_models(bad_study),
          pattern = "risk_window_start|positive|whole|integer|finite|missing|invalid",
          message = "Invalid study$risk_window_start must be rejected.",
          mentions = "risk_window_start"
        )
      }
      closed_handle <- Andromeda::andromeda()
      class(closed_handle) <- "CohortMethodData"
      attr(class(closed_handle), "package") <- "CohortMethod"
      Andromeda::close(closed_handle)
      closed_study <- study
      closed_study$cohort_method_data <- closed_handle
      expect_fit_error(
        fit_nsaid_ps_proxy_models(closed_study),
        pattern = "cohort_method_data|Andromeda|closed|invalid|handle",
        message = "A closed CohortMethodData handle must be rejected.",
        mentions = "cohort_method_data"
      )

      duplicate_person_seq_study <- study
      duplicate_population <- study$population
      duplicate_population$personSeqId[2L] <-
        duplicate_population$personSeqId[1L]
      attr(duplicate_population, "metaData") <-
        attr(study$population, "metaData")
      duplicate_person_seq_study$population <- duplicate_population
      expect_fit_error(
        fit_nsaid_ps_proxy_models(duplicate_person_seq_study),
        pattern = "personSeqId|duplicate",
        message = "Duplicate population personSeqId values must be rejected.",
        mentions = "personSeqId"
      )
      fractional_person_seq_study <- study
      fractional_population <- study$population
      fractional_population$personSeqId[2L] <-
        fractional_population$personSeqId[2L] + 0.5
      attr(fractional_population, "metaData") <-
        attr(study$population, "metaData")
      fractional_person_seq_study$population <- fractional_population
      expect_fit_error(
        fit_nsaid_ps_proxy_models(fractional_person_seq_study),
        pattern = "personSeqId|whole|integer|finite|positive",
        message = "Non-whole population personSeqId values must be rejected.",
        mentions = "personSeqId"
      )

      for (bad_forbidden in list(
          NA_integer_, NA_real_, -1, 0, 1.5, Inf, "1118084")) {
        expect_fit_error(
          assert_no_instrument_or_exposure_covariates(
            study$cohort_method_data,
            forbidden_concept_ids = bad_forbidden
          ),
          pattern = "forbidden_concept_ids|concept|positive|finite|whole|numeric|invalid|missing",
          message = "Invalid forbidden_concept_ids must be rejected.",
          mentions = "forbidden_concept_ids"
        )
      }

      provider_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 998000001, "provider ID = 1", 998L, 0L
          )
        },
        analysis_ref_transform = function(analysis_ref) {
          ps_inject_analysis_ref(
            analysis_ref, 998L, "Provider ID", "Provider", -1L
          )
        }
      )
      provider_error <- expect_error_matching(
        assert_no_instrument_or_exposure_covariates(provider_clone),
        pattern = "provider|instrument",
        message = "Injected provider covariate must be rejected.",
        mentions = "provider"
      )
      study_provider <- study
      study_provider$cohort_method_data <- provider_clone
      expect_error_matching(
        fit_nsaid_ps_proxy_models(study_provider),
        pattern = "provider|instrument",
        message = "fit_nsaid_ps_proxy_models() must reject injected provider covariates.",
        mentions = "provider"
      )
      Andromeda::close(provider_clone)

      care_site_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 997000001, "care site ID = 1", 997L, 0L
          )
        },
        analysis_ref_transform = function(analysis_ref) {
          ps_inject_analysis_ref(
            analysis_ref, 997L, "Care site identifier", "CareSite", -1L
          )
        }
      )
      expect_error_matching(
        assert_no_instrument_or_exposure_covariates(care_site_clone),
        pattern = "care[[:space:]_-]*site|instrument",
        message = "Injected care-site covariate must be rejected.",
        mentions = "care"
      )
      Andromeda::close(care_site_clone)

      nsaid_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 1118084L * 1000 + 401,
            paste(
              "drug_era any time prior through -1 days relative to",
              "index: Celecoxib"
            ),
            401L, 1118084L
          )
        }
      )
      nsaid_error <- expect_error_matching(
        assert_no_instrument_or_exposure_covariates(nsaid_clone),
        pattern = "1118084|celecoxib|NSAID|study|forbidden|exposure",
        message = "Injected study NSAID ingredient must be rejected."
      )
      assert_true(
        grepl("1118084", nsaid_error, fixed = TRUE) ||
          grepl("celecoxib", nsaid_error, ignore.case = TRUE),
        "NSAID guard error must name the offending concept or covariate."
      )
      study_nsaid <- study
      study_nsaid$cohort_method_data <- nsaid_clone
      expect_error_matching(
        fit_nsaid_ps_proxy_models(study_nsaid),
        pattern = "1118084|celecoxib|NSAID|study|forbidden|exposure",
        message = "fit_nsaid_ps_proxy_models() must reject injected study NSAID covariates."
      )
      Andromeda::close(nsaid_clone)

      descendant_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 40162359L * 1000 + 401,
            paste(
              "drug_era any time prior through -1 days relative to",
              "index: Diclofenac sodium 75 MG"
            ),
            401L, 40162359L
          )
        }
      )
      descendant_error <- expect_error_matching(
        assert_no_instrument_or_exposure_covariates(descendant_clone),
        pattern = "40162359|diclofenac|NSAID|study|forbidden|exposure",
        message = "Injected clinical-drug descendant must be rejected."
      )
      assert_true(
        grepl("40162359", descendant_error, fixed = TRUE) ||
          grepl("diclofenac", descendant_error, ignore.case = TRUE),
        "NSAID descendant guard error must name the offending concept or covariate."
      )
      Andromeda::close(descendant_clone)

      custom_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref,
            ps_custom_nsaid_descendant_id * 1000 + 401,
            "Synthetic drug exposure",
            401L, ps_custom_nsaid_descendant_id
          )
        }
      )
      custom_direct_error <- expect_error_matching(
        assert_no_instrument_or_exposure_covariates(
          custom_clone,
          forbidden_concept_ids = ps_custom_nsaid_descendant_id
        ),
        pattern = "19999991|descendant|forbidden|concept",
        message = "Custom forbidden_concept_ids descendant must be rejected."
      )
      assert_true(
        grepl("19999991", custom_direct_error, fixed = TRUE),
        "Custom descendant guard error must cite custom concept ID."
      )
      study_custom <- study
      study_custom$cohort_method_data <- custom_clone
      custom_db_error <- expect_error_matching(
        fit_nsaid_ps_proxy_models(study_custom),
        pattern = "19999991|descendant|forbidden|concept",
        message = "fit_nsaid_ps_proxy_models() must reject a database-defined NSAID descendant."
      )
      assert_true(
        grepl("19999991", custom_db_error, fixed = TRUE),
        "Database descendant guard error must cite the discovered concept ID."
      )
      Andromeda::close(custom_clone)

      resolved_descendants <- .ps_resolve_db_nsaid_descendants(study)
      assert_true(
        is.integer(resolved_descendants) &&
          ps_custom_nsaid_descendant_id %in% resolved_descendants &&
          all(ps_nsaid_ingredient_ids %in% resolved_descendants),
        "Dynamic descendant lookup must discover database-defined study NSAID descendants."
      )
      bad_connection_study <- study
      bad_connection_study$connection_details <-
        DatabaseConnector::createConnectionDetails(
          dbms = "duckdb",
          server = scratch_root
        )
      expect_error_matching(
        .ps_resolve_db_nsaid_descendants(bad_connection_study),
        pattern = "connect|dynamic|descendant|database|failed|error",
        message = "Dynamic descendant query connection failure must fail closed."
      )
      expect_error_matching(
        fit_nsaid_ps_proxy_models(bad_connection_study),
        pattern = "connect|dynamic|descendant|database|failed|error",
        message = "fit_nsaid_ps_proxy_models() must fail closed when dynamic descendant lookup cannot connect."
      )

      through_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 1905,
            paste(
              "condition_era distinct concept count during day -365",
              "through 0 concept_count relative to index"
            ),
            905L, 0L
          )
        }
      )
      through_error <- expect_error_matching(
        assert_no_instrument_or_exposure_covariates(through_clone),
        pattern = "through|concept_count|post|index|day|window|end",
        message = "Covariate name containing through 0 concept_count must be rejected."
      )
      assert_true(
        grepl("through", through_error, ignore.case = TRUE) ||
          grepl("concept_count", through_error, ignore.case = TRUE),
        "Name-window guard error must cite the offending covariate window."
      )
      Andromeda::close(through_clone)

      overlapping_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 205000101,
            "condition_era overlapping synthetic covariate",
            205L, 0L
          )
        },
        analysis_ref_transform = function(analysis_ref) {
          ps_inject_analysis_ref(
            analysis_ref, 205L, "ConditionEraOverlapping", "Condition", -1L
          )
        }
      )
      expect_error_matching(
        assert_no_instrument_or_exposure_covariates(overlapping_clone),
        pattern = "205|overlap|post|index",
        message = "Injected overlapping-era analysis 205 must be rejected."
      )
      Andromeda::close(overlapping_clone)

      nan_end_day_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data,
        covariate_ref_transform = function(covariate_ref) {
          ps_inject_covariate_ref(
            covariate_ref, 996000001,
            "synthetic NaN end-day test covariate", 996L, 0L
          )
        },
        analysis_ref_transform = function(analysis_ref) {
          ps_inject_analysis_ref(
            analysis_ref, 996L, "Synthetic NaN end day",
            "Condition", NaN
          )
        }
      )
      nan_error <- expect_error_matching(
        assert_no_instrument_or_exposure_covariates(nan_end_day_clone),
        pattern = "endDay|end_day|NaN|finite|post|index|996",
        message = "analysisRef endDay = NaN must be rejected."
      )
      assert_true(
        grepl("NaN|end|996", nan_error, ignore.case = TRUE),
        "Non-finite endDay guard error must cite the offending analysis or reason."
      )
      Andromeda::close(nan_end_day_clone)

      synthetic_zero <- result$ps
      synthetic_zero$propensityScore <- ifelse(
        synthetic_zero$treatment == 1, 0.99, 0.01
      )
      synthetic_zero$preferenceScore <- synthetic_zero$propensityScore
      zero_result <- .ps_run_optional_matching(
        ps = synthetic_zero,
        cohort_method_data = study$cohort_method_data,
        follow_up_mode = study$follow_up_mode,
        risk_window_start = study$risk_window_start,
        equipoise_fraction = result$ps_diagnostics$equipoise_fraction
      )
      assert_true(
        is.list(zero_result) &&
          all(c("estimate_row", "matched_model", "diagnostics") %in%
            names(zero_result)) &&
          is.null(zero_result$matched_model),
        "Synthetic zero-pair matching must return structured NULL matched_model result."
      )
      ps_verify_unestimable_matched_row(
        row = zero_result$estimate_row,
        diagnostics = zero_result$diagnostics,
        label = "Synthetic zero-pair matching",
        expected_reason_pattern = "no_matched_subjects|no matched|zero"
      )

      synthetic_zero_events <- result$ps
      is_event <- as.integer(synthetic_zero_events$outcomeCount) == 1L
      is_treated <- as.integer(synthetic_zero_events$treatment) == 1L
      synthetic_zero_events$propensityScore <- ifelse(
        is_event,
        ifelse(is_treated, 0.99, 0.01),
        0.5
      )
      synthetic_zero_events$preferenceScore <-
        synthetic_zero_events$propensityScore
      zero_event_result <- .ps_run_optional_matching(
        ps = synthetic_zero_events,
        cohort_method_data = study$cohort_method_data,
        follow_up_mode = study$follow_up_mode,
        risk_window_start = study$risk_window_start,
        equipoise_fraction = result$ps_diagnostics$equipoise_fraction
      )
      assert_true(
        is.list(zero_event_result) &&
          all(c("estimate_row", "matched_model", "diagnostics") %in%
            names(zero_event_result)) &&
          is.null(zero_event_result$matched_model),
        "Synthetic zero-event matched scenario must return structured unestimable result."
      )
      ps_verify_unestimable_matched_row(
        row = zero_event_result$estimate_row,
        diagnostics = zero_event_result$diagnostics,
        label = "Synthetic zero-event matched preservation",
        expected_reason_pattern = "zero_events|zero events|event"
      )
      assert_true(
        is.data.frame(zero_event_result$diagnostics$matched_population) &&
          nrow(zero_event_result$diagnostics$matched_population) > 0L &&
          is.data.frame(zero_event_result$diagnostics$balance_matched) &&
          nrow(zero_event_result$diagnostics$balance_matched) > 0L &&
          is.finite(zero_event_result$estimate_row$max_abs_smd_before[[1L]]) &&
          is.finite(zero_event_result$estimate_row$max_abs_smd_after[[1L]]) &&
          zero_event_result$estimate_row$celecoxib_n[[1L]] > 0L &&
          zero_event_result$estimate_row$comparator_n[[1L]] > 0L,
        "Synthetic zero-event matching must preserve matched counts and balance SMDs."
      )

      balance_clone <- ps_clone_cohort_method_data(
        study$cohort_method_data
      )
      preexisting_balance_names <- c(
        "tempCohorts", "tempCohortsAfterMatching", "w", "overallW",
        "sumWSqr"
      )
      balance_clone$tempCohorts <- data.frame(
        id = c(1L, 2L), label = c("a", "b"), stringsAsFactors = FALSE
      )
      balance_clone$tempCohortsAfterMatching <- data.frame(
        id = c(3L, 4L), label = c("c", "d"), stringsAsFactors = FALSE
      )
      balance_clone$w <- data.frame(
        id = 1L, weight = 0.5, stringsAsFactors = FALSE
      )
      balance_clone$overallW <- data.frame(
        id = 1L, weight = 1, stringsAsFactors = FALSE
      )
      balance_clone$sumWSqr <- data.frame(
        id = 1L, value = 2, stringsAsFactors = FALSE
      )
      balance_tables_before <- DBI::dbListTables(balance_clone)
      preserved_before <- lapply(
        stats::setNames(
          preexisting_balance_names, preexisting_balance_names
        ),
        function(table_name) {
          as.data.frame(dplyr::collect(balance_clone[[table_name]]))
        }
      )
      balance_one <- .ps_core_run_covariate_balance(
        cohort_method_data = balance_clone,
        population = result$stratified_population
      )
      assert_true(
        is.data.frame(balance_one) && nrow(balance_one) > 0L &&
          identical(
            DBI::dbListTables(balance_clone), balance_tables_before
          ),
        "Balance helper must clean introduced temporary tables and keep the borrowed handle."
      )
      for (table_name in preexisting_balance_names) {
        restored <- as.data.frame(dplyr::collect(
          balance_clone[[table_name]]
        ))
        assert_true(
          identical(restored, preserved_before[[table_name]]),
          paste0(
            "Balance helper must restore preexisting borrowed table '",
            table_name, "'."
          )
        )
      }
      balance_two <- .ps_core_run_covariate_balance(
        cohort_method_data = balance_clone,
        population = result$stratified_population
      )
      assert_true(
        ps_balances_deterministically_equal(balance_one, balance_two) &&
          identical(
            DBI::dbListTables(balance_clone), balance_tables_before
          ),
        "Repeated balance calls must clean only new temp tables and remain identical within numerical tolerance."
      )
      invalid_balance_population <- result$stratified_population[
        ,
        setdiff(names(result$stratified_population), "treatment"),
        drop = FALSE
      ]
      balance_failure <- capture_error(
        .ps_core_run_covariate_balance(
          cohort_method_data = balance_clone,
          population = invalid_balance_population
        )
      )
      assert_true(
        inherits(balance_failure, "error") &&
          identical(
            DBI::dbListTables(balance_clone), balance_tables_before
          ),
        "Failed balance call must clean introduced temp tables and preserve the handle."
      )
      for (table_name in preexisting_balance_names) {
        restored <- as.data.frame(dplyr::collect(
          balance_clone[[table_name]]
        ))
        assert_true(
          identical(restored, preserved_before[[table_name]]),
          paste0(
            "Failed balance call must restore preexisting borrowed table '",
            table_name, "'."
          )
        )
      }
      assert_true(
        isTRUE(Andromeda::isValidAndromeda(balance_clone)),
        "Balance cleanup must keep the borrowed Andromeda handle live."
      )
      Andromeda::close(balance_clone)

      stage4_after <- fit_nsaid_outcome_models(study)
      assert_true(
        is.list(stage4_after) && is.data.frame(stage4_after$estimates) &&
          identical(stage4_before$estimates, stage4_after$estimates) &&
          identical(
            DBI::dbListTables(study$cohort_method_data),
            main_cmd_tables_before
          ),
        "Stage 4 estimates must remain identical and borrowed tables unchanged after Stage 5 runs in the same callback."
      )
      main_capture$stage4_estimates <- stage4_before$estimates
      main_capture$result <- result
      main_capture$handle_valid_after <- isTRUE(
        Andromeda::isValidAndromeda(study$cohort_method_data)
      )
      invisible(NULL)
    }
  )
  assert_true(
    isTRUE(main_capture$handle_valid_during) &&
      isTRUE(main_capture$handle_valid_after),
    "Main callback must keep the borrowed cohort_method_data handle live."
  )
  assert_true(
    !file.exists(main_capture$working_path) &&
      !dir.exists(dirname(main_capture$working_path)),
    "Main private study scratch directory must be removed after callback."
  )
  assert_source_db_unchanged(
    rich_db_path, rich_hash_before, rich_snapshot_before,
    "Rich PS proxy fixture"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak after main checks."
  )

  ps_run_mode_checks(
    graph = graph,
    fixture_db = rich_db_path,
    fixture = rich_fixture,
    follow_up_mode = "on_treatment",
    risk_window_start = 46L,
    label = "Rich on_treatment risk 46",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before
  )
  ps_run_mode_checks(
    graph = graph,
    fixture_db = rich_db_path,
    fixture = rich_fixture,
    follow_up_mode = "itt_365",
    risk_window_start = 1L,
    label = "Rich itt_365 risk 1",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before
  )

  # Missing concept_ancestor self-mappings for all four study NSAID ingredients
  # must not leak any NSAID ingredient or descendant into proxy extraction; the
  # guard must pass and non-NSAID drugs must still be extracted pre-index.
  self_mapping_db_path <- file.path(
    scratch_root, "ps-proxy-missing-self-mapping.duckdb"
  )
  self_mapping_fixture <- build_ps_proxy_fixture_db(
    db_path = self_mapping_db_path,
    profile = "self_mapping",
    drop_ancestor_self = ps_nsaid_ingredient_ids
  )
  assert_source_mode_read_only(
    self_mapping_db_path, "Missing-self-mapping PS proxy fixture"
  )
  self_mapping_hash_before <- source_md5(self_mapping_db_path)
  self_mapping_snapshot_before <- read_source_snapshot(
    self_mapping_db_path
  )
  assert_pristine_source_snapshot(
    self_mapping_snapshot_before,
    "Missing-self-mapping PS proxy fixture"
  )
  self_mapping_indices <- stats::setNames(
    as.Date(self_mapping_fixture$subjects$index_date),
    self_mapping_fixture$subjects$person_id
  )
  self_mapping_retained <- self_mapping_fixture$subjects$person_id[
    self_mapping_fixture$subjects$obs_end_offset > 0L
  ]
  self_mapping_nsaid_ids <- c(
    ps_nsaid_ingredient_ids, ps_nsaid_descendant_ids,
    ps_custom_nsaid_descendant_id
  )
  fixture_connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = self_mapping_db_path,
    read_only = TRUE
  )
  tryCatch(
    {
      ancestor_rows <- DBI::dbGetQuery(
        fixture_connection,
        paste(
          "SELECT CAST(ancestor_concept_id AS INTEGER) AS ancestor_concept_id,",
          "CAST(descendant_concept_id AS INTEGER) AS descendant_concept_id",
          "FROM main.concept_ancestor",
          sprintf(
            "WHERE CAST(ancestor_concept_id AS INTEGER) IN (%s)",
            paste(ps_nsaid_ingredient_ids, collapse = ", ")
          )
        )
      )
      expected_normal_pairs <- paste(
        ps_nsaid_ingredient_ids, ps_nsaid_descendant_ids, sep = ":"
      )
      expected_custom_pair <- paste(
        ps_nsaid_ingredient_ids[[1L]], ps_custom_nsaid_descendant_id,
        sep = ":"
      )
      observed_pairs <- paste(
        ancestor_rows$ancestor_concept_id,
        ancestor_rows$descendant_concept_id,
        sep = ":"
      )
      assert_true(
        !any(
          ancestor_rows$ancestor_concept_id ==
            ancestor_rows$descendant_concept_id
        ) &&
          all(c(expected_normal_pairs, expected_custom_pair) %in%
            observed_pairs),
        "Missing-self-mapping fixture concept_ancestor must omit all four ingredient self-mappings while retaining normal and custom ancestor->descendant rows."
      )
      db_drug_eras <- DBI::dbGetQuery(
        fixture_connection,
        paste(
          "SELECT CAST(person_id AS VARCHAR) AS person_id,",
          "CAST(drug_concept_id AS INTEGER) AS drug_concept_id,",
          "drug_era_start_date",
          "FROM main.drug_era"
        )
      )
      db_drug_eras$index_date <- as.Date(unname(
        self_mapping_indices[db_drug_eras$person_id]
      ))
      db_retained_drugs <- db_drug_eras[
        db_drug_eras$person_id %in% self_mapping_retained &
          db_drug_eras$drug_concept_id != 0L,
        ,
        drop = FALSE
      ]
      db_pre_drugs <- db_retained_drugs[
        db_retained_drugs$drug_era_start_date <
          db_retained_drugs$index_date,
        ,
        drop = FALSE
      ]
      db_index_day_drugs <- db_retained_drugs[
        db_retained_drugs$drug_era_start_date ==
          db_retained_drugs$index_date,
        ,
        drop = FALSE
      ]
      assert_true(
        all(vapply(
          c(self_mapping_nsaid_ids, ps_non_nsaid_drug_ids),
          function(concept_id) {
            any(db_pre_drugs$drug_concept_id == concept_id)
          },
          logical(1)
        )) &&
          nrow(db_index_day_drugs) > 0L &&
          all(db_index_day_drugs$drug_concept_id %in%
            ps_non_nsaid_drug_ids) &&
          any(!paste(
            db_index_day_drugs$person_id,
            db_index_day_drugs$drug_concept_id
          ) %in% paste(
            db_pre_drugs$person_id,
            db_pre_drugs$drug_concept_id
          )),
        "Missing-self-mapping fixture drug_era must contain pre-index study NSAID ingredients, descendants, synthetic descendant and non-NSAID drugs for retained subjects plus index-day non-NSAID decoys."
      )
    },
    finally = DBI::dbDisconnect(fixture_connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(self_mapping_db_path, ".wal")),
    "Read-only missing-self-mapping fixture verification must leave no WAL file."
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = self_mapping_db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      assert_true(
        all(study$arm_summary$n_events > 0L),
        "Missing-self-mapping fixture must have events in both arms."
      )
      cmd <- study$cohort_method_data
      cohorts <- as.data.frame(dplyr::collect(cmd$cohorts))
      covariates <- as.data.frame(dplyr::collect(cmd$covariates))
      covariate_ref <- as.data.frame(dplyr::collect(cmd$covariateRef))
      population <- as.data.frame(study$population)
      cohort_map <- stats::setNames(
        as.character(cohorts$personId), as.character(cohorts$rowId)
      )
      pop_person <- unname(cohort_map[as.character(population$rowId)])
      assert_true(
        nrow(population) == length(self_mapping_retained) &&
          !anyNA(pop_person) &&
          setequal(pop_person, self_mapping_retained),
        "Missing-self-mapping fixture must retain exactly the eligible study subjects."
      )
      assert_true(
        isTRUE(assert_no_instrument_or_exposure_covariates(cmd)),
        "Missing-self-mapping proxy extraction must pass the forbidden-covariate guard."
      )
      resolved_descendants <- .ps_resolve_db_nsaid_descendants(study)
      expected_dynamic_descendants <- c(
        ps_nsaid_descendant_ids, ps_custom_nsaid_descendant_id
      )
      assert_true(
        is.integer(resolved_descendants) &&
          all(expected_dynamic_descendants %in% resolved_descendants),
        "Missing-self-mapping fixture must expose normal and synthetic NSAID descendants to the dynamic guard."
      )
      assert_true(
        isTRUE(assert_no_instrument_or_exposure_covariates(
          cmd, forbidden_concept_ids = resolved_descendants
        )),
        "Missing-self-mapping proxy extraction must pass the dynamic NSAID descendant guard."
      )
      extracted <- covariates[
        covariates$rowId %in% population$rowId,
        ,
        drop = FALSE
      ]
      extracted$person_id <- unname(
        cohort_map[as.character(extracted$rowId)]
      )
      assert_true(
        !anyNA(extracted$person_id),
        "Missing-self-mapping extracted covariates must map to retained person IDs."
      )
      assert_true(
        !any(covariate_ref$conceptId %in% self_mapping_nsaid_ids) &&
          !any(grepl(
            "\\b(celecoxib|diclofenac|naproxen|ibuprofen)\\b",
            covariate_ref$covariateName,
            ignore.case = TRUE,
            perl = TRUE
          )) &&
          all(vapply(self_mapping_nsaid_ids, function(concept_id) {
            covariate_id <- concept_id * 1000 + 401
            !any(covariate_ref$covariateId == covariate_id) &&
              !any(covariate_ref$conceptId == concept_id) &&
              !any(extracted$covariateId == covariate_id)
          }, logical(1))),
        "Missing-self-mapping proxy extraction itself must contain no study NSAID ingredients, descendants, or synthetic descendants."
      )
      assert_true(
        setequal(
          unique(covariate_ref$conceptId[covariate_ref$analysisId == 401L]),
          ps_non_nsaid_drug_ids
        ),
        "Missing-self-mapping proxy extraction must still extract exactly the four non-NSAID prior drugs in analysis 401."
      )
      drugs <- self_mapping_fixture$drug_eras
      drugs$index_date <- as.Date(unname(
        self_mapping_indices[drugs$person_id]
      ))
      pre_drugs <- drugs[
        drugs$person_id %in% pop_person &
          drugs$drug_concept_id != 0L &
          drugs$drug_era_start_date < drugs$index_date,
        ,
        drop = FALSE
      ]
      pre_non_nsaid <- pre_drugs[
        pre_drugs$drug_concept_id %in% ps_non_nsaid_drug_ids,
        ,
        drop = FALSE
      ]
      for (concept_id in ps_non_nsaid_drug_ids) {
        ps_assert_presence_equal(
          extracted$person_id[
            extracted$covariateId == concept_id * 1000 + 401
          ],
          pre_drugs$person_id[pre_drugs$drug_concept_id == concept_id],
          sprintf(
            "Missing-self-mapping analysis 401 drug concept %s", concept_id
          )
        )
      }
      extracted_drug_rows <- extracted[
        extracted$covariateId %in% covariate_ref$covariateId[
          covariate_ref$analysisId == 401L
        ],
        ,
        drop = FALSE
      ]
      expected_drug_pairs <- unique(pre_non_nsaid[c(
        "person_id", "drug_concept_id"
      )])
      assert_true(
        nrow(extracted_drug_rows) == nrow(expected_drug_pairs) &&
          nrow(extracted_drug_rows) > 0L,
        "Missing-self-mapping non-NSAID drug covariates must match strictly pre-index rows only, excluding day-0 decoys."
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    self_mapping_db_path, self_mapping_hash_before,
    self_mapping_snapshot_before, "Missing-self-mapping PS proxy fixture"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak after missing-self-mapping checks."
  )

  # Forbidden-covariate extraction settings negative tests.
  care_site_settings <- FeatureExtraction::createCovariateSettings(
    useCareSiteId = TRUE
  )
  ps_expect_guard_abort_in_callback(
    graph = graph,
    fixture_db = rich_db_path,
    extra_settings = care_site_settings,
    label = "Care-site extraction guard",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before,
    pattern = "care[[:space:]_-]*site|instrument|analysis[^0-9]*12|12",
    mentions = c("care", "12")
  )
  post_observation_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsPostObservationTime = TRUE
  )
  ps_expect_guard_abort_in_callback(
    graph = graph,
    fixture_db = rich_db_path,
    extra_settings = post_observation_settings,
    label = "Post-observation demographics guard",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before,
    pattern = "post|observation|time|analysis[^0-9]*(9|10)",
    extra_check = function(message) {
      grepl("post|observation|time", message, ignore.case = TRUE)
    }
  )
  time_in_cohort_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsTimeInCohort = TRUE
  )
  ps_expect_guard_abort_in_callback(
    graph = graph,
    fixture_db = rich_db_path,
    extra_settings = time_in_cohort_settings,
    label = "Time-in-cohort demographics guard",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before,
    pattern = "time[[:space:]_-]*in[[:space:]_-]*cohort|post|analysis[^0-9]*10",
    extra_check = function(message) {
      grepl("time|cohort|post", message, ignore.case = TRUE) &&
        grepl("10", message, fixed = TRUE)
    }
  )
  end_day_zero_settings <- FeatureExtraction::createCovariateSettings(
    useConditionOccurrenceAnyTimePrior = TRUE,
    includedCovariateConceptIds = ps_proxy_condition_ids,
    endDays = 0L
  )
  ps_expect_guard_abort_in_callback(
    graph = graph,
    fixture_db = rich_db_path,
    extra_settings = end_day_zero_settings,
    label = "Condition endDays = 0 guard",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before,
    pattern = "endDay|end_day|post|index|day|window|condition|0",
    extra_check = function(message) {
      grepl("endDay|end_day|day|post|index|window", message, ignore.case = TRUE)
    }
  )
  end_day_five_settings <- FeatureExtraction::createCovariateSettings(
    useMeasurementValueLongTerm = TRUE,
    longTermStartDays = -365L,
    includedCovariateConceptIds = ps_proxy_lab_specs$concept_id,
    endDays = 5L
  )
  ps_expect_guard_abort_in_callback(
    graph = graph,
    fixture_db = rich_db_path,
    extra_settings = end_day_five_settings,
    label = "Measurement endDays = 5 name-window guard",
    source_hash_before = rich_hash_before,
    source_snapshot_before = rich_snapshot_before,
    scratch_dirs_before = scratch_dirs_before,
    pattern = "through|5|post|index|day|window|end",
    extra_check = function(message) {
      grepl("through", message, ignore.case = TRUE) &&
        grepl("5", message, fixed = TRUE)
    }
  )

  # Optional matching low-overlap fixture: primary succeeds, matching unestimable.
  low_overlap_db_path <- file.path(
    scratch_root, "ps-proxy-low-overlap.duckdb"
  )
  low_overlap_fixture <- build_ps_proxy_fixture_db(
    db_path = low_overlap_db_path, profile = "low_overlap"
  )
  assert_source_mode_read_only(
    low_overlap_db_path, "Low-overlap PS proxy fixture"
  )
  low_overlap_hash_before <- source_md5(low_overlap_db_path)
  low_overlap_snapshot_before <- read_source_snapshot(low_overlap_db_path)
  assert_pristine_source_snapshot(
    low_overlap_snapshot_before, "Low-overlap PS proxy fixture"
  )
  low_overlap_capture <- new.env(parent = emptyenv())
  with_nsaid_study_population(
    graph = graph,
    db_path = low_overlap_db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      low_overlap_capture$working_path <- study$connection_details$server()
      assert_true(
        all(study$arm_summary$n_events > 0L),
        "Low-overlap fixture must have events in both arms for primary stratification."
      )
      result <- fit_nsaid_ps_proxy_models(
        study,
        number_of_strata = 5L,
        include_matched = TRUE,
        seed = 42L
      )
      ps_verify_fit_result(
        result = result,
        study = study,
        fixture = low_overlap_fixture,
        expected_mode = "on_treatment",
        expected_risk = 1L,
        label = "Low-overlap primary with unestimable matching",
        expected_strata = 5L,
        include_matched = TRUE,
        min_auc = 0,
        max_auc = 1.01,
        check_assignments = TRUE,
        expected_matched_status = "UNESTIMABLE",
        require_all_strata_events = FALSE
      )
      assert_true(
        is.null(result$matched_model) &&
          identical(result$matched_diagnostics$status, "UNESTIMABLE") &&
          !is.null(result$matched_diagnostics$reason) &&
          nzchar(trimws(result$matched_diagnostics$reason)),
        "Low-overlap fixture must report optional matching UNESTIMABLE without aborting primary analysis."
      )
      low_overlap_capture$result <- result
      invisible(NULL)
    }
  )
  assert_true(
    !file.exists(low_overlap_capture$working_path) &&
      !dir.exists(dirname(low_overlap_capture$working_path)),
    "Low-overlap private study scratch directory must be removed."
  )
  assert_source_db_unchanged(
    low_overlap_db_path, low_overlap_hash_before,
    low_overlap_snapshot_before, "Low-overlap PS proxy fixture"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak after low-overlap checks."
  )

  # All events in one arm: fail closed.
  one_arm_db_path <- file.path(scratch_root, "ps-proxy-one-arm-events.duckdb")
  one_arm_fixture <- build_ps_proxy_fixture_db(
    db_path = one_arm_db_path, profile = "one_arm_events"
  )
  assert_source_mode_read_only(
    one_arm_db_path, "One-arm-events PS proxy fixture"
  )
  one_arm_hash_before <- source_md5(one_arm_db_path)
  one_arm_snapshot_before <- read_source_snapshot(one_arm_db_path)
  assert_pristine_source_snapshot(
    one_arm_snapshot_before, "One-arm-events PS proxy fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = one_arm_db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      assert_true(
        sum(study$arm_summary$n_events) > 0L &&
          any(study$arm_summary$n_events == 0L),
        "One-arm-events fixture must have events only in the celecoxib arm."
      )
      observed <- expect_error_matching(
        fit_nsaid_ps_proxy_models(study),
        pattern = "event",
        message = "Primary PS model must fail closed when one arm has zero events."
      )
      assert_true(
        grepl(
          "comparator|non[_-]?selective|arm|2", observed, ignore.case = TRUE
        ),
        "Zero-event-arm error must identify the affected arm."
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    one_arm_db_path, one_arm_hash_before, one_arm_snapshot_before,
    "One-arm-events PS proxy fixture"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak after one-arm-events checks."
  )

  # Within-stratum separation: independent reference must fail closed.
  separation_db_path <- file.path(
    scratch_root, "ps-proxy-separation.duckdb"
  )
  separation_fixture <- build_ps_proxy_fixture_db(
    db_path = separation_db_path, profile = "separation"
  )
  assert_source_mode_read_only(
    separation_db_path, "Separation PS proxy fixture"
  )
  separation_hash_before <- source_md5(separation_db_path)
  separation_snapshot_before <- read_source_snapshot(separation_db_path)
  assert_pristine_source_snapshot(
    separation_snapshot_before, "Separation PS proxy fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = separation_db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = proxy_settings,
    run = function(study) {
      expect_error_matching(
        fit_nsaid_ps_proxy_models(study, include_matched = FALSE),
        pattern = "separat|monotone|infinite|converg|warn|Cox|Breslow|reference",
        message = "Primary stratified Cox must fail closed on within-stratum separation."
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    separation_db_path, separation_hash_before,
    separation_snapshot_before, "Separation PS proxy fixture"
  )
  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories may leak after separation checks."
  )

  assert_true(
    length(list.files(scratch_root, pattern = "\\.wal$")) == 0L,
    "No WAL files may remain in the test scratch directory."
  )
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_nsaid_ps_proxy_checks()
  cat("NSAID PS proxy checks passed.\n")
}
