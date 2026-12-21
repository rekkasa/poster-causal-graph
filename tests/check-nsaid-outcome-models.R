#!/usr/bin/env Rscript
#
# Acceptance checks for the direct NSAID outcome Cox models.
# Run from the restored project root with:
#   Rscript tests/check-nsaid-outcome-models.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")
source("R/nsaid_outcome_models.R")

fixture_env <- new.env(parent = globalenv())
sys.source("tests/check-nsaid-study-population.R", envir = fixture_env)
create_fixture_db <- fixture_env$create_fixture_db
read_source_snapshot <- fixture_env$read_source_snapshot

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

source_md5 <- function(path) unname(tools::md5sum(path))

format_cli_estimate <- function(value) {
  fixed <- sprintf("%.4f", value)
  if (is.finite(value) && value > 0 && grepl("^0\\.0+$", fixed)) {
    return(sprintf("%.4e", value))
  }
  fixed
}

format_cli_count <- function(value) {
  format(value, big.mark = ",", scientific = FALSE, trim = TRUE)
}

parse_cli_model_rows <- function(
    cli_stdout,
    section_pattern = "^=== Primary analysis: On-treatment follow-up") {
  lines <- trimws(strsplit(cli_stdout, "\n", fixed = TRUE)[[1L]])
  rows <- list()
  header_indices <- which(grepl(section_pattern, lines))
  if (length(header_indices) > 0L) {
    start_index <- header_indices[[1L]]
    next_banners <- which(
      seq_along(lines) > start_index & grepl("^=== ", lines)
    )
    end_index <- if (length(next_banners) == 0L) {
      length(lines)
    } else {
      next_banners[[1L]] - 1L
    }
    section_lines <- if (end_index > start_index) {
      lines[seq.int(start_index + 1L, end_index)]
    } else {
      character(0)
    }
    for (line in section_lines) {
      if (!grepl("^(Adjusted|Crude)[[:space:]]+", line)) next
      tokens <- strsplit(line, "[[:space:]]+")[[1L]]
      if (length(tokens) != 12L ||
          !identical(tokens[[5L]], "to") ||
          !identical(tokens[[8L]], "/") ||
          !identical(tokens[[11L]], "/")) {
        stop(
          sprintf("Unexpected CLI model row format: %s", line),
          call. = FALSE
        )
      }
      rows[[length(rows) + 1L]] <- data.frame(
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
  }
  if (length(rows) == 0L) {
    return(data.frame(
      model = character(0),
      status = character(0),
      hazard_ratio = character(0),
      ci_95_lower = character(0),
      ci_95_upper = character(0),
      celecoxib_events = character(0),
      celecoxib_n = character(0),
      comparator_events = character(0),
      comparator_n = character(0),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, rows)
}

expect_reference_separation_error <- function(
    expression, expected_terms, message, expected_label = "Adjusted") {
  observed <- expect_error_matching(
    expression,
    pattern = "separat|monotone|infinite|identif",
    message = message
  )
  assert_true(
    grepl(expected_label, observed, fixed = TRUE),
    paste0(
      message,
      " Error must identify model label '", expected_label, "'. Observed: ",
      observed
    )
  )
  generic_fallback <- grepl(
    "did not identify a specific coefficient|for model term\\(s\\)",
    observed,
    ignore.case = TRUE
  )
  assert_true(
    !generic_fallback,
    paste0(
      message,
      " Error must identify specific covariate(s), not use the generic fallback listing all terms. Observed: ",
      observed
    )
  )
  term_match <- regmatches(
    observed,
    regexec(
      "covariate\\(s\\)[[:space:]]*\\[([^]]+)\\]",
      observed,
      ignore.case = TRUE
    )
  )[[1L]]
  assert_true(
    length(term_match) == 2L && nzchar(trimws(term_match[[2L]])),
    paste0(
      message,
      " Error must include covariate(s) [...] identification. Observed: ",
      observed
    )
  )
  observed_terms <- trimws(strsplit(
    term_match[[2L]], ",", fixed = TRUE
  )[[1L]])
  assert_true(
    length(observed_terms) == length(expected_terms) &&
      setequal(observed_terms, expected_terms),
    sprintf(
      "%s Expected identifying terms [%s]; observed [%s]. Observed error: %s",
      message,
      paste(expected_terms, collapse = ", "),
      paste(observed_terms, collapse = ", "),
      observed
    )
  )
  invisible(observed)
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

expected_nsaid_planned_ids <- function() {
  c(
    age = 1002L,
    prior_ulcer = 1990L,
    prior_hypertension = 2990L,
    prior_cad = 3990L,
    prior_gi_bleed = 4990L
  )
}

outcome_estimate_columns <- function() {
  c(
    "model", "follow_up_mode", "risk_window_start",
    "hazard_ratio", "ci_95_lower", "ci_95_upper",
    "log_hr", "se_log_hr",
    "celecoxib_n", "celecoxib_events",
    "comparator_n", "comparator_events"
  )
}

contains_live_handle <- function(object) {
  if (inherits(object, "Andromeda") || inherits(object, "CohortMethodData")) {
    return(TRUE)
  }
  if (is.list(object)) {
    for (element in object) {
      if (contains_live_handle(element)) return(TRUE)
    }
  }
  FALSE
}

list_dag_scratch_dirs <- function() {
  sort(list.files(
    tempdir(),
    pattern = "^dag-baseline-covariates-",
    full.names = TRUE
  ))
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

study_planned_covariate_ids <- function(study) {
  map <- study$covariate_map
  node_to_term <- c(
    "Age at initiation" = "age",
    "Recorded prior peptic ulcer disease" = "prior_ulcer",
    "Recorded prior hypertension" = "prior_hypertension",
    "Recorded prior CAD" = "prior_cad",
    "Recorded prior GI bleeding" = "prior_gi_bleed"
  )
  assert_true(
    is.data.frame(map) &&
      all(c("node", "binding_type", "covariate_id") %in% names(map)),
    "study$covariate_map must contain node, binding_type and covariate_id."
  )
  ids <- stats::setNames(
    integer(length(node_to_term)),
    unname(node_to_term)
  )
  for (node in names(node_to_term)) {
    matches <- which(as.character(map$node) == node)
    assert_true(
      length(matches) == 1L,
      sprintf("covariate_map must contain one row for node '%s'.", node)
    )
    ids[[unname(node_to_term[[node]])]] <-
      as.integer(map$covariate_id[[matches[[1L]]]])
  }
  ids
}

study_fixture_covariates <- function(study) {
  population <- as.data.frame(study$population)
  covariates <- as.data.frame(
    dplyr::collect(study$cohort_method_data$covariates)
  )
  planned <- study_planned_covariate_ids(study)
  age_id <- as.integer(planned[["age"]])
  age_rows <- covariates[
    covariates$covariateId == age_id, , drop = FALSE
  ]
  age_match <- match(population$rowId, age_rows$rowId)
  ages <- as.numeric(age_rows$covariateValue[age_match])
  binary_names <- names(planned)[-1L]
  binary_matrix <- matrix(
    0,
    nrow = nrow(population),
    ncol = length(binary_names),
    dimnames = list(NULL, binary_names)
  )
  for (term in binary_names) {
    cov_id <- as.integer(planned[[term]])
    rows <- covariates[
      covariates$covariateId == cov_id, , drop = FALSE
    ]
    binary_matrix[, term] <- as.integer(population$rowId %in% rows$rowId)
  }
  design <- cbind(
    intercept = 1,
    treatment = as.numeric(population$treatment),
    age = ages,
    binary_matrix
  )
  list(
    population = population,
    covariates = covariates,
    planned = planned,
    ages = ages,
    binary_matrix = binary_matrix,
    design = design
  )
}

outcome_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 1000L
  add_row <- function(
      person_id, cohort_definition_id, index_date, year_of_birth,
      gender_concept_id, obs_end_offset, first_era_end_offset, bleed_offset,
      raw_gi_offsets, raw_ulcer_offsets, raw_hypertension_offsets,
      raw_cad_offsets) {
    row_index <<- row_index + 1L
    rows[[row_index]] <<- data.frame(
      person_id = as.character(person_id),
      cohort_definition_id = as.integer(cohort_definition_id),
      index_date = as.Date(index_date),
      year_of_birth = as.integer(year_of_birth),
      gender_concept_id = as.integer(gender_concept_id),
      obs_end_offset = as.integer(obs_end_offset),
      death_offset = NA_integer_,
      first_era_end_offset = as.integer(first_era_end_offset),
      bleed_offset = as.integer(bleed_offset),
      spell_style = "single",
      stringsAsFactors = FALSE
    )
    rows[[row_index]]$raw_gi_offsets <<- list(as.integer(raw_gi_offsets))
    rows[[row_index]]$raw_ulcer_offsets <<- list(as.integer(raw_ulcer_offsets))
    rows[[row_index]]$raw_hypertension_offsets <<-
      list(as.integer(raw_hypertension_offsets))
    rows[[row_index]]$raw_cad_offsets <<- list(as.integer(raw_cad_offsets))
  }
  condition_offsets <- function(flag, r, decoys = TRUE) {
    if (flag == 1L) {
      return(as.integer(switch(
        r, `1` = -500L, `2` = -800L, `3` = -60L, `4` = -10L
      )))
    }
    if (!decoys) {
      return(as.integer(if (r == 2L) 0L else integer(0)))
    }
    as.integer(switch(
      r, `1` = integer(0), `2` = 0L, `3` = 1L, `4` = integer(0)
    ))
  }
  arm_event_targets <- list(
    `1` = c(`0` = 1L, `1` = 1L, `2` = 2L, `3` = 3L, `4` = 2L),
    `0` = c(`0` = 1L, `1` = 1L, `2` = 1L, `3` = 2L, `4` = 1L)
  )
  for (arm in c(1L, 0L)) {
    cohort_definition_id <- if (arm == 1L) 1L else 2L
    for (ulcer in 0:1) {
      for (hypertension in 0:1) {
        for (cad in 0:1) {
          for (gi in 0:1) {
            score <- ulcer + hypertension + cad + gi
            event_target <- arm_event_targets[[as.character(arm)]][[
              as.character(score)
            ]]
            for (r in seq_len(4L)) {
              person_id <- person_id + 1L
              age <- 35 + ((17 * r + 13 * arm + 7 * ulcer +
                5 * hypertension + 3 * cad + 11 * gi) %% 51)
              index_date <- as.Date("2020-01-01") +
                ((19 * r + 13 * arm + 7 * ulcer +
                  5 * hypertension + 3 * cad + 11 * gi) %% 350)
              has_event <- r <= event_target
              event_day <- 20L + 10L * as.integer(
                (r + 3L * arm + 5L * ulcer + 7L * hypertension +
                  11L * cad + 13L * gi) %% 15L
              )
              is_early_stop <- arm == 1L && ulcer == 0L &&
                hypertension == 0L && cad == 0L && gi == 0L && r == 4L
              is_late_event <- arm == 1L && ulcer == 1L &&
                hypertension == 1L && cad == 1L && gi == 1L && r == 1L
              if (is_late_event) {
                event_day <- 400L
                obs_end_offset <- 450L
                first_era_end_offset <- 450L
              } else if (is_early_stop) {
                obs_end_offset <- 365L
                first_era_end_offset <- 180L
              } else {
                obs_end_offset <- if (!has_event && r == 4L) 200L else 365L
                first_era_end_offset <- obs_end_offset
              }
              raw_gi <- integer(0)
              if (gi == 1L) {
                raw_gi <- c(raw_gi, as.integer(switch(
                  r, `1` = -500L, `2` = -800L, `3` = -10L, `4` = -60L
                )))
              } else if (r == 2L) {
                raw_gi <- c(raw_gi, 0L)
              }
              if (has_event) raw_gi <- c(raw_gi, as.integer(event_day))
              add_row(
                person_id = person_id,
                cohort_definition_id = cohort_definition_id,
                index_date = index_date,
                year_of_birth = 2020L - age,
                gender_concept_id = if (person_id %% 2L == 0L) {
                  8507L
                } else {
                  8532L
                },
                obs_end_offset = obs_end_offset,
                first_era_end_offset = first_era_end_offset,
                bleed_offset = if (has_event) event_day else NA_integer_,
                raw_gi_offsets = raw_gi,
                raw_ulcer_offsets = condition_offsets(ulcer, r),
                raw_hypertension_offsets = condition_offsets(
                  hypertension, r
                ),
                raw_cad_offsets = condition_offsets(cad, r)
              )
            }
          }
        }
      }
    }
  }
  for (arm in c(1L, 0L)) {
    person_id <- person_id + 1L
    add_row(
      person_id = person_id,
      cohort_definition_id = if (arm == 1L) 1L else 2L,
      index_date = as.Date("2020-07-01"),
      year_of_birth = 2020L - (50L + 10L * arm),
      gender_concept_id = if (arm == 1L) 8507L else 8532L,
      obs_end_offset = 0L,
      first_era_end_offset = 0L,
      bleed_offset = NA_integer_,
      raw_gi_offsets = integer(0),
      raw_ulcer_offsets = integer(0),
      raw_hypertension_offsets = integer(0),
      raw_cad_offsets = integer(0)
    )
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

age_separation_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 2000L
  for (age in c(48L, 70L)) {
    for (arm in c(1L, 0L)) {
      for (ulcer in 0:1) {
        for (hypertension in 0:1) {
          for (cad in 0:1) {
            for (gi in 0:1) {
              person_id <- person_id + 1L
              row_index <- row_index + 1L
              day <- if (age == 70L) 10L else 30L
              has_bleed <- ((ulcer + hypertension + cad + gi + arm) %% 2L == 0L)
              raw_gi <- c(
                if (gi == 1L) -60L else integer(0),
                if (has_bleed) day else integer(0)
              )
              rows[[row_index]] <- data.frame(
                person_id = as.character(person_id),
                cohort_definition_id = if (arm == 1L) 1L else 2L,
                index_date = as.Date("2020-01-01"),
                year_of_birth = 2020L - age,
                gender_concept_id = if (person_id %% 2L == 0L) {
                  8507L
                } else {
                  8532L
                },
                obs_end_offset = as.integer(day),
                death_offset = NA_integer_,
                first_era_end_offset = as.integer(day),
                bleed_offset = if (has_bleed) as.integer(day) else NA_integer_,
                spell_style = "single",
                stringsAsFactors = FALSE
              )
              rows[[row_index]]$raw_gi_offsets <- list(as.integer(raw_gi))
              rows[[row_index]]$raw_ulcer_offsets <- list(
                if (ulcer == 1L) -60L else integer(0)
              )
              rows[[row_index]]$raw_hypertension_offsets <- list(
                if (hypertension == 1L) -60L else integer(0)
              )
              rows[[row_index]]$raw_cad_offsets <- list(
                if (cad == 1L) -60L else integer(0)
              )
            }
          }
        }
      }
    }
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

binary_separation_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 4000L
  for (gi in 0:1) {
    for (arm in c(1L, 0L)) {
      for (ulcer in 0:1) {
        for (hypertension in 0:1) {
          for (cad in 0:1) {
            person_id <- person_id + 1L
            row_index <- row_index + 1L
            day <- if (gi == 1L) 10L else 30L
            age <- 40L + ((7L * row_index + 5L * arm + 3L * ulcer +
              11L * hypertension + 13L * cad + 17L * gi) %% 45L)
            raw_gi <- c(if (gi == 1L) -60L else integer(0), day)
            rows[[row_index]] <- data.frame(
              person_id = as.character(person_id),
              cohort_definition_id = if (arm == 1L) 1L else 2L,
              index_date = as.Date("2020-01-01"),
              year_of_birth = 2020L - age,
              gender_concept_id = if (person_id %% 2L == 0L) {
                8507L
              } else {
                8532L
              },
              obs_end_offset = as.integer(day),
              death_offset = NA_integer_,
              first_era_end_offset = as.integer(day),
              bleed_offset = as.integer(day),
              spell_style = "single",
              stringsAsFactors = FALSE
            )
            rows[[row_index]]$raw_gi_offsets <- list(as.integer(raw_gi))
            rows[[row_index]]$raw_ulcer_offsets <- list(
              if (ulcer == 1L) -60L else integer(0)
            )
            rows[[row_index]]$raw_hypertension_offsets <- list(
              if (hypertension == 1L) -60L else integer(0)
            )
            rows[[row_index]]$raw_cad_offsets <- list(
              if (cad == 1L) -60L else integer(0)
            )
          }
        }
      }
    }
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

multi_binary_separation_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 5000L
  for (arm in c(1L, 0L)) {
    for (ulcer in 0:1) {
      for (hypertension in 0:1) {
        for (cad in 0:1) {
          for (gi in 0:1) {
            person_id <- person_id + 1L
            row_index <- row_index + 1L
            age <- 35L + ((11L * row_index + 7L * arm + 3L * ulcer +
              5L * hypertension + 9L * cad + 13L * gi) %% 47L)
            if (cad == 1L && gi == 1L) {
              day <- 10L
              bleed <- 10L
            } else if (cad == 0L && gi == 0L) {
              day <- 30L
              bleed <- 30L
            } else {
              day <- 20L
              bleed <- NA_integer_
            }
            raw_gi <- c(
              if (gi == 1L) -60L else integer(0),
              if (!is.na(bleed)) as.integer(bleed) else integer(0)
            )
            rows[[row_index]] <- data.frame(
              person_id = as.character(person_id),
              cohort_definition_id = if (arm == 1L) 1L else 2L,
              index_date = as.Date("2020-01-01"),
              year_of_birth = 2020L - age,
              gender_concept_id = if (person_id %% 2L == 0L) {
                8507L
              } else {
                8532L
              },
              obs_end_offset = as.integer(day),
              death_offset = NA_integer_,
              first_era_end_offset = as.integer(day),
              bleed_offset = if (is.na(bleed)) {
                NA_integer_
              } else {
                as.integer(bleed)
              },
              spell_style = "single",
              stringsAsFactors = FALSE
            )
            rows[[row_index]]$raw_gi_offsets <- list(as.integer(raw_gi))
            rows[[row_index]]$raw_ulcer_offsets <- list(
              if (ulcer == 1L) -60L else integer(0)
            )
            rows[[row_index]]$raw_hypertension_offsets <- list(
              if (hypertension == 1L) -60L else integer(0)
            )
            rows[[row_index]]$raw_cad_offsets <- list(
              if (cad == 1L) -60L else integer(0)
            )
          }
        }
      }
    }
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

duplicate_dag_covariate_fixture_subjects <- function() {
  subjects <- outcome_fixture_subjects()
  subjects$raw_cad_offsets <- subjects$raw_hypertension_offsets
  subjects
}

risk_set_collinearity_fixture_subjects <- function() {
  rows <- list()
  row_index <- 0L
  person_id <- 3000L
  for (age in c(50L, 70L)) {
    for (arm in c(1L, 0L)) {
      for (ulcer in 0:1) {
        for (hypertension in 0:1) {
          for (cad in 0:1) {
            for (gi in 0:1) {
              person_id <- person_id + 1L
              row_index <- row_index + 1L
              has_event <- age == 50L &&
                ((ulcer + hypertension + cad + gi) %% 2L == 0L)
              event_day <- if (gi == 1L) 20L else 30L
              day <- if (age == 70L) {
                5L
              } else if (has_event) {
                event_day
              } else {
                40L
              }
              raw_gi <- c(
                if (gi == 1L) -60L else integer(0),
                if (has_event) as.integer(event_day) else integer(0)
              )
              rows[[row_index]] <- data.frame(
                person_id = as.character(person_id),
                cohort_definition_id = if (arm == 1L) 1L else 2L,
                index_date = as.Date("2020-01-01"),
                year_of_birth = 2020L - age,
                gender_concept_id = if (person_id %% 2L == 0L) {
                  8507L
                } else {
                  8532L
                },
                obs_end_offset = as.integer(day),
                death_offset = NA_integer_,
                first_era_end_offset = as.integer(day),
                bleed_offset = if (has_event) {
                  as.integer(event_day)
                } else {
                  NA_integer_
                },
                spell_style = "single",
                stringsAsFactors = FALSE
              )
              rows[[row_index]]$raw_gi_offsets <- list(as.integer(raw_gi))
              rows[[row_index]]$raw_ulcer_offsets <- list(
                if (ulcer == 1L) -60L else integer(0)
              )
              rows[[row_index]]$raw_hypertension_offsets <- list(
                if (hypertension == 1L) -60L else integer(0)
              )
              rows[[row_index]]$raw_cad_offsets <- list(
                if (cad == 1L) -60L else integer(0)
              )
            }
          }
        }
      }
    }
  }
  subjects <- do.call(rbind, rows)
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects
}

independent_breslow_profile_drop <- function(beta1, X, time, status, ll_hat) {
  X <- as.matrix(X)
  p <- ncol(X)
  df <- data.frame(
    time = as.numeric(time),
    status = as.integer(status),
    stringsAsFactors = FALSE
  )
  for (j in seq_len(p)) {
    df[[paste0("x_", j)]] <- as.numeric(X[, j])
  }
  if (p == 1L) {
    fit <- survival::coxph(
      survival::Surv(time, status) ~ offset(beta1 * x_1),
      data = df,
      ties = "breslow"
    )
    profile_ll <- fit$loglik[[1L]]
  } else {
    rhs <- c(
      paste0("x_", seq_len(p)[-1L]),
      "offset(beta1 * x_1)"
    )
    profile_formula <- stats::as.formula(
      paste("survival::Surv(time, status) ~", paste(rhs, collapse = " + ")),
      env = environment()
    )
    captured_warnings <- character(0)
    fit <- withCallingHandlers(
      survival::coxph(
        profile_formula,
        data = df,
        ties = "breslow",
        control = survival::coxph.control(eps = 1e-09, iter.max = 50L)
      ),
      warning = function(w) {
        captured_warnings <<- c(captured_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(captured_warnings) > 0L) {
      stop(paste0(
        "Independent Breslow profile fit emitted warning(s): ",
        paste(captured_warnings, collapse = "; "), "."
      ), call. = FALSE)
    }
    profile_ll <- fit$loglik[[2L]]
  }
  as.numeric(ll_hat - profile_ll)
}

fixture_payload_subset <- function(study, keep) {
  modified <- study
  population <- study$population[keep, , drop = FALSE]
  attr(population, "metaData") <- attr(study$population, "metaData")
  modified$population <- population
  arm_summary <- study$arm_summary
  for (index in seq_len(nrow(arm_summary))) {
    treatment_value <- as.numeric(arm_summary$arm[[index]] == "celecoxib")
    in_arm <- as.numeric(population$treatment) == treatment_value
    n_at_risk <- as.integer(sum(in_arm))
    n_events <- as.integer(
      sum(in_arm & as.integer(population$outcomeCount) == 1L)
    )
    arm_summary$n_prepared[[index]] <- n_at_risk
    arm_summary$n_ingested[[index]] <- n_at_risk
    arm_summary$n_zero_days_at_risk[[index]] <- 0L
    arm_summary$n_at_risk[[index]] <- n_at_risk
    arm_summary$n_events[[index]] <- n_events
  }
  modified$arm_summary <- arm_summary
  modified
}

assert_fixture_mode_identifiable <- function(
    derived, risk_window_start, label) {
  risk_end <- as.integer(derived$available_follow_up_end_date) -
    as.integer(derived$index_date)
  event_day <- as.integer(derived$recorded_gi_bleed_date) -
    as.integer(derived$index_date)
  zero_days <- risk_end == 0L
  early_bleed <- !zero_days & !is.na(event_day) &
    event_day < risk_window_start
  short_follow_up <- !zero_days & !early_bleed &
    risk_end < risk_window_start
  retained <- !(zero_days | early_bleed | short_follow_up)
  data <- derived[retained, , drop = FALSE]
  assert_true(
    nrow(data) > 0L,
    paste0(label, ": retained population must be non-empty.")
  )
  outcomes <- as.integer(!is.na(data$recorded_gi_bleed_date))
  arm_id <- ifelse(data$cohort_definition_id == 1L, 1L, 2L)
  assert_true(
    all(c(1L, 2L) %in% arm_id) &&
      all(vapply(
        c(1L, 2L),
        function(id) any(arm_id == id & outcomes == 1L),
        logical(1)
      )),
    paste0(label, ": both arms must retain events.")
  )
  binary_columns <- c(
    "prior_peptic_ulcer", "prior_hypertension",
    "prior_cad", "prior_gi_bleed"
  )
  for (column in binary_columns) {
    values <- data[[column]]
    assert_true(
      is.logical(values) && length(unique(values)) == 2L,
      paste0(label, ": ", column, " must vary after risk-window filtering.")
    )
    for (level in c(FALSE, TRUE)) {
      assert_true(
        any(outcomes == 1L & values == level),
        sprintf("%s: %s has no events in level %s.", label, column, level)
      )
      for (id in c(1L, 2L)) {
        assert_true(
          any(outcomes == 1L & values == level & arm_id == id),
          sprintf(
            "%s: arm %d %s has no events in level %s.",
            label, id, column, level
          )
        )
      }
    }
  }
  binary_matrix <- do.call(
    cbind,
    lapply(binary_columns, function(column) as.numeric(data[[column]]))
  )
  colnames(binary_matrix) <- binary_columns
  design <- cbind(
    intercept = 1,
    treatment = as.numeric(arm_id == 1L),
    age = as.numeric(data$age_years),
    binary_matrix
  )
  assert_true(
    qr(design)$rank == ncol(design),
    sprintf(
      "%s: full design matrix must have rank %d (observed %d).",
      label, ncol(design), qr(design)$rank
    )
  )
  invisible(data)
}

verify_outcome_study <- function(
    study, expected_follow_up_mode, expected_risk_window_start, label) {
  assert_true(
    isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)) &&
      !is.null(attr(study$population, "metaData")),
    paste0(
      label,
      ": callback must receive a live handle and population metadata."
    )
  )

  planned <- resolve_nsaid_cox_covariates(study)
  expected_planned <- expected_nsaid_planned_ids()
  assert_true(
    is.integer(planned) &&
      length(planned) == 5L &&
      identical(names(planned), names(expected_planned)) &&
      identical(unname(planned), unname(expected_planned)),
    paste0(
      label,
      ": resolve_nsaid_cox_covariates() must return the five named planned integer IDs."
    )
  )

  cohorts <- as.data.frame(
    dplyr::collect(study$cohort_method_data$cohorts)
  )
  covariates <- as.data.frame(
    dplyr::collect(study$cohort_method_data$covariates)
  )
  population <- as.data.frame(study$population)
  assert_true(
    nrow(population) > 0L &&
      !anyDuplicated(population$rowId) &&
      !anyNA(population$rowId),
    paste0(label, ": population must have unique, nonmissing rowId values.")
  )

  binary_names <- names(planned)[-1L]
  age_id <- as.integer(planned[["age"]])
  age_rows <- covariates[
    covariates$covariateId == age_id, , drop = FALSE
  ]
  assert_true(
    nrow(age_rows) > 0L &&
      !anyDuplicated(age_rows$rowId) &&
      all(is.finite(age_rows$covariateValue)),
    paste0(label, ": age covariate rows must be unique and finite.")
  )
  age_match <- match(population$rowId, age_rows$rowId)
  assert_true(
    !anyNA(age_match),
    paste0(label, ": every retained population row must have an age value.")
  )
  ages <- as.numeric(age_rows$covariateValue[age_match])
  assert_true(
    all(is.finite(ages)) &&
      all(ages > 0) &&
      length(unique(ages)) > 1L,
    paste0(label, ": extracted calendar-year age must vary and be finite.")
  )

  reference_data <- data.frame(
    treatment = as.numeric(population$treatment),
    survivalTime = as.numeric(population$survivalTime),
    outcomeCount = as.integer(population$outcomeCount),
    age = ages,
    age_std = (ages - mean(ages)) / stats::sd(ages),
    stringsAsFactors = FALSE
  )
  assert_true(
    all(is.finite(reference_data$survivalTime)) &&
      all(reference_data$survivalTime > 0) &&
      all(is.finite(reference_data$treatment)) &&
      all(reference_data$outcomeCount %in% c(0L, 1L)),
    paste0(
      label,
      ": retained survivalTime, treatment and outcomeCount must be finite and valid."
    )
  )
  assert_true(
    all(c(0, 1) %in% reference_data$treatment) &&
      all(vapply(
        c(0, 1),
        function(arm_value) {
          any(
            reference_data$treatment == arm_value &
              reference_data$outcomeCount == 1L
          )
        },
        logical(1)
      )),
    paste0(label, ": both treatment arms must retain events.")
  )

  binary_emitted_counts <- integer(length(binary_names))
  names(binary_emitted_counts) <- binary_names
  for (term in binary_names) {
    cov_id <- as.integer(planned[[term]])
    rows <- covariates[
      covariates$covariateId == cov_id, , drop = FALSE
    ]
    assert_true(
      all(is.finite(rows$covariateValue)) &&
        all(rows$covariateValue == 1),
      sprintf(
        "%s: binary covariate %s (%s) must only emit value 1.",
        label, term, cov_id
      )
    )
    x <- as.integer(population$rowId %in% rows$rowId)
    binary_emitted_counts[[term]] <- sum(x)
    reference_data[[term]] <- x
    assert_true(
      length(unique(x)) == 2L,
      sprintf("%s: binary covariate %s must vary.", label, term)
    )
    for (level in c(0L, 1L)) {
      assert_true(
        any(reference_data$outcomeCount == 1L & x == level),
        sprintf(
          "%s: fixture %s must have events in level %d.",
          label, term, level
        )
      )
      for (arm_value in c(0, 1)) {
        assert_true(
          any(
            reference_data$outcomeCount == 1L &
              x == level &
              reference_data$treatment == arm_value
          ),
          sprintf(
            "%s: fixture arm %d %s must have events in level %d.",
            label, arm_value, term, level
          )
        )
      }
    }
  }
  assert_true(
    sum(binary_emitted_counts) != nrow(population),
    sprintf(
      "%s: same-analysis binary emitted counts sum to populationSize (%d), which would trigger tidyCovariateData() redundancy deletion.",
      label, nrow(population)
    )
  )

  design_matrix <- cbind(
    intercept = 1,
    treatment = reference_data$treatment,
    age = reference_data$age_std,
    as.matrix(reference_data[binary_names])
  )
  assert_true(
    qr(design_matrix)$rank == ncol(design_matrix),
    paste0(label, ": fixture design matrix must be full rank.")
  )

  adjusted_reference <- survival::coxph(
    survival::Surv(survivalTime, outcomeCount) ~
      treatment + age_std + prior_ulcer + prior_hypertension +
      prior_cad + prior_gi_bleed,
    data = reference_data,
    ties = "breslow"
  )
  crude_reference <- survival::coxph(
    survival::Surv(survivalTime, outcomeCount) ~ treatment,
    data = reference_data,
    ties = "breslow"
  )
  adjusted_coef <- stats::coef(adjusted_reference)
  crude_coef <- stats::coef(crude_reference)
  expected_reference_terms <- c(
    "treatment", "age_std", binary_names
  )
  assert_true(
    all(expected_reference_terms %in% names(adjusted_coef)) &&
      all(is.finite(unname(adjusted_coef[expected_reference_terms]))) &&
      "treatment" %in% names(crude_coef) &&
      is.finite(unname(crude_coef[["treatment"]])),
    paste0(
      label,
      ": independent Breslow Cox references must estimate finite terms."
    )
  )

  result <- fit_nsaid_outcome_models(study)
  assert_true(
    isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)),
    paste0(
      label,
      ": fitting must not close the borrowed cohort_method_data handle."
    )
  )
  assert_true(
    is.list(result) &&
      identical(
        names(result),
        c("estimates", "arm_summary", "adjusted_model", "crude_model")
      ),
    paste0(
      label,
      ": fit_nsaid_outcome_models() must return estimates, arm_summary, adjusted_model and crude_model."
    )
  )
  assert_true(
    !contains_live_handle(result),
    paste0(
      label,
      ": returned models/estimates must not retain live Andromeda or DuckDB handles."
    )
  )

  estimates <- result$estimates
  assert_true(
    is.data.frame(estimates) &&
      identical(names(estimates), outcome_estimate_columns()) &&
      nrow(estimates) == 2L &&
      identical(estimates$model, c("Adjusted", "Crude")),
    paste0(
      label,
      ": estimates must be two ordered rows with the planned 12-column schema."
    )
  )
  assert_true(
    is.character(estimates$model) &&
      is.character(estimates$follow_up_mode) &&
      is.integer(estimates$risk_window_start) &&
      all(vapply(
        estimates[c(
          "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
          "se_log_hr"
        )],
        is.double, logical(1)
      )) &&
      all(vapply(
        estimates[c(
          "celecoxib_n", "celecoxib_events", "comparator_n",
          "comparator_events"
        )],
        is.integer, logical(1)
      )),
    paste0(
      label,
      ": estimate columns must use the planned character, integer and double types."
    )
  )
  assert_true(
    all(estimates$follow_up_mode == expected_follow_up_mode) &&
      all(estimates$risk_window_start == as.integer(expected_risk_window_start)),
    sprintf(
      "%s: estimates must carry follow_up_mode='%s' and risk_window_start=%d.",
      label, expected_follow_up_mode, as.integer(expected_risk_window_start)
    )
  )
  assert_true(
    is.data.frame(result$arm_summary) &&
      nrow(result$arm_summary) == 2L &&
      identical(result$arm_summary, study$arm_summary),
    paste0(label, ": fit_nsaid_outcome_models() must return the original arm_summary.")
  )

  arms <- result$arm_summary[
    match(c(1L, 2L), result$arm_summary$cohort_definition_id),
    ,
    drop = FALSE
  ]
  expected_counts <- c(
    celecoxib_n = arms$n_at_risk[[1L]],
    celecoxib_events = arms$n_events[[1L]],
    comparator_n = arms$n_at_risk[[2L]],
    comparator_events = arms$n_events[[2L]]
  )
  for (column in names(expected_counts)) {
    assert_true(
      all(estimates[[column]] == expected_counts[[column]]),
      sprintf(
        "%s: estimate column %s must match arm_summary for both models.",
        label, column
      )
    )
  }

  assert_true(
    all(is.finite(as.matrix(estimates[c(
      "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
      "se_log_hr"
    )]))) &&
      all(estimates$hazard_ratio > 0) &&
      all(estimates$ci_95_lower > 0) &&
      all(estimates$ci_95_upper > 0) &&
      all(estimates$se_log_hr > 0) &&
      all(estimates$ci_95_lower < estimates$hazard_ratio) &&
      all(estimates$hazard_ratio < estimates$ci_95_upper),
    paste0(
      label,
      ": hazard ratios, profile intervals and standard errors must be finite, positive and ordered."
    )
  )
  assert_true(
    max(abs(estimates$hazard_ratio - exp(estimates$log_hr))) <= 1e-10,
    paste0(label, ": exp(log_hr) must match hazard_ratio within 1e-10.")
  )
  expected_se <- (
    log(estimates$ci_95_upper) - log(estimates$ci_95_lower)
  ) / (2 * stats::qnorm(0.975))
  assert_true(
    max(abs(estimates$se_log_hr - expected_se)) <= 1e-10,
    paste0(
      label,
      ": se_log_hr must match the profile CI width convention within 1e-10."
    )
  )

  assert_true(
    inherits(result$adjusted_model, "OutcomeModel") &&
      inherits(result$crude_model, "OutcomeModel") &&
      identical(result$adjusted_model$outcomeModelStatus, "OK") &&
      identical(result$crude_model$outcomeModelStatus, "OK"),
    paste0(label, ": both returned models must be successful OutcomeModel objects.")
  )
  treatment_key_adjusted <- as.character(
    result$adjusted_model$outcomeModelTreatmentVarId
  )
  expected_adjusted_keys <- c(
    treatment_key_adjusted,
    as.character(unname(planned))
  )
  adjusted_coefficient_names <- names(
    result$adjusted_model$outcomeModelCoefficients
  )
  assert_true(
    !is.null(adjusted_coefficient_names) &&
      !anyDuplicated(adjusted_coefficient_names) &&
      length(adjusted_coefficient_names) == length(expected_adjusted_keys) &&
      all(expected_adjusted_keys %in% adjusted_coefficient_names) &&
      !(result$adjusted_model$outcomeModelTreatmentVarId %in% planned),
    paste0(
      label,
      ": Adjusted coefficients must contain exactly treatment plus all five DAG covariate IDs."
    )
  )
  crude_treatment_key <- as.character(
    result$crude_model$outcomeModelTreatmentVarId
  )
  crude_coefficient_names <- names(
    result$crude_model$outcomeModelCoefficients
  )
  assert_true(
    !is.null(crude_coefficient_names) &&
      length(crude_coefficient_names) == 1L &&
      identical(crude_coefficient_names, crude_treatment_key),
    paste0(label, ": Crude coefficients must contain exactly the treatment term.")
  )
  main_effects <- result$adjusted_model$outcomeModelmainEffectEstimates
  assert_true(
    is.data.frame(main_effects) &&
      !anyDuplicated(as.character(main_effects$covariateId)) &&
      length(main_effects$covariateId) == length(unname(planned)) &&
      all(as.character(unname(planned)) %in%
        as.character(main_effects$covariateId)),
    paste0(
      label,
      ": Adjusted main-effect estimates must contain all five DAG terms and no others."
    )
  )

  model_list <- list(result$adjusted_model, result$crude_model)
  for (index in seq_along(model_list)) {
    model <- model_list[[index]]
    model_coef <- stats::coef(model)
    assert_true(
      is.numeric(model_coef) &&
        length(model_coef) == 1L &&
        is.finite(model_coef) &&
        abs(estimates$log_hr[[index]] - as.numeric(model_coef)) <=
          1e-8 * max(1, abs(as.numeric(model_coef))),
      paste0(label, ": estimate log_hr must match stats::coef(model).")
    )
    treatment_estimate <- model$outcomeModelTreatmentEstimate
    assert_true(
      is.data.frame(treatment_estimate) &&
        nrow(treatment_estimate) == 1L &&
        "seLogRr" %in% names(treatment_estimate) &&
        is.numeric(treatment_estimate$seLogRr) &&
        length(treatment_estimate$seLogRr) == 1L &&
        is.finite(treatment_estimate$seLogRr[[1L]]) &&
        treatment_estimate$seLogRr[[1L]] > 0,
      paste0(
        label,
        ": outcomeModelTreatmentEstimate must contain a finite positive seLogRr."
      )
    )
  }

  reference_beta <- c(
    treatment = unname(adjusted_coef[["treatment"]]),
    age = unname(adjusted_coef[["age_std"]])
  )
  for (term in binary_names) {
    reference_beta[[term]] <- unname(adjusted_coef[[term]])
  }
  adjusted_coefficients <- result$adjusted_model$outcomeModelCoefficients
  beta_cm_std <- c(
    treatment = unname(estimates$log_hr[
      estimates$model == "Adjusted"
    ]),
    age = unname(adjusted_coefficients[[as.character(planned[["age"]])]]) *
      (stats::sd(reference_data$age) / max(reference_data$age))
  )
  for (term in binary_names) {
    beta_cm_std[[term]] <- unname(
      adjusted_coefficients[[as.character(planned[[term]])]]
    )
  }
  assert_true(
    all(is.finite(beta_cm_std)) &&
      setequal(names(beta_cm_std), names(reference_beta)),
    paste0(
      label,
      ": all six rescaled Adjusted Cyclops coefficients must be finite and mapped."
    )
  )
  reference_beta <- reference_beta[names(beta_cm_std)]
  coefficient_tolerances <- 1e-3 * pmax(1, abs(reference_beta))
  coefficient_differences <- abs(beta_cm_std - reference_beta)
  assert_true(
    all(coefficient_differences <= coefficient_tolerances),
    sprintf(
      "%s: all six rescaled Adjusted Cyclops coefficients must match the independent Breslow reference within 1e-3 relative tolerance (max excess %.6g; term %s).",
      label,
      max(coefficient_differences - coefficient_tolerances),
      names(which.max(coefficient_differences - coefficient_tolerances))
    )
  )

  reference_log_hr <- c(
    unname(adjusted_coef[["treatment"]]),
    unname(crude_coef[["treatment"]])
  )
  observed_log_hr <- estimates$log_hr
  max_treatment_difference <- max(abs(observed_log_hr - reference_log_hr))
  assert_true(
    all(is.finite(observed_log_hr)) && max_treatment_difference <= 2e-05,
    sprintf(
      "%s: treatment log HRs must agree with survival::coxph Breslow references within 2e-05 (max difference %.6g).",
      label, max_treatment_difference
    )
  )

  model_logliks <- c(
    result$adjusted_model$outcomeModelLogLikelihood,
    result$crude_model$outcomeModelLogLikelihood
  )
  reference_logliks <- c(
    adjusted_reference$loglik[[2L]],
    crude_reference$loglik[[2L]]
  )
  assert_true(
    is.numeric(model_logliks) &&
      length(model_logliks) == 2L &&
      all(is.finite(model_logliks)) &&
      all(is.finite(reference_logliks)),
    paste0(
      label,
      ": model and independent Breslow reference log-likelihoods must be finite."
    )
  )
  loglik_differences <- abs(model_logliks - reference_logliks)
  loglik_tolerances <- 1e-4 * pmax(1, abs(reference_logliks))
  assert_true(
    all(loglik_differences <= loglik_tolerances),
    sprintf(
      "%s: Cyclops log-likelihoods must agree with independent Breslow references within 1e-4 * max(1, |ref|) (observations %s, references %s, tolerances %s).",
      label,
      paste(sprintf("%.6g", model_logliks), collapse = ", "),
      paste(sprintf("%.6g", reference_logliks), collapse = ", "),
      paste(sprintf("%.6g", loglik_tolerances), collapse = ", ")
    )
  )

  assert_true(
    anyDuplicated(
      population$survivalTime[population$outcomeCount == 1L]
    ) > 0L,
    paste0(
      label,
      ": retained population must contain tied event times for profile-likelihood CI cutoff parity."
    )
  )
  target_profile_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  profile_X <- cbind(
    treatment = reference_data$treatment,
    age = reference_data$age_std,
    as.matrix(reference_data[binary_names])
  )
  colnames(profile_X) <- c("treatment", "age", binary_names)
  adjusted_row <- estimates[estimates$model == "Adjusted", , drop = FALSE]
  crude_row <- estimates[estimates$model == "Crude", , drop = FALSE]
  profile_specs <- list(
    list(
      name = "Adjusted lower",
      beta1 = log(adjusted_row$ci_95_lower[[1L]]),
      X = profile_X,
      ll_hat = adjusted_reference$loglik[[2L]]
    ),
    list(
      name = "Adjusted upper",
      beta1 = log(adjusted_row$ci_95_upper[[1L]]),
      X = profile_X,
      ll_hat = adjusted_reference$loglik[[2L]]
    ),
    list(
      name = "Crude lower",
      beta1 = log(crude_row$ci_95_lower[[1L]]),
      X = profile_X[, "treatment", drop = FALSE],
      ll_hat = crude_reference$loglik[[2L]]
    ),
    list(
      name = "Crude upper",
      beta1 = log(crude_row$ci_95_upper[[1L]]),
      X = profile_X[, "treatment", drop = FALSE],
      ll_hat = crude_reference$loglik[[2L]]
    )
  )
  profile_residuals <- vapply(profile_specs, function(spec) {
    drop <- independent_breslow_profile_drop(
      beta1 = spec$beta1,
      X = spec$X,
      time = reference_data$survivalTime,
      status = reference_data$outcomeCount,
      ll_hat = spec$ll_hat
    )
    abs(drop - target_profile_drop)
  }, numeric(1))
  assert_true(
    all(is.finite(profile_residuals)) &&
      all(profile_residuals <= 5e-3),
    sprintf(
      "%s: all four tied-event treatment profile-likelihood CI endpoints must satisfy the independent Breslow cutoff within 5e-3 (max residual %.6g).",
      label, max(profile_residuals)
    )
  )

  list(
    estimates = estimates,
    result = result,
    planned = planned,
    population = population,
    covariates = covariates,
    cohorts = cohorts,
    reference_data = reference_data,
    adjusted_reference = adjusted_reference,
    crude_reference = crude_reference,
    binary_names = binary_names,
    reference_beta = reference_beta,
    beta_cm_std = beta_cm_std,
    profile_residuals = profile_residuals,
    treatment_max_difference = max_treatment_difference
  )
}

run_stage4_helper_checks <- function() {
  assert_true(
    identical(
      .nsaid_outcome_term_name("Age at initiation", "demographics"),
      "age"
    ),
    "demographics node must map to term 'age'."
  )
  expected_capr_terms <- c(
    `Recorded prior peptic ulcer disease` = "prior_ulcer",
    `Recorded prior hypertension` = "prior_hypertension",
    `Recorded prior CAD` = "prior_cad",
    `Recorded prior GI bleeding` = "prior_gi_bleed"
  )
  for (node in names(expected_capr_terms)) {
    assert_true(
      identical(
        .nsaid_outcome_term_name(node, "capr"),
        unname(expected_capr_terms[[node]])
      ),
      sprintf("Capr node '%s' must map to its canonical short term name.", node)
    )
  }
  assert_true(
    identical(
      .nsaid_outcome_term_name("Recorded prior heart failure", "capr"),
      "prior_heart_failure"
    ),
    "Fallback term names must strip 'Recorded ', lowercase and snake_case."
  )
  assert_true(
    identical(
      .nsaid_outcome_term_name("Recorded Chronic Kidney Disease!", "capr"),
      "chronic_kidney_disease"
    ),
    "Fallback term names must replace non-alphanumeric runs and trim underscores."
  )
  assert_true(
    identical(
      .nsaid_outcome_term_name("RECORDED Heart Failure", "capr"),
      "heart_failure"
    ),
    "Fallback prefix stripping must be case-insensitive."
  )
  for (node in c("Recorded treatment", "Recorded age", "Recorded ...", "")) {
    expect_error_matching(
      .nsaid_outcome_term_name(node, "capr"),
      pattern = "empty|reserved|treatment|age|missing|blank|invalid|node|term",
      message = "Invalid capr fallback term names must be rejected."
    )
  }
  expect_error_matching(
    .nsaid_outcome_term_name("Age at initiation", "other"),
    pattern = "binding_type|unsupported|demographics|capr|invalid",
    message = "Unsupported binding_type values must be rejected."
  )

  for (mode in c("on_treatment", "itt_365")) {
    assert_true(
      identical(.nsaid_outcome_validate_follow_up_mode(mode), mode),
      "Valid follow_up_mode values must be returned unchanged."
    )
  }
  for (value in list(
    "on", "itt", "bad", NA_character_, NULL,
    c("on_treatment", "itt_365")
  )) {
    label <- if (is.null(value)) {
      "<NULL>"
    } else {
      paste(as.character(value), collapse = ",")
    }
    expect_error_matching(
      .nsaid_outcome_validate_follow_up_mode(value),
      pattern = "follow_up_mode|on_treatment|itt_365|invalid",
      message = sprintf(
        "Invalid follow_up_mode %s must be rejected without partial matching.",
        label
      ),
      mentions = "follow_up_mode"
    )
  }
  for (value in list(1L, 46L, 2.0)) {
    assert_true(
      identical(
        .nsaid_outcome_validate_risk_window_start(value),
        as.integer(value)
      ),
      "Valid whole-number risk_window_start values must coerce to integer(1)."
    )
  }
  for (value in list(
    0L, -1L, 1.5, NA_real_, NULL, Inf, "46",
    .Machine$integer.max + 1
  )) {
    label <- if (is.null(value)) {
      "<NULL>"
    } else {
      paste(as.character(value), collapse = ",")
    }
    expect_error_matching(
      .nsaid_outcome_validate_risk_window_start(value),
      pattern = "risk_window_start|positive|whole|integer|finite|missing",
      message = sprintf("Invalid risk_window_start %s must be rejected.", label),
      mentions = "risk_window_start"
    )
  }

  primary_map <- data.frame(
    node = c(
      "Age at initiation",
      "Recorded prior peptic ulcer disease",
      "Recorded prior hypertension",
      "Recorded prior CAD",
      "Recorded prior GI bleeding"
    ),
    binding_type = c("demographics", rep("capr", 4L)),
    covariate_id = c(1002L, 1990L, 2990L, 3990L, 4990L),
    value_type = c("continuous", rep("binary", 4L)),
    stringsAsFactors = FALSE
  )
  resolved <- .nsaid_outcome_resolve_covariate_map(primary_map)
  expected_planned <- expected_nsaid_planned_ids()
  expected_nodes <- c(
    age = "Age at initiation",
    prior_ulcer = "Recorded prior peptic ulcer disease",
    prior_hypertension = "Recorded prior hypertension",
    prior_cad = "Recorded prior CAD",
    prior_gi_bleed = "Recorded prior GI bleeding"
  )
  assert_true(
    is.list(resolved) &&
      identical(
        names(resolved),
        c("planned_ids", "planned_nodes", "binary_names")
      ) &&
      identical(resolved$planned_ids, expected_planned) &&
      identical(resolved$planned_nodes, expected_nodes) &&
      identical(
        resolved$binary_names,
        c(
          "prior_ulcer", "prior_hypertension", "prior_cad",
          "prior_gi_bleed"
        )
      ),
    "resolve_covariate_map() must return aligned planned IDs, nodes and binary names."
  )

  alt_map <- data.frame(
    node = c("Age at initiation", "Recorded prior heart failure"),
    binding_type = c("demographics", "capr"),
    covariate_id = c(1002L, 5990L),
    value_type = c("continuous", "binary"),
    stringsAsFactors = FALSE
  )
  alt_resolved <- .nsaid_outcome_resolve_covariate_map(alt_map)
  assert_true(
    identical(
      alt_resolved$planned_ids,
      c(age = 1002L, prior_heart_failure = 5990L)
    ) &&
      identical(alt_resolved$binary_names, "prior_heart_failure") &&
      identical(
        alt_resolved$planned_nodes,
        c(
          age = "Age at initiation",
          prior_heart_failure = "Recorded prior heart failure"
        )
      ),
    "Alternative capr nodes must use deterministic sanitized fallback names."
  )

  malformed_maps <- list(
    list(
      label = "missing required map columns",
      map = data.frame(
        node = "Age at initiation",
        binding_type = "demographics",
        stringsAsFactors = FALSE
      ),
      pattern = "covariate_map|column|node|binding_type|covariate_id|data.frame"
    ),
    list(
      label = "missing demographics row",
      map = primary_map[
        primary_map$binding_type != "demographics", , drop = FALSE
      ],
      pattern = "covariate_map|demographic|age|one|missing"
    ),
    list(
      label = "zero capr rows",
      map = primary_map[
        primary_map$binding_type == "demographics", , drop = FALSE
      ],
      pattern = "covariate_map|capr|binary|at least|one|>=|empty"
    ),
    list(
      label = "unsupported binding_type",
      map = transform(primary_map, binding_type = c(
        "demographics", "capr", "capr", "capr", "other"
      )),
      pattern = "covariate_map|binding_type|unsupported|demographics|capr|invalid"
    ),
    list(
      label = "invalid value_type",
      map = transform(primary_map, value_type = c(
        "continuous", "continuous", "binary", "binary", "binary"
      )),
      pattern = "covariate_map|value_type|continuous|binary|invalid"
    ),
    list(
      label = "duplicate covariate IDs",
      map = transform(primary_map, covariate_id = c(
        1002L, 1002L, 2990L, 3990L, 4990L
      )),
      pattern = "covariate_map|duplicate|distinct|unique|collision|same|conflict"
    ),
    list(
      label = "non-positive covariate ID",
      map = transform(primary_map, covariate_id = c(
        1002L, 0L, 2990L, 3990L, 4990L
      )),
      pattern = "covariate_map|covariate_id|positive|whole|finite|integer|invalid"
    ),
    list(
      label = "fractional covariate ID",
      map = transform(primary_map, covariate_id = c(
        1002L, 1990.5, 2990L, 3990L, 4990L
      )),
      pattern = "covariate_map|covariate_id|positive|whole|finite|integer|invalid"
    ),
    list(
      label = "duplicate fallback term names",
      map = data.frame(
        node = c(
          "Age at initiation",
          "Recorded Heart Failure",
          "Recorded heart failure!"
        ),
        binding_type = c("demographics", "capr", "capr"),
        covariate_id = c(1002L, 5990L, 6990L),
        value_type = c("continuous", "binary", "binary"),
        stringsAsFactors = FALSE
      ),
      pattern = "covariate_map|duplicate|term|unique|collision|same"
    )
  )
  for (case in malformed_maps) {
    expect_error_matching(
      .nsaid_outcome_resolve_covariate_map(case$map),
      pattern = case$pattern,
      message = sprintf(
        "resolve_covariate_map() must reject malformed map: %s.",
        case$label
      )
    )
  }
  invisible(TRUE)
}

run_nsaid_outcome_model_checks <- function() {
  required_packages <- c(
    "CohortMethod", "Cyclops", "Andromeda", "DBI", "duckdb", "dplyr",
    "survival"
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

  scratch_root <- tempfile("nsaid-outcome-models-")
  dir.create(scratch_root, mode = "0700")
  Sys.chmod(scratch_root, mode = "0700")
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)
  old_options <- options(errorReportFileLocation = scratch_root)
  on.exit(options(old_options), add = TRUE)

  run_stage4_helper_checks()

  scratch_dirs_before <- list_dag_scratch_dirs()

  subjects <- outcome_fixture_subjects()
  zero_person_ids <- subjects$person_id[subjects$obs_end_offset == 0L]
  derived <- fixture_env$fixture_derived(subjects)
  retained <- derived$available_follow_up_end_date > derived$index_date
  events <- !is.na(derived$recorded_gi_bleed_date)
  assert_true(
    nrow(subjects) == 130L &&
      all(format(subjects$index_date, "%Y") == "2020") &&
      all(subjects$spell_style == "single") &&
      length(zero_person_ids) == 2L &&
      sum(retained) == 128L &&
      all(as.integer(table(
        derived$cohort_definition_id[retained]
      )) == 64L) &&
      sum(
        retained & events & derived$cohort_definition_id == 1L
      ) == 30L &&
      sum(
        retained & events & derived$cohort_definition_id == 2L
      ) == 20L &&
      all(as.integer(table(
        derived$cohort_definition_id[!retained]
      )) == 1L) &&
      any(
        subjects$obs_end_offset > 0L & subjects$obs_end_offset < 365L &
          is.na(subjects$bleed_offset)
      ),
    "Fixture generator must produce 64 at-risk subjects and 30/20 ITT events per arm with one zero-time row per arm."
  )
  for (column in c(
    "raw_ulcer_offsets", "raw_hypertension_offsets", "raw_cad_offsets"
  )) {
    offsets <- unlist(subjects[[column]], use.names = FALSE)
    assert_true(
      any(offsets == -500L) &&
        any(offsets == -800L) &&
        any(offsets == 0L) &&
        any(offsets == 1L),
      sprintf(
        "Fixture %s must include historical <-365 offsets and day-0/day-1 decoys.",
        column
      )
    )
  }
  gi_offsets <- unlist(subjects$raw_gi_offsets, use.names = FALSE)
  assert_true(
    any(gi_offsets == -500L) &&
      any(gi_offsets == -800L) &&
      any(gi_offsets == 0L) &&
      !any(gi_offsets == 1L),
    "Fixture raw_gi_offsets must include historical prior offsets and a day-0 decoy, but never an unintended day-1 event."
  )
  prior_checks <- list(
    prior_peptic_ulcer = subjects$raw_ulcer_offsets,
    prior_hypertension = subjects$raw_hypertension_offsets,
    prior_cad = subjects$raw_cad_offsets,
    prior_gi_bleed = subjects$raw_gi_offsets
  )
  for (column in names(prior_checks)) {
    expected_prior <- vapply(
      prior_checks[[column]],
      function(offsets) any(!is.na(offsets) & offsets < 0L),
      logical(1)
    )
    assert_true(
      identical(derived[[column]], expected_prior),
      sprintf(
        "Stage 3 derivation must define %s only from pre-index (<0) raw offsets.",
        column
      )
    )
  }
  assert_true(
    identical(sort(unique(subjects$gender_concept_id)), c(8507L, 8532L)) &&
      all(table(
        subjects$gender_concept_id,
        subjects$cohort_definition_id
      ) > 0L),
    "Fixture must alternate gender_concept_id 8507/8532 in both arms for proxy extraction."
  )

  late_rows <- which(vapply(
    subjects$raw_gi_offsets,
    function(offsets) any(offsets == 400L),
    logical(1)
  ))
  assert_true(
    length(late_rows) == 1L,
    "Fixture must contain exactly one day-400 GI event subject."
  )
  late_row <- late_rows[[1L]]
  late_person <- subjects$person_id[[late_row]]
  late_gi_offsets <- subjects$raw_gi_offsets[[late_row]]
  assert_true(
    subjects$cohort_definition_id[[late_row]] == 1L &&
      subjects$obs_end_offset[[late_row]] == 450L &&
      subjects$first_era_end_offset[[late_row]] == 450L &&
      all(late_gi_offsets[late_gi_offsets >= 1L] == 400L) &&
      any(late_gi_offsets < 0L),
    "Day-400 subject must have no earlier positive GI offset, a prior GI bleed and 450-day follow-up."
  )
  derived_on_treatment <- fixture_env$fixture_derived(
    subjects, "on_treatment"
  )
  late_itt_row <- derived[derived$person_id == late_person, , drop = FALSE]
  late_on_row <- derived_on_treatment[
    derived_on_treatment$person_id == late_person, , drop = FALSE
  ]
  assert_true(
    nrow(late_itt_row) == 1L &&
      nrow(late_on_row) == 1L &&
      is.na(late_itt_row$recorded_gi_bleed_date[[1L]]) &&
      !is.na(late_on_row$recorded_gi_bleed_date[[1L]]) &&
      as.integer(
        late_on_row$recorded_gi_bleed_date[[1L]] -
          late_on_row$index_date[[1L]]
      ) == 400L &&
      as.integer(
        late_on_row$available_follow_up_end_date[[1L]] -
          late_on_row$index_date[[1L]]
      ) == 450L,
    "Day-400 event must be censored by ITT day 365 and retained in uncapped on-treatment follow-up."
  )
  early_rows <- which(
    subjects$first_era_end_offset == 180L &
      subjects$obs_end_offset == 365L
  )
  assert_true(
    length(early_rows) == 1L,
    "Fixture must contain exactly one early on-treatment stop at day 180."
  )
  early_row <- early_rows[[1L]]
  early_person <- subjects$person_id[[early_row]]
  assert_true(
    !any(subjects$raw_gi_offsets[[early_row]] >= 1L),
    "Early on-treatment-stop subject must be event-free so ITT's event difference is not canceled."
  )
  early_itt_row <- derived[derived$person_id == early_person, , drop = FALSE]
  early_on_row <- derived_on_treatment[
    derived_on_treatment$person_id == early_person, , drop = FALSE
  ]
  assert_true(
    is.na(early_itt_row$recorded_gi_bleed_date[[1L]]) &&
      is.na(early_on_row$recorded_gi_bleed_date[[1L]]) &&
      as.integer(
        early_on_row$available_follow_up_end_date[[1L]] -
          early_on_row$index_date[[1L]]
      ) == 180L &&
      as.integer(
        early_itt_row$available_follow_up_end_date[[1L]] -
          early_itt_row$index_date[[1L]]
      ) == 365L,
    "Early on-treatment stop must censor at day 180 without altering event counts."
  )
  derived_event_offsets <- as.integer(
    derived$recorded_gi_bleed_date[events] - derived$index_date[events]
  )
  assert_true(
    any(derived_event_offsets < 46L) &&
      any(derived_event_offsets >= 46L) &&
      max(derived_event_offsets) >= 50L &&
      anyDuplicated(derived_event_offsets) > 0L,
    "Fixture ITT events must include pre-day-46, post-day-46 and tied event days."
  )
  crossed_counts <- table(
    derived$cohort_definition_id[retained],
    derived$prior_peptic_ulcer[retained],
    derived$prior_hypertension[retained],
    derived$prior_cad[retained],
    derived$prior_gi_bleed[retained]
  )
  assert_true(
    all(dim(crossed_counts) == c(2L, 2L, 2L, 2L, 2L)) &&
      all(as.integer(crossed_counts) == 4L),
    "Retained fixture must be fully crossed: arm x 16 binary combinations x 4 replicates."
  )
  for (mode in c("itt_365", "on_treatment")) {
    for (risk_start in c(1L, 46L)) {
      mode_derived <- fixture_env$fixture_derived(subjects, mode)
      assert_fixture_mode_identifiable(
        mode_derived,
        risk_start,
        sprintf("Fixture %s risk_window_start=%d", mode, risk_start)
      )
    }
  }

  graph <- build_review_causal_graph()
  db_path <- file.path(scratch_root, "fixture.duckdb")
  create_fixture_db(db_path = db_path, subjects = subjects)
  Sys.chmod(db_path, mode = "0444")
  assert_source_mode_read_only(db_path, "Primary outcome model")
  source_hash_before <- source_md5(db_path)
  source_snapshot_before <- read_source_snapshot(db_path)
  assert_pristine_source_snapshot(
    source_snapshot_before, "Primary outcome model"
  )

  main_result <- with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    run = function(study) {
      verified <- verify_outcome_study(
        study = study,
        expected_follow_up_mode = "on_treatment",
        expected_risk_window_start = 1L,
        label = "Primary on-treatment outcome model"
      )
      result <- verified$result
      estimates <- verified$estimates
      planned <- verified$planned
      population <- verified$population
      covariates <- verified$covariates

      zero_rows <- verified$cohorts[
        verified$cohorts$personId %in% zero_person_ids, , drop = FALSE
      ]
      assert_true(
        nrow(population) == 128L &&
          !anyDuplicated(population$rowId) &&
          nrow(zero_rows) == 2L &&
          !any(zero_rows$rowId %in% population$rowId),
        "Zero-time fixture rows must be excluded from the fitted population."
      )
      assert_true(
        any(
          population$outcomeCount == 1L &
            population$survivalTime == 400
        ),
        "Primary on-treatment population must retain the day-400 event."
      )
      main_arm_summary <- result$arm_summary[
        match(c(1L, 2L), result$arm_summary$cohort_definition_id),
        ,
        drop = FALSE
      ]
      assert_true(
        identical(
          as.integer(main_arm_summary$n_at_risk),
          c(64L, 64L)
        ) &&
          identical(
            as.integer(main_arm_summary$n_events),
            c(31L, 20L)
          ),
        "Primary on-treatment fixture arm_summary must reconcile to 64 at-risk subjects and 31/20 events."
      )

      age_id <- as.integer(planned[["age"]])
      ulcer_id <- as.integer(planned[["prior_ulcer"]])
      cad_id <- as.integer(planned[["prior_cad"]])
      gi_id <- as.integer(planned[["prior_gi_bleed"]])

      no_arm_population <- study$population
      no_arm_population$outcomeCount[
        no_arm_population$treatment == 0
      ] <- 0L
      attr(no_arm_population, "metaData") <-
        attr(study$population, "metaData")
      no_arm_summary <- study$arm_summary
      no_arm_summary$n_events[
        no_arm_summary$cohort_definition_id == 2L
      ] <- 0L
      no_arm_study <- study
      no_arm_study$population <- no_arm_population
      no_arm_study$arm_summary <- no_arm_summary
      no_arm_error <- expect_error_matching(
        fit_nsaid_outcome_models(no_arm_study),
        pattern = "event",
        message = "Pre-fit validation must reject an arm with no events.",
        mentions = "event"
      )
      assert_true(
        grepl(
          "comparator|non[_-]?selective|arm[[:space:]]*2|cohort[_-]?definition[[:space:]]*2",
          no_arm_error,
          ignore.case = TRUE
        ),
        "No-event pre-fit error must identify the affected comparator arm."
      )

      covariate_cases <- list(
        list(term = "prior_ulcer", cov_id = ulcer_id, token = "ulcer"),
        list(term = "prior_cad", cov_id = cad_id, token = "cad")
      )
      for (spec in covariate_cases) {
        positive_ids <- covariates$rowId[
          covariates$covariateId == spec$cov_id &
            covariates$covariateValue == 1
        ]
        assert_true(
          length(positive_ids) > 0L,
          sprintf("Fixture must contain subjects positive for %s.", spec$term)
        )
        absent_study <- fixture_payload_subset(
          study = study,
          keep = !(study$population$rowId %in% positive_ids)
        )
        constant_study <- fixture_payload_subset(
          study = study,
          keep = study$population$rowId %in% positive_ids
        )
        for (case in list(
          list(label = "absent", payload = absent_study),
          list(label = "constant", payload = constant_study)
        )) {
          retained_covariates <- covariates[
            covariates$rowId %in% case$payload$population$rowId, ,
            drop = FALSE
          ]
          retained_ages <- retained_covariates$covariateValue[
            retained_covariates$covariateId == age_id
          ]
          assert_true(
            all(case$payload$arm_summary$n_at_risk > 0L) &&
              all(case$payload$arm_summary$n_events > 0L) &&
              length(unique(retained_ages)) > 1L &&
              all(is.finite(retained_ages)),
            sprintf(
              "The %s-%s pre-fit payload must keep arms, events and age variation intact.",
              case$label, spec$term
            )
          )
          observed <- expect_error_matching(
            fit_nsaid_outcome_models(case$payload),
            pattern = "var|constant|degenerate|level|event|both|same|unestimable",
            message = sprintf(
              "Pre-fit validation must reject a %s-%s covariate.",
              case$label, spec$term
            )
          )
          assert_true(
            grepl(spec$token, observed, ignore.case = TRUE) &&
              grepl(as.character(spec$cov_id), observed, fixed = TRUE),
            sprintf(
              "The %s-%s error must cite covariate name and ID %s; observed: %s",
              case$label, spec$term, spec$cov_id, observed
            )
          )
        }
      }

      gi_rows <- covariates[
        covariates$covariateId == gi_id, , drop = FALSE
      ]
      gi_positive_ids <- gi_rows$rowId[gi_rows$covariateValue == 1]
      gi_binary <- as.integer(
        study$population$rowId %in% gi_positive_ids
      )
      sparse_population <- study$population
      sparse_population$outcomeCount[
        sparse_population$rowId %in% gi_positive_ids
      ] <- 0L
      attr(sparse_population, "metaData") <-
        attr(study$population, "metaData")
      sparse_arm_summary <- study$arm_summary
      for (index in seq_len(nrow(sparse_arm_summary))) {
        treatment_value <- as.numeric(
          sparse_arm_summary$arm[[index]] == "celecoxib"
        )
        in_arm <- as.numeric(sparse_population$treatment) == treatment_value
        sparse_arm_summary$n_events[[index]] <- as.integer(
          sum(in_arm & sparse_population$outcomeCount == 1L)
        )
      }
      sparse_study <- study
      sparse_study$population <- sparse_population
      sparse_study$arm_summary <- sparse_arm_summary
      sparse_design <- study_fixture_covariates(study)
      other_binary_ids <- planned[c(
        "prior_ulcer", "prior_hypertension", "prior_cad"
      )]
      other_level_events_ok <- all(vapply(
        names(other_binary_ids),
        function(term) {
          cov_rows <- covariates[
            covariates$covariateId == other_binary_ids[[term]], ,
            drop = FALSE
          ]
          x <- as.integer(
            sparse_population$rowId %in% cov_rows$rowId
          )
          all(vapply(
            c(0L, 1L),
            function(level) {
              any(
                sparse_population$outcomeCount == 1L & x == level
              )
            },
            logical(1)
          ))
        },
        logical(1)
      ))
      assert_true(
        length(unique(gi_binary)) == 2L &&
          any(sparse_population$outcomeCount == 1L & gi_binary == 0L) &&
          !any(sparse_population$outcomeCount == 1L & gi_binary == 1L) &&
          all(sparse_arm_summary$n_events > 0L) &&
          length(unique(sparse_design$ages)) > 1L &&
          qr(sparse_design$design)$rank == ncol(sparse_design$design) &&
          other_level_events_ok,
        "Sparse-level payload must retain variation, full rank, arms and events, but have zero prior_gi_bleed=1 events."
      )
      sparse_error <- expect_error_matching(
        fit_nsaid_outcome_models(sparse_study),
        pattern = "event|level|unestimable|recorded",
        message = "Pre-fit validation must reject a binary covariate with zero events in level 1."
      )
      assert_true(
        (
          grepl("prior_gi_bleed", sparse_error, ignore.case = TRUE) ||
            grepl("prior gi bleeding", sparse_error, ignore.case = TRUE)
        ) &&
          grepl(as.character(gi_id), sparse_error, fixed = TRUE) &&
          grepl("level\\s*['\"]?1", sparse_error, perl = TRUE, ignore.case = TRUE),
        sprintf(
          "Sparse prior_gi_bleed error must cite the covariate, ID %s and level 1; observed: %s",
          gi_id, sparse_error
        )
      )

      for (value in list("on", "bad", NA_character_, NULL)) {
        label <- if (is.null(value)) {
          "<NULL>"
        } else {
          as.character(value)
        }
        bad_study <- study
        bad_study$follow_up_mode <- value
        expect_error_matching(
          fit_nsaid_outcome_models(bad_study),
          pattern = "follow_up_mode|on_treatment|itt_365|invalid",
          message = sprintf(
            "Invalid study follow_up_mode %s must be rejected.", label
          ),
          mentions = "follow_up_mode"
        )
      }
      for (value in list(0L, 1.5, NA_real_, NULL)) {
        label <- if (is.null(value)) {
          "<NULL>"
        } else {
          as.character(value)
        }
        bad_study <- study
        bad_study$risk_window_start <- value
        expect_error_matching(
          fit_nsaid_outcome_models(bad_study),
          pattern = "risk_window_start|positive|whole|integer|finite|missing",
          message = sprintf(
            "Invalid study risk_window_start %s must be rejected.", label
          ),
          mentions = "risk_window_start"
        )
      }
      renamed_mode_study <- study
      names(renamed_mode_study)[
        names(renamed_mode_study) == "follow_up_mode"
      ] <- "follow_up_mode_extra"
      expect_error_matching(
        fit_nsaid_outcome_models(renamed_mode_study),
        pattern = "follow_up_mode|missing|invalid",
        message = "A study whose required follow_up_mode field is renamed with a suffix must be rejected (no $ partial matching).",
        mentions = "follow_up_mode"
      )
      renamed_risk_study <- study
      names(renamed_risk_study)[
        names(renamed_risk_study) == "risk_window_start"
      ] <- "risk_window_start_extra"
      expect_error_matching(
        fit_nsaid_outcome_models(renamed_risk_study),
        pattern = "risk_window_start|missing|invalid",
        message = "A study whose required risk_window_start field is renamed with a suffix must be rejected (no $ partial matching).",
        mentions = "risk_window_start"
      )

      map <- study$covariate_map
      malformed_study_maps <- list(
        list(
          label = "missing demographics row",
          map = map[map$binding_type != "demographics", , drop = FALSE],
          pattern = "covariate_map|demographic|age|one|missing"
        ),
        list(
          label = "zero capr rows",
          map = map[map$binding_type == "demographics", , drop = FALSE],
          pattern = "covariate_map|capr|binary|at least|one|>=|empty"
        ),
        list(
          label = "duplicate covariate IDs",
          map = {
            bad_map <- map
            capr_row <- which(bad_map$binding_type == "capr")[[1L]]
            bad_map$covariate_id[[capr_row]] <- age_id
            bad_map
          },
          pattern = "duplicate|distinct|unique|collision|same|conflict"
        )
      )
      for (case in malformed_study_maps) {
        bad_study <- study
        bad_study$covariate_map <- case$map
        expect_error_matching(
          fit_nsaid_outcome_models(bad_study),
          pattern = case$pattern,
          message = sprintf(
            "Malformed study covariate_map (%s) must be rejected.", case$label
          )
        )
      }
      bad_study <- study
      bad_study$covariate_map <- NULL
      expect_error_matching(
        fit_nsaid_outcome_models(bad_study),
        pattern = "covariate_map|map|data.frame|missing",
        message = "Missing/NULL study covariate_map must be rejected.",
        mentions = "covariate_map"
      )
      bad_study <- study
      bad_study$population <- as.data.frame(study$population)
      attr(bad_study$population, "metaData") <- NULL
      expect_error_matching(
        fit_nsaid_outcome_models(bad_study),
        pattern = "metaData|metadata|population",
        message = "Population missing its cohort metadata attribute must be rejected.",
        mentions = "population"
      )
      expect_error_matching(
        fit_nsaid_outcome_models(NULL),
        pattern = "study|list",
        message = "Non-list study payloads must be rejected."
      )
      bad_study <- study
      bad_study$cohort_method_data <- NULL
      expect_error_matching(
        fit_nsaid_outcome_models(bad_study),
        pattern = "cohort_method_data|live|handle",
        message = "NULL cohort_method_data handle must be rejected.",
        mentions = "cohort_method_data"
      )
      bad_study <- study
      bad_study$cohort_method_data <- structure(
        list(), class = "CohortMethodData"
      )
      expect_error_matching(
        fit_nsaid_outcome_models(bad_study),
        pattern = "cohort_method_data|live|handle|Andromeda",
        message = "Invalid/closing CohortMethodData handle must be rejected.",
        mentions = "cohort_method_data"
      )

      known_args <- CohortMethod::createFitOutcomeModelArgs(
        modelType = "cox",
        stratified = FALSE,
        inversePtWeighting = FALSE,
        bootstrapCi = FALSE,
        profileBounds = NULL,
        prior = Cyclops::createPrior(
          priorType = "none",
          useCrossValidation = FALSE
        ),
        control = Cyclops::createControl(
          threads = 1L,
          tolerance = 2e-07,
          noiseLevel = "quiet"
        )
      )
      known_args$useCovariates <- TRUE
      known_args$includeCovariateIds <- unname(planned)
      known_fit <- CohortMethod::fitOutcomeModel(
        population = study$population,
        cohortMethodData = study$cohort_method_data,
        fitOutcomeModelArgs = known_args
      )
      assert_true(
        identical(known_fit$outcomeModelStatus, "OK"),
        "Known direct CohortMethod fit must succeed for validator checks."
      )
      known_coefficient_names <- names(
        known_fit$outcomeModelCoefficients
      )
      known_treatment_key <- as.character(
        known_fit$outcomeModelTreatmentVarId
      )
      assert_true(
        !is.null(known_coefficient_names) &&
          length(known_coefficient_names) == 6L &&
          all(c(
            known_treatment_key,
            as.character(unname(planned))
          ) %in% known_coefficient_names),
        "Known direct CohortMethod fit must retain treatment plus all five DAG terms."
      )

      good_row <- summarize_nsaid_cox_fit(
        model = known_fit,
        label = "Adjusted",
        expected_covariate_ids = unname(planned),
        arm_summary = study$arm_summary
      )
      assert_true(
        is.data.frame(good_row) &&
          nrow(good_row) == 1L &&
          identical(names(good_row), outcome_estimate_columns()) &&
          identical(good_row$model, "Adjusted") &&
          identical(good_row$follow_up_mode, "on_treatment") &&
          identical(good_row$risk_window_start, 1L) &&
          all(is.finite(as.matrix(good_row[c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
            "se_log_hr"
          )]))) &&
          good_row$ci_95_lower < good_row$hazard_ratio &&
          good_row$hazard_ratio < good_row$ci_95_upper &&
          good_row$se_log_hr > 0,
        "summarize_nsaid_cox_fit() must summarize a known valid 5-covariate fit with default metadata."
      )
      good_row_expected_se <- (
        log(good_row$ci_95_upper) - log(good_row$ci_95_lower)
      ) / (2 * stats::qnorm(0.975))
      assert_true(
        abs(good_row$se_log_hr - good_row_expected_se) <= 1e-10 &&
          abs(good_row$hazard_ratio - exp(good_row$log_hr)) <= 1e-10,
        "Valid summary row must satisfy the planned HR/log_hr and se/profile-CI identities."
      )
      optional_main_effects <- known_fit
      optional_main_effects$outcomeModelmainEffectEstimates <- NULL
      optional_main_effect_row <- summarize_nsaid_cox_fit(
        model = optional_main_effects,
        label = "Adjusted",
        expected_covariate_ids = unname(planned),
        arm_summary = study$arm_summary
      )
      assert_true(
        is.data.frame(optional_main_effect_row) &&
          nrow(optional_main_effect_row) == 1L &&
          identical(names(optional_main_effect_row), outcome_estimate_columns()) &&
          identical(optional_main_effect_row$model, "Adjusted") &&
          max(abs(as.numeric(as.matrix(optional_main_effect_row[c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
            "se_log_hr"
          )])) - as.numeric(as.matrix(good_row[c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
            "se_log_hr"
          )])))) <= 1e-12,
        "A valid Adjusted summary with optional NULL outcomeModelmainEffectEstimates must still pass."
      )
      good_row_shifted <- summarize_nsaid_cox_fit(
        model = known_fit,
        label = "Adjusted",
        expected_covariate_ids = unname(planned),
        arm_summary = study$arm_summary,
        follow_up_mode = "itt_365",
        risk_window_start = 46L
      )
      assert_true(
        is.data.frame(good_row_shifted) &&
          identical(names(good_row_shifted), outcome_estimate_columns()) &&
          identical(good_row_shifted$follow_up_mode, "itt_365") &&
          identical(good_row_shifted$risk_window_start, 46L) &&
          all(vapply(
            good_row_shifted[c(
              "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
              "se_log_hr"
            )],
            is.double, logical(1)
          )) &&
          max(abs(as.numeric(as.matrix(good_row_shifted[c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
            "se_log_hr"
          )])) - as.numeric(as.matrix(good_row[c(
            "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
            "se_log_hr"
          )])))) <= 1e-12,
        "summarize_nsaid_cox_fit() must forward explicit follow-up metadata while preserving numeric estimates."
      )

      for (value in list(
        "on", "bad", NA_character_, NULL,
        c("on_treatment", "itt_365")
      )) {
        label <- if (is.null(value)) {
          "<NULL>"
        } else {
          paste(as.character(value), collapse = ",")
        }
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary,
            follow_up_mode = value
          ),
          pattern = "follow_up_mode|on_treatment|itt_365|invalid",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject invalid follow_up_mode %s.",
            label
          ),
          mentions = "follow_up_mode"
        )
      }
      for (value in list(
        0L, -1L, 1.5, NA_real_, NULL, Inf, "46",
        .Machine$integer.max + 1
      )) {
        label <- if (is.null(value)) {
          "<NULL>"
        } else {
          paste(as.character(value), collapse = ",")
        }
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary,
            risk_window_start = value
          ),
          pattern = "risk_window_start|positive|whole|integer|finite|missing",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject invalid risk_window_start %s.",
            label
          ),
          mentions = "risk_window_start"
        )
      }
      adjusted_invalid_ids <- list(
        list(label = "empty", ids = integer(0)),
        list(
          label = "duplicates",
          ids = c(
            unname(planned)[[1L]], unname(planned)[[2L]],
            unname(planned)[[2L]], unname(planned)[[4L]],
            unname(planned)[[5L]]
          )
        ),
        list(
          label = "NA",
          ids = c(
            unname(planned)[[1L]], NA_integer_,
            unname(planned)[[3L]], unname(planned)[[4L]],
            unname(planned)[[5L]]
          )
        ),
        list(
          label = "fractional",
          ids = c(
            unname(planned)[[1L]], unname(planned)[[2L]] + 0.5,
            unname(planned)[[3L]], unname(planned)[[4L]],
            unname(planned)[[5L]]
          )
        ),
        list(
          label = "nonpositive",
          ids = c(
            unname(planned)[[1L]], 0L, unname(planned)[[3L]],
            unname(planned)[[4L]], unname(planned)[[5L]]
          )
        ),
        list(
          label = "negative",
          ids = c(
            unname(planned)[[1L]], -1L, unname(planned)[[3L]],
            unname(planned)[[4L]], unname(planned)[[5L]]
          )
        ),
        list(
          label = "overflow",
          ids = c(
            unname(planned)[[1L]], .Machine$integer.max + 1,
            unname(planned)[[3L]], unname(planned)[[4L]],
            unname(planned)[[5L]]
          )
        )
      )
      for (case in adjusted_invalid_ids) {
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = case$ids,
            arm_summary = study$arm_summary
          ),
          pattern = "Adjusted|expected|adjustment|covariate|ID|requires|found|duplicate|distinct|positive|whole|finite|integer|range|none",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject invalid Adjusted expected_covariate_ids: %s.",
            case$label
          ),
          mentions = "Adjusted"
        )
      }
      crude_invalid_ids <- list(
        list(label = "nonempty", ids = unname(planned)[[1L]]),
        list(label = "duplicates", ids = c(1002L, 1002L)),
        list(label = "NA", ids = NA_integer_),
        list(label = "fractional", ids = 1990.5),
        list(label = "nonpositive", ids = 0L),
        list(label = "overflow", ids = .Machine$integer.max + 1)
      )
      for (case in crude_invalid_ids) {
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Crude",
            expected_covariate_ids = case$ids,
            arm_summary = study$arm_summary
          ),
          pattern = "Crude|0|empty|found|expected|adjustment|covariate|ID|requires",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject invalid Crude expected_covariate_ids: %s.",
            case$label
          ),
          mentions = "Crude"
        )
      }

      bad_status <- known_fit
      bad_status$outcomeModelStatus <- "FAILED"
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_status,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "FAILED",
        message = "summarize_nsaid_cox_fit() must reject a non-OK model status.",
        mentions = c("FAILED", "64", "31", "20")
      )

      bad_terms <- known_fit
      term_names <- names(bad_terms$outcomeModelCoefficients)
      keep_terms <- term_names != as.character(gi_id)
      assert_true(
        any(keep_terms) && !all(keep_terms),
        "Known valid fit must include the planned prior_gi_bleed coefficient term."
      )
      bad_terms$outcomeModelCoefficients <-
        bad_terms$outcomeModelCoefficients[keep_terms]
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_terms,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "missing|unexpected|term|coefficient|covariate|expected",
        message = "summarize_nsaid_cox_fit() must reject a model missing planned term 4990.",
        mentions = as.character(gi_id)
      )

      bad_extra <- known_fit
      extra_key <- "999999"
      bad_extra$outcomeModelCoefficients <- stats::setNames(
        c(as.numeric(bad_extra$outcomeModelCoefficients), 0),
        c(names(bad_extra$outcomeModelCoefficients), extra_key)
      )
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_extra,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "missing|unexpected|term|coefficient|covariate|expected",
        message = "summarize_nsaid_cox_fit() must reject an unexpected extra coefficient term.",
        mentions = extra_key
      )

      bad_treatment_id <- known_fit
      old_treatment_id <- as.character(
        bad_treatment_id$outcomeModelTreatmentVarId
      )
      bad_treatment_id$outcomeModelTreatmentVarId <- as.numeric(age_id)
      bad_treatment_id$outcomeModelCoefficients <-
        bad_treatment_id$outcomeModelCoefficients[
          names(bad_treatment_id$outcomeModelCoefficients) != old_treatment_id
        ]
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_treatment_id,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "treatment|term|coefficient|covariate|duplicate|distinct|name|estimate|match",
        message = "summarize_nsaid_cox_fit() must reject a treatment ID colliding with an adjustment term."
      )

      bad_interval <- known_fit
      treatment_estimate <- known_fit$outcomeModelTreatmentEstimate
      treatment_estimate$logLb95 <- treatment_estimate$logRr + 0.5
      treatment_estimate$logUb95 <- treatment_estimate$logRr - 0.5
      bad_interval$outcomeModelTreatmentEstimate <- treatment_estimate
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_interval,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "confid|interval|bound|order|finite|inside|estimate",
        message = "summarize_nsaid_cox_fit() must reject an inverted confidence interval."
      )

      expected_known_se <- (
        known_fit$outcomeModelTreatmentEstimate$logUb95[[1L]] -
          known_fit$outcomeModelTreatmentEstimate$logLb95[[1L]]
      ) / (2 * stats::qnorm(0.975))
      bad_treatment_estimates <- list(
        list(
          label = "NULL treatment estimate",
          estimate = NULL,
          pattern = "outcomeModelTreatmentEstimate|seLogRr|stats::coef|log hazard|treatment|data.frame|tibble",
          mentions = character(0)
        ),
        list(
          label = "two-row treatment estimate",
          estimate = rbind(
            known_fit$outcomeModelTreatmentEstimate,
            known_fit$outcomeModelTreatmentEstimate
          ),
          pattern = "row|outcomeModelTreatmentEstimate|seLogRr|stats::coef|log hazard|one",
          mentions = character(0)
        ),
        list(
          label = "missing seLogRr column",
          estimate = known_fit$outcomeModelTreatmentEstimate[, setdiff(
            names(known_fit$outcomeModelTreatmentEstimate), "seLogRr"
          ), drop = FALSE],
          pattern = "seLogRr|missing|column|field|TreatmentEstimate",
          mentions = "seLogRr"
        ),
        list(
          label = "NA seLogRr",
          estimate = {
            te <- known_fit$outcomeModelTreatmentEstimate
            te$seLogRr <- NA_real_
            te
          },
          pattern = "seLogRr|standard error|se_log_hr|finite|positive|missing|confidence",
          mentions = "seLogRr"
        ),
        list(
          label = "non-finite seLogRr",
          estimate = {
            te <- known_fit$outcomeModelTreatmentEstimate
            te$seLogRr <- Inf
            te
          },
          pattern = "seLogRr|standard error|se_log_hr|finite|positive|confidence",
          mentions = "seLogRr"
        ),
        list(
          label = "non-numeric seLogRr",
          estimate = {
            te <- known_fit$outcomeModelTreatmentEstimate
            te$seLogRr <- "not-a-number"
            te
          },
          pattern = "seLogRr|standard error|se_log_hr|numeric|finite|confidence",
          mentions = "seLogRr"
        ),
        list(
          label = "zero seLogRr",
          estimate = {
            te <- known_fit$outcomeModelTreatmentEstimate
            te$seLogRr <- 0
            te
          },
          pattern = "seLogRr|standard error|se_log_hr|positive|finite|confidence",
          mentions = "seLogRr"
        ),
        list(
          label = "negative seLogRr",
          estimate = {
            te <- known_fit$outcomeModelTreatmentEstimate
            te$seLogRr <- -abs(expected_known_se)
            te
          },
          pattern = "seLogRr|standard error|se_log_hr|positive|finite|confidence",
          mentions = "seLogRr"
        ),
        list(
          label = "CI-inconsistent seLogRr",
          estimate = {
            te <- known_fit$outcomeModelTreatmentEstimate
            te$seLogRr <- expected_known_se + 0.05
            te
          },
          pattern = "seLogRr|standard error|se_log_hr|confidence|interval|profile|width|agree|match",
          mentions = "seLogRr"
        )
      )
      for (case in bad_treatment_estimates) {
        bad_model <- known_fit
        bad_model$outcomeModelTreatmentEstimate <- case$estimate
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = bad_model,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary
          ),
          pattern = case$pattern,
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject invalid treatment estimate: %s.",
            case$label
          ),
          mentions = case$mentions
        )
      }

      main_effects <- known_fit$outcomeModelmainEffectEstimates
      assert_true(
        is.data.frame(main_effects) && nrow(main_effects) >= 1L,
        "Known direct CohortMethod fit must include nuisance main-effect estimates."
      )
      first_main_covariate_id <- as.character(main_effects$covariateId[[1L]])
      bad_nuisance_interval <- known_fit
      bad_nuisance_interval$outcomeModelmainEffectEstimates$logUb95[[1L]] <- Inf
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_nuisance_interval,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "non-finite|missing|bound|interval|finite",
        message = "summarize_nsaid_cox_fit() must reject a non-finite nuisance main-effect interval bound.",
        mentions = c(first_main_covariate_id, "logUb95", "bound")
      )
      bad_missing_main_effect <- known_fit
      bad_missing_main_effect$outcomeModelmainEffectEstimates <-
        bad_missing_main_effect$outcomeModelmainEffectEstimates[
          as.character(
            bad_missing_main_effect$outcomeModelmainEffectEstimates$covariateId
          ) != as.character(gi_id), ,
          drop = FALSE
        ]
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = bad_missing_main_effect,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "missing|expected|covariateId|mainEffect",
        message = "summarize_nsaid_cox_fit() must reject a missing planned nuisance main-effect row.",
        mentions = as.character(gi_id)
      )
      extra_main_effects <- known_fit
      extra_main_effect_row <-
        extra_main_effects$outcomeModelmainEffectEstimates[1L, , drop = FALSE]
      extra_main_effect_row$covariateId[[1L]] <- 888888
      extra_main_effects$outcomeModelmainEffectEstimates <- rbind(
        extra_main_effects$outcomeModelmainEffectEstimates,
        extra_main_effect_row
      )
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = extra_main_effects,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "unexpected|extra|covariateId|mainEffect|planned|match",
        message = "summarize_nsaid_cox_fit() must reject an unexpected extra main-effect covariateId.",
        mentions = "888888"
      )
      malformed_main_effects <- known_fit
      malformed_main_table <-
        malformed_main_effects$outcomeModelmainEffectEstimates
      malformed_main_table$covariateId[[1L]] <- NA_real_
      malformed_main_effects$outcomeModelmainEffectEstimates <-
        malformed_main_table
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = malformed_main_effects,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "covariateId|mainEffect|malformed|missing|unexpected|finite|NA",
        message = "summarize_nsaid_cox_fit() must reject malformed NA main-effect covariateIds.",
        mentions = "covariateId"
      )
      non_numeric_main_effects <- known_fit
      non_numeric_main_table <-
        non_numeric_main_effects$outcomeModelmainEffectEstimates
      non_numeric_main_table$covariateId <- as.character(
        non_numeric_main_table$covariateId
      )
      non_numeric_main_table$covariateId[[1L]] <- "not-a-number"
      non_numeric_main_effects$outcomeModelmainEffectEstimates <-
        non_numeric_main_table
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = non_numeric_main_effects,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "covariateId|mainEffect|numeric|malformed|finite",
        message = "summarize_nsaid_cox_fit() must reject malformed non-numeric main-effect covariateIds.",
        mentions = "covariateId"
      )
      duplicate_main_effects <- known_fit
      duplicate_main_effects$outcomeModelmainEffectEstimates <- rbind(
        duplicate_main_effects$outcomeModelmainEffectEstimates,
        duplicate_main_effects$outcomeModelmainEffectEstimates[1L, , drop = FALSE]
      )
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = duplicate_main_effects,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary
        ),
        pattern = "duplicate|distinct|covariateId|mainEffect",
        message = "summarize_nsaid_cox_fit() must reject duplicate main-effect covariateIds.",
        mentions = "covariateId"
      )

      design <- .extract_nsaid_cox_design(study)
      assert_true(
        identical(design$binary_names, names(planned)[-1L]) &&
          identical(design$planned_ids, planned),
        "Extracted design must expose the resolved planned IDs and binary term names."
      )
      adjusted_production_reference <- .fit_breslow_cox_reference(
        X = design$X_std,
        time = design$time,
        status = design$status,
        label = "Adjusted"
      )
      adjusted_production_reference$planned_ids <- design$planned_ids
      adjusted_production_reference$binary_names <- design$binary_names
      adjusted_production_reference$age_sd <- design$age_sd
      adjusted_production_reference$age_max <- design$age_max

      inflated_reference <- adjusted_production_reference
      inflated_reference$n_events <- as.integer(sum(
        adjusted_production_reference$status
      )) + 1000L
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = known_fit,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary,
          reference = inflated_reference
        ),
        pattern = "n_events|event|reference|status",
        message = "summarize_nsaid_cox_fit() must reject a caller-supplied reference whose n_events is inflated above sum(status).",
        mentions = "n_events"
      )

      corrupted_loglik <- known_fit
      corrupted_loglik$outcomeModelLogLikelihood <-
        corrupted_loglik$outcomeModelLogLikelihood + 1
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = corrupted_loglik,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary,
          reference = adjusted_production_reference
        ),
        pattern = "log-likelihood|loglik|disagree|reference|tolerance",
        message = "summarize_nsaid_cox_fit() must reject a corrupted model log-likelihood against the independent Breslow reference.",
        mentions = "log-likelihood"
      )

      malformed_planned_ids_references <- list(
        list(
          label = "missing planned_ids",
          reference = {
            bad <- adjusted_production_reference
            bad$planned_ids <- NULL
            bad
          }
        ),
        list(
          label = "mismatched planned_ids",
          reference = {
            bad <- adjusted_production_reference
            bad$planned_ids[["prior_cad"]] <- 3991L
            bad
          }
        ),
        list(
          label = "duplicate planned_ids",
          reference = {
            bad <- adjusted_production_reference
            bad$planned_ids[["prior_cad"]] <-
              bad$planned_ids[["prior_hypertension"]]
            bad
          }
        ),
        list(
          label = "planned_ids missing age name",
          reference = {
            bad <- adjusted_production_reference
            names(bad$planned_ids)[names(bad$planned_ids) == "age"] <-
              "age_renamed"
            bad
          }
        )
      )
      for (case in malformed_planned_ids_references) {
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary,
            reference = case$reference
          ),
          pattern = "planned_ids|planned|reference|covariate|distinct|matching",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject malformed reference planned_ids: %s.",
            case$label
          ),
          mentions = "planned_ids"
        )
      }

      malformed_binary_name_references <- list(
        list(
          label = "missing binary term",
          binary_names = c(
            "prior_ulcer", "prior_hypertension", "prior_cad"
          )
        ),
        list(
          label = "contains age",
          binary_names = c(
            "age", "prior_ulcer", "prior_hypertension", "prior_cad",
            "prior_gi_bleed"
          )
        ),
        list(
          label = "contains treatment",
          binary_names = c(
            "treatment", "prior_ulcer", "prior_hypertension",
            "prior_cad", "prior_gi_bleed"
          )
        )
      )
      for (case in malformed_binary_name_references) {
        bad_reference <- adjusted_production_reference
        bad_reference$binary_names <- case$binary_names
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary,
            reference = bad_reference
          ),
          pattern = "binary_names|reference|planned|required|must",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject malformed reference binary_names: %s.",
            case$label
          ),
          mentions = "binary_names"
        )
      }

      malformed_age_normalization_references <- list(
        list(
          label = "zero age_sd",
          mutate = function(reference) {
            reference$age_sd <- 0
            reference
          }
        ),
        list(
          label = "negative age_sd",
          mutate = function(reference) {
            reference$age_sd <- -1
            reference
          }
        ),
        list(
          label = "infinite age_max",
          mutate = function(reference) {
            reference$age_max <- Inf
            reference
          }
        ),
        list(
          label = "zero age_max",
          mutate = function(reference) {
            reference$age_max <- 0
            reference
          }
        )
      )
      for (case in malformed_age_normalization_references) {
        bad_reference <- case$mutate(adjusted_production_reference)
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary,
            reference = bad_reference
          ),
          pattern = "age_sd|age_max|positive|finite|reference|normal",
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject malformed reference age normalization: %s.",
            case$label
          ),
          mentions = "age_sd"
        )
      }

      malformed_term_set_references <- list(
        list(
          label = "missing X design term",
          mutate = function(reference) {
            reference$X <- reference$X[
              , colnames(reference$X) != "prior_cad", drop = FALSE
            ]
            reference
          },
          pattern = "design|columns|terms|match|reference|standardized"
        ),
        list(
          label = "unexpected X design term",
          mutate = function(reference) {
            colnames(reference$X)[
              colnames(reference$X) == "prior_cad"
            ] <- "unexpected_term"
            reference
          },
          pattern = "design|columns|terms|match|reference|standardized"
        ),
        list(
          label = "treatment not first X column",
          mutate = function(reference) {
            new_order <- c(
              "age", "treatment", "prior_ulcer", "prior_hypertension",
              "prior_cad", "prior_gi_bleed"
            )
            reference$X <- reference$X[, new_order, drop = FALSE]
            reference
          },
          pattern = "treatment|first|column|design|reference"
        ),
        list(
          label = "mismatched reference beta terms",
          mutate = function(reference) {
            names(reference$beta)[
              names(reference$beta) == "prior_cad"
            ] <- "unexpected_term"
            reference
          },
          pattern = "beta|terms|match|reference|standardized"
        )
      )
      for (case in malformed_term_set_references) {
        bad_reference <- case$mutate(adjusted_production_reference)
        expect_error_matching(
          summarize_nsaid_cox_fit(
            model = known_fit,
            label = "Adjusted",
            expected_covariate_ids = unname(planned),
            arm_summary = study$arm_summary,
            reference = bad_reference
          ),
          pattern = case$pattern,
          message = sprintf(
            "summarize_nsaid_cox_fit() must reject malformed reference term sets: %s.",
            case$label
          )
        )
      }

      corrupted_treatment_ci <- known_fit
      corrupted_log_rr <-
        corrupted_treatment_ci$outcomeModelTreatmentEstimate$logRr
      corrupted_treatment_ci$outcomeModelTreatmentEstimate$logUb95 <-
        corrupted_log_rr + 10
      corrupted_treatment_ci$outcomeModelTreatmentEstimate$seLogRr <- (
        corrupted_treatment_ci$outcomeModelTreatmentEstimate$logUb95 -
          corrupted_treatment_ci$outcomeModelTreatmentEstimate$logLb95
      ) / (2 * stats::qnorm(0.975))
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = corrupted_treatment_ci,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary,
          reference = adjusted_production_reference
        ),
        pattern = "profile-likelihood|cutoff",
        message = "summarize_nsaid_cox_fit() must reject an ordered but corrupted treatment CI citing the profile-likelihood cutoff.",
        mentions = c("upper", "profile")
      )

      perturbed_binary <- known_fit
      perturbed_key <- as.character(cad_id)
      assert_true(
        perturbed_key %in% names(perturbed_binary$outcomeModelCoefficients),
        "Known valid fit must include the prior_cad coefficient term."
      )
      perturbed_binary$outcomeModelCoefficients[[perturbed_key]] <-
        unname(perturbed_binary$outcomeModelCoefficients[[perturbed_key]]) +
        0.5
      expect_error_matching(
        summarize_nsaid_cox_fit(
          model = perturbed_binary,
          label = "Adjusted",
          expected_covariate_ids = unname(planned),
          arm_summary = study$arm_summary,
          reference = adjusted_production_reference
        ),
        pattern = "coefficient|reference|disagree|prior_cad|3990|tolerance",
        message = "summarize_nsaid_cox_fit() must reject a perturbed prior_cad coefficient against the independent Breslow reference.",
        mentions = "prior_cad"
      )

      assert_true(
        isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)),
        "Borrowed cohort_method_data handle must remain valid after fits and rejection checks."
      )
      invisible(as.data.frame(
        dplyr::collect(study$cohort_method_data$cohorts)
      ))
      assert_true(
        isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)),
        "Borrowed cohort_method_data handle must remain usable after post-fit collections."
      )

      result
    }
  )
  assert_true(
    identical(
      as.integer(main_result$arm_summary$n_at_risk),
      c(64L, 64L)
    ) &&
      identical(
        as.integer(main_result$arm_summary$n_events),
        c(31L, 20L)
      ),
    "Primary on-treatment main_result arm_summary must reconcile to 64 at-risk subjects and 31/20 events."
  )

  script_path <- file.path(
    getwd(), "scripts", "fit-nsaid-outcome-models.R"
  )
  stdout_file <- file.path(scratch_root, "cli-stdout.txt")
  stderr_file <- file.path(scratch_root, "cli-stderr.txt")
  cli_temp_root <- file.path(scratch_root, "cli-temp-root")
  dir.create(cli_temp_root, mode = "0700")
  Sys.chmod(cli_temp_root, mode = "0700")

  cli_db_path <- file.path(scratch_root, "cli-smoke-fixture.duckdb")
  assert_true(
    file.copy(from = db_path, to = cli_db_path, overwrite = TRUE),
    "CLI smoke fixture must copy the primary read-only fixture database."
  )
  Sys.chmod(cli_db_path, mode = "0644")
  cli_connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = cli_db_path
  )
  cli_smoke_statements <- c(
    "ALTER TABLE main.person ADD COLUMN care_site_id BIGINT",
    "ALTER TABLE main.person ADD COLUMN provider_id BIGINT",
    paste(
      "ALTER TABLE main.observation",
      "ADD COLUMN value_as_concept_id INTEGER"
    ),
    paste(
      "ALTER TABLE main.visit_occurrence",
      "ADD COLUMN care_site_id BIGINT"
    ),
    paste(
      "CREATE TABLE main.visit_detail (",
      "visit_detail_id BIGINT, person_id BIGINT,",
      "visit_detail_concept_id INTEGER,",
      "visit_detail_start_date DATE,",
      "visit_detail_end_date DATE,",
      "visit_occurrence_id BIGINT, care_site_id BIGINT,",
      "provider_id BIGINT)"
    ),
    paste(
      "CREATE TABLE main.condition_era (",
      "condition_era_id BIGINT, person_id BIGINT,",
      "condition_concept_id INTEGER,",
      "condition_era_start_date DATE,",
      "condition_era_end_date DATE,",
      "condition_occurrence_count INTEGER)"
    )
  )
  tryCatch(
    {
      for (statement in cli_smoke_statements) {
        DBI::dbExecute(cli_connection, statement)
      }
    },
    finally = DBI::dbDisconnect(conn = cli_connection, shutdown = TRUE)
  )
  Sys.chmod(cli_db_path, mode = "0444")
  assert_source_mode_read_only(cli_db_path, "CLI smoke fixture")
  cli_hash_before <- source_md5(cli_db_path)
  cli_snapshot_before <- read_source_snapshot(cli_db_path)

  cli_status <- system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = c(shQuote(script_path), shQuote(cli_db_path)),
    stdout = stdout_file,
    stderr = stderr_file,
    env = c(
      paste0("TMPDIR=", cli_temp_root),
      paste0("TMP=", cli_temp_root),
      paste0("TEMP=", cli_temp_root)
    )
  )
  cli_stdout <- paste(readLines(stdout_file, warn = FALSE), collapse = "\n")
  cli_stderr <- paste(readLines(stderr_file, warn = FALSE), collapse = "\n")
  assert_true(
    isTRUE(cli_status == 0L),
    sprintf(
      "CLI failed on the fixture (status %s): %s %s",
      cli_status, cli_stdout, cli_stderr
    )
  )
  assert_true(
    grepl("95\\s*%", cli_stdout, perl = TRUE),
    "CLI stdout must print a 95% interval header."
  )
  assert_true(
    grepl("=== Sensitivity analysis:", cli_stdout, fixed = TRUE) &&
      grepl("=== Reference analysis:", cli_stdout, fixed = TRUE),
    paste0(
      "CLI stdout must print both the day-46 sensitivity and 365-day ITT ",
      "section headers."
    )
  )
  parsed_cli_rows <- parse_cli_model_rows(cli_stdout)
  assert_true(
    is.data.frame(parsed_cli_rows) &&
      nrow(parsed_cli_rows) == 2L &&
      identical(parsed_cli_rows$model, c("Adjusted", "Crude")),
    paste0(
      "CLI stdout must print exactly one labelled row each for Adjusted and Crude in order. Observed models: ",
      paste(parsed_cli_rows$model, collapse = ", ")
    )
  )
  assert_true(
    all(parsed_cli_rows$status == "OK"),
    sprintf(
      "CLI primary Adjusted and Crude rows must report status OK; observed: %s.",
      paste(parsed_cli_rows$status, collapse = ", ")
    )
  )
  for (model_label in c("Adjusted", "Crude")) {
    estimate_row <- main_result$estimates[
      main_result$estimates$model == model_label, , drop = FALSE
    ]
    output_row <- parsed_cli_rows[
      parsed_cli_rows$model == model_label, , drop = FALSE
    ]
    assert_true(
      nrow(estimate_row) == 1L && nrow(output_row) == 1L,
      sprintf(
        "CLI validation requires exactly one estimate and one output row for %s.",
        model_label
      )
    )
    expected_cli_row <- c(
      hazard_ratio = format_cli_estimate(estimate_row$hazard_ratio[[1L]]),
      ci_95_lower = format_cli_estimate(estimate_row$ci_95_lower[[1L]]),
      ci_95_upper = format_cli_estimate(estimate_row$ci_95_upper[[1L]]),
      celecoxib_events = format_cli_count(
        estimate_row$celecoxib_events[[1L]]
      ),
      celecoxib_n = format_cli_count(estimate_row$celecoxib_n[[1L]]),
      comparator_events = format_cli_count(
        estimate_row$comparator_events[[1L]]
      ),
      comparator_n = format_cli_count(estimate_row$comparator_n[[1L]])
    )
    observed_cli_row <- c(
      hazard_ratio = output_row$hazard_ratio[[1L]],
      ci_95_lower = output_row$ci_95_lower[[1L]],
      ci_95_upper = output_row$ci_95_upper[[1L]],
      celecoxib_events = output_row$celecoxib_events[[1L]],
      celecoxib_n = output_row$celecoxib_n[[1L]],
      comparator_events = output_row$comparator_events[[1L]],
      comparator_n = output_row$comparator_n[[1L]]
    )
    assert_true(
      identical(
        as.character(unname(observed_cli_row)),
        as.character(unname(expected_cli_row))
      ),
      sprintf(
        "CLI %s row must match that model's HR, both bounds and all count/event fields with CLI precision. Expected [%s]; observed [%s].",
        model_label,
        paste(
          sprintf("%s=%s", names(expected_cli_row), expected_cli_row),
          collapse = ", "
        ),
        paste(
          sprintf("%s=%s", names(observed_cli_row), observed_cli_row),
          collapse = ", "
        )
      )
    )
  }
  cli_remnants <- list.files(
    cli_temp_root,
    recursive = TRUE,
    all.files = TRUE,
    include.dirs = TRUE,
    no.. = TRUE
  )
  assert_true(
    !any(grepl(
      "dag-baseline-covariates-|\\.wal$|\\.duckdb$",
      cli_remnants
    )),
    sprintf(
      "CLI child isolated temp root must not retain DAG scratch directories, DuckDB copies or WAL files; observed: %s",
      paste(cli_remnants, collapse = ", ")
    )
  )
  assert_source_db_unchanged(
    cli_db_path,
    cli_hash_before,
    cli_snapshot_before,
    "CLI smoke fixture"
  )

  itt_result <- with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    follow_up_mode = "itt_365",
    risk_window_start = 1L,
    run = function(study) {
      verified <- verify_outcome_study(
        study = study,
        expected_follow_up_mode = "itt_365",
        expected_risk_window_start = 1L,
        label = "ITT 365-day outcome model"
      )
      arms <- study$arm_summary[
        match(c(1L, 2L), study$arm_summary$cohort_definition_id),
        ,
        drop = FALSE
      ]
      assert_true(
        identical(as.integer(arms$n_at_risk), c(64L, 64L)) &&
          identical(as.integer(arms$n_events), c(30L, 20L)) &&
          all(verified$population$survivalTime <= 365) &&
          !any(
            verified$population$outcomeCount == 1L &
              verified$population$survivalTime == 400
          ),
        "ITT mode must exclude the day-400 on-treatment event while retaining 64/64 subjects with 30/20 events."
      )
      verified$result
    }
  )
  assert_true(
    identical(
      as.integer(itt_result$arm_summary$n_at_risk),
      c(64L, 64L)
    ) &&
      identical(
        as.integer(itt_result$arm_summary$n_events),
        c(30L, 20L)
      ) &&
      sum(itt_result$arm_summary$n_events) ==
        sum(main_result$arm_summary$n_events) - 1L,
    "ITT 365-day event count must be reduced by exactly the day-400 event."
  )

  landmark_result <- with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 46L,
    run = function(study) {
      verified <- verify_outcome_study(
        study = study,
        expected_follow_up_mode = "on_treatment",
        expected_risk_window_start = 46L,
        label = "Day-46 landmark on-treatment outcome model"
      )
      arms <- study$arm_summary[
        match(c(1L, 2L), study$arm_summary$cohort_definition_id),
        ,
        drop = FALSE
      ]
      assert_true(
        sum(arms$n_at_risk) == nrow(verified$population) &&
          sum(arms$n_events) == sum(verified$population$outcomeCount) &&
          sum(arms$n_excluded_early_bleed) > 0L &&
          sum(arms$n_at_risk) < 128L &&
          all(verified$population$survivalTime > 0) &&
          any(
            verified$population$outcomeCount == 1L &
              verified$population$survivalTime == 400L - 46L + 1L
          ),
        "Day-46 landmark model must reconcile to its arm_summary and use shifted survivalTime."
      )
      verified$result
    }
  )
  assert_true(
    sum(landmark_result$arm_summary$n_at_risk) < 128L &&
      sum(landmark_result$arm_summary$n_events) <
        sum(main_result$arm_summary$n_events),
    "Day-46 landmark estimates must reflect early-bleed and short-follow-up exclusions."
  )

  cli_section_comparisons <- list(
    list(
      label = "Day-46 sensitivity",
      section_pattern = "^=== Sensitivity analysis:",
      estimates = landmark_result$estimates
    ),
    list(
      label = "365-day ITT",
      section_pattern = "^=== Reference analysis:",
      estimates = itt_result$estimates
    )
  )
  for (comparison in cli_section_comparisons) {
    section_rows <- parse_cli_model_rows(
      cli_stdout,
      section_pattern = comparison$section_pattern
    )
    assert_true(
      is.data.frame(section_rows) &&
        nrow(section_rows) == 2L &&
        identical(section_rows$model, c("Adjusted", "Crude")),
      sprintf(
        paste0(
          "CLI stdout must print exactly one labelled row each for Adjusted ",
          "and Crude in order in the %s section. Observed models: %s"
        ),
        comparison$label,
        paste(section_rows$model, collapse = ", ")
      )
    )
    for (model_label in c("Adjusted", "Crude")) {
      estimate_row <- comparison$estimates[
        comparison$estimates$model == model_label, , drop = FALSE
      ]
      output_row <- section_rows[
        section_rows$model == model_label, , drop = FALSE
      ]
      assert_true(
        nrow(estimate_row) == 1L && nrow(output_row) == 1L,
        sprintf(
          paste0(
            "CLI %s validation requires exactly one independent estimate ",
            "and one output row for %s."
          ),
          comparison$label, model_label
        )
      )
      independent_estimable <- (
        is.finite(estimate_row$hazard_ratio[[1L]]) &&
          is.finite(estimate_row$ci_95_lower[[1L]]) &&
          is.finite(estimate_row$ci_95_upper[[1L]])
      )
      expected_status <- if (independent_estimable) {
        "OK"
      } else {
        "UNESTIMABLE"
      }
      observed_status <- output_row$status[[1L]]
      assert_true(
        identical(observed_status, expected_status),
        sprintf(
          paste0(
            "CLI %s %s status must match the independent result status ",
            "'%s'; observed '%s'."
          ),
          comparison$label, model_label, expected_status, observed_status
        )
      )
      if (!identical(expected_status, "OK")) {
        assert_true(
          identical(
            c(
              output_row$hazard_ratio[[1L]],
              output_row$ci_95_lower[[1L]],
              output_row$ci_95_upper[[1L]]
            ),
            c("NA", "NA", "NA")
          ),
          sprintf(
            paste0(
              "CLI %s %s UNESTIMABLE row must print NA for HR and both ",
              "CI bounds."
            ),
            comparison$label, model_label
          )
        )
        next
      }
      expected_cli_row <- c(
        hazard_ratio = format_cli_estimate(estimate_row$hazard_ratio[[1L]]),
        ci_95_lower = format_cli_estimate(estimate_row$ci_95_lower[[1L]]),
        ci_95_upper = format_cli_estimate(estimate_row$ci_95_upper[[1L]]),
        celecoxib_events = format_cli_count(
          estimate_row$celecoxib_events[[1L]]
        ),
        celecoxib_n = format_cli_count(estimate_row$celecoxib_n[[1L]]),
        comparator_events = format_cli_count(
          estimate_row$comparator_events[[1L]]
        ),
        comparator_n = format_cli_count(estimate_row$comparator_n[[1L]])
      )
      observed_cli_row <- c(
        hazard_ratio = output_row$hazard_ratio[[1L]],
        ci_95_lower = output_row$ci_95_lower[[1L]],
        ci_95_upper = output_row$ci_95_upper[[1L]],
        celecoxib_events = output_row$celecoxib_events[[1L]],
        celecoxib_n = output_row$celecoxib_n[[1L]],
        comparator_events = output_row$comparator_events[[1L]],
        comparator_n = output_row$comparator_n[[1L]]
      )
      assert_true(
        identical(
          as.character(unname(observed_cli_row)),
          as.character(unname(expected_cli_row))
        ),
        sprintf(
          paste0(
            "CLI %s %s row must match that model's HR, both bounds and all ",
            "count/event fields with CLI precision. Expected [%s]; ",
            "observed [%s]."
          ),
          comparison$label,
          model_label,
          paste(
            sprintf("%s=%s", names(expected_cli_row), expected_cli_row),
            collapse = ", "
          ),
          paste(
            sprintf("%s=%s", names(observed_cli_row), observed_cli_row),
            collapse = ", "
          )
        )
      )
    }
  }

  itt_landmark_result <- with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    follow_up_mode = "itt_365",
    risk_window_start = 46L,
    run = function(study) {
      verified <- verify_outcome_study(
        study = study,
        expected_follow_up_mode = "itt_365",
        expected_risk_window_start = 46L,
        label = "Day-46 landmark ITT outcome model"
      )
      arms <- study$arm_summary[
        match(c(1L, 2L), study$arm_summary$cohort_definition_id),
        ,
        drop = FALSE
      ]
      assert_true(
        sum(arms$n_at_risk) == nrow(verified$population) &&
          sum(arms$n_events) == sum(verified$population$outcomeCount) &&
          sum(arms$n_excluded_early_bleed) > 0L &&
          !any(
            verified$population$outcomeCount == 1L &
              verified$population$survivalTime == 354L
          ),
        "Day-46 landmark ITT model must reconcile counts and exclude the day-400 event."
      )
      verified$result
    }
  )
  assert_true(
    sum(itt_landmark_result$arm_summary$n_events) <
      sum(itt_result$arm_summary$n_events),
    "ITT day-46 landmark estimates must omit early events relative to day-1 ITT."
  )

  gender_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsGender = TRUE
  )
  proxy_run <- with_nsaid_study_population(
    graph = graph,
    db_path = db_path,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    extra_covariate_settings = gender_settings,
    run = function(study) {
      verified <- verify_outcome_study(
        study = study,
        expected_follow_up_mode = "on_treatment",
        expected_risk_window_start = 1L,
        label = "Shared-callback proxy outcome model"
      )
      proxy_ids <- c(8507001, 8532001)
      non_planned_rows <- verified$covariates[
        !(verified$covariates$covariateId %in%
          as.numeric(unname(verified$planned))),
        ,
        drop = FALSE
      ]
      retained_proxy_rows <- non_planned_rows[
        non_planned_rows$rowId %in% verified$population$rowId,
        ,
        drop = FALSE
      ]
      assert_true(
        nrow(non_planned_rows) > 0L &&
          all(proxy_ids %in% as.numeric(non_planned_rows$covariateId)) &&
          nrow(retained_proxy_rows) > 0L &&
          all(proxy_ids %in% as.numeric(retained_proxy_rows$covariateId)),
        "Extra gender proxy covariate IDs must be present in cohort_method_data$covariates for retained subjects."
      )
      treatment_key <- as.character(
        verified$result$adjusted_model$outcomeModelTreatmentVarId
      )
      expected_keys <- c(
        treatment_key,
        as.character(unname(verified$planned))
      )
      coefficient_names <- names(
        verified$result$adjusted_model$outcomeModelCoefficients
      )
      assert_true(
        !is.null(coefficient_names) &&
          length(coefficient_names) == 6L &&
          setequal(coefficient_names, expected_keys) &&
          !any(c("8507001", "8532001") %in% coefficient_names),
        "Proxy coexistence must leave Adjusted coefficients limited to treatment plus the five planned DAG IDs."
      )
      verified
    }
  )
  proxy_differences <- vapply(
    c(
      "hazard_ratio", "ci_95_lower", "ci_95_upper", "log_hr",
      "se_log_hr", "celecoxib_n", "celecoxib_events",
      "comparator_n", "comparator_events"
    ),
    function(column) {
      max(abs(
        as.numeric(proxy_run$estimates[[column]]) -
          as.numeric(main_result$estimates[[column]])
      ))
    },
    numeric(1)
  )
  assert_true(
    identical(proxy_run$estimates$model, main_result$estimates$model) &&
      identical(
        proxy_run$estimates$follow_up_mode,
        main_result$estimates$follow_up_mode
      ) &&
      identical(
        proxy_run$estimates$risk_window_start,
        main_result$estimates$risk_window_start
      ) &&
      all(proxy_differences <= 1e-12),
    sprintf(
      "Shared-callback proxy estimates must match the DAG-only run within 1e-12 (max difference %.6g).",
      max(proxy_differences)
    )
  )

  assert_source_db_unchanged(
    db_path,
    source_hash_before,
    source_snapshot_before,
    "Primary outcome model"
  )
  assert_pristine_source_snapshot(
    source_snapshot_before, "Primary outcome model"
  )

  collinear_subjects <- risk_set_collinearity_fixture_subjects()
  assert_true(
    nrow(collinear_subjects) == 64L &&
      sum(!is.na(collinear_subjects$bleed_offset)) == 16L &&
      all(table(collinear_subjects$cohort_definition_id) == 32L),
    "Risk-set collinearity fixture must contain 64 subjects and 16 events."
  )
  collinear_db_path <- file.path(scratch_root, "risk-set-collinear.duckdb")
  create_fixture_db(db_path = collinear_db_path, subjects = collinear_subjects)
  Sys.chmod(collinear_db_path, mode = "0444")
  assert_source_mode_read_only(
    collinear_db_path, "Risk-set collinearity fixture"
  )
  collinear_hash_before <- source_md5(collinear_db_path)
  collinear_snapshot_before <- read_source_snapshot(collinear_db_path)
  assert_pristine_source_snapshot(
    collinear_snapshot_before, "Risk-set collinearity fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = collinear_db_path,
    run = function(study) {
      fixture_data <- study_fixture_covariates(study)
      population <- fixture_data$population
      binary_matrix <- fixture_data$binary_matrix
      assert_true(
        nrow(population) == 64L &&
          sum(population$outcomeCount == 1L) == 16L &&
          all(study$arm_summary$n_events > 0L) &&
          length(unique(fixture_data$ages)) > 1L &&
          qr(fixture_data$design)$rank == ncol(fixture_data$design) &&
          all(vapply(
            colnames(binary_matrix),
            function(term) {
              all(vapply(
                c(0L, 1L),
                function(level) {
                  any(
                    population$outcomeCount == 1L &
                      binary_matrix[, term] == level
                  )
                },
                logical(1)
              ))
            },
            logical(1)
          )),
        "Risk-set collinearity fixture must pass overall rank, arm/event and covariate variation checks."
      )
      expect_error_matching(
        resolve_nsaid_cox_covariates(study),
        pattern = "risk-set|information",
        message = "resolve_nsaid_cox_covariates() must reject age that is constant within every event risk set.",
        mentions = c("age", "risk-set", "information")
      )
      expect_error_matching(
        fit_nsaid_outcome_models(study),
        pattern = "risk-set|information",
        message = "fit_nsaid_outcome_models() must reject age that is constant within every event risk set.",
        mentions = c("Adjusted", "age", "risk-set", "information")
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    collinear_db_path,
    collinear_hash_before,
    collinear_snapshot_before,
    "Risk-set collinearity fixture"
  )

  separation_subjects <- age_separation_fixture_subjects()
  assert_true(
    nrow(separation_subjects) == 64L &&
      sum(
        separation_subjects$arm == "celecoxib" &
          !is.na(separation_subjects$bleed_offset)
      ) == 16L &&
      sum(
        separation_subjects$arm == "non_selective_nsaid" &
          !is.na(separation_subjects$bleed_offset)
      ) == 16L,
    "Age-separation fixture must contain 64 subjects and 16/16 events."
  )
  separation_db_path <- file.path(scratch_root, "age-separation.duckdb")
  create_fixture_db(db_path = separation_db_path, subjects = separation_subjects)
  Sys.chmod(separation_db_path, mode = "0444")
  assert_source_mode_read_only(
    separation_db_path, "Age-separation fixture"
  )
  separation_hash_before <- source_md5(separation_db_path)
  separation_snapshot_before <- read_source_snapshot(separation_db_path)
  assert_pristine_source_snapshot(
    separation_snapshot_before, "Age-separation fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = separation_db_path,
    run = function(study) {
      fixture_data <- study_fixture_covariates(study)
      population <- fixture_data$population
      binary_matrix <- fixture_data$binary_matrix
      assert_true(
        nrow(population) == 64L &&
          sum(population$treatment == 1L) == 32L &&
          sum(population$treatment == 0L) == 32L &&
          sum(
            population$treatment == 1L & population$outcomeCount == 1L
          ) == 16L &&
          sum(
            population$treatment == 0L & population$outcomeCount == 1L
          ) == 16L &&
          length(unique(fixture_data$ages)) == 2L &&
          length(unique(population$treatment)) == 2L &&
          qr(fixture_data$design)$rank == ncol(fixture_data$design) &&
          all(vapply(
            colnames(binary_matrix),
            function(term) {
              all(vapply(
                c(0L, 1L),
                function(level) {
                  any(
                    population$outcomeCount == 1L &
                      binary_matrix[, term] == level
                  )
                },
                logical(1)
              ))
            },
            logical(1)
          )),
        "Age-separation fixture must satisfy all pre-fit checks before finite-MLE validation."
      )
      resolved <- resolve_nsaid_cox_covariates(study)
      assert_true(
        identical(resolved, fixture_data$planned),
        "Age-separation fixture must pass resolve_nsaid_cox_covariates() before failing the independent reference fit."
      )
      expect_reference_separation_error(
        fit_nsaid_outcome_models(study),
        expected_terms = "age",
        message = "fit_nsaid_outcome_models() must reject the review.md risk-set age-separation fixture with an actionable error naming only the implicated age term."
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    separation_db_path,
    separation_hash_before,
    separation_snapshot_before,
    "Age-separation fixture"
  )

  binary_separation_subjects <- binary_separation_fixture_subjects()
  assert_true(
    nrow(binary_separation_subjects) == 32L &&
      sum(!is.na(binary_separation_subjects$bleed_offset)) == 32L &&
      sum(
        binary_separation_subjects$arm == "celecoxib"
      ) == 16L &&
      sum(
        binary_separation_subjects$arm == "non_selective_nsaid"
      ) == 16L,
    "Binary-separation fixture must contain 32 subjects and 16/16 events."
  )
  binary_separation_db_path <- file.path(
    scratch_root, "binary-separation.duckdb"
  )
  create_fixture_db(
    db_path = binary_separation_db_path,
    subjects = binary_separation_subjects
  )
  Sys.chmod(binary_separation_db_path, mode = "0444")
  assert_source_mode_read_only(
    binary_separation_db_path, "Binary-separation fixture"
  )
  binary_separation_hash_before <- source_md5(binary_separation_db_path)
  binary_separation_snapshot_before <- read_source_snapshot(
    binary_separation_db_path
  )
  assert_pristine_source_snapshot(
    binary_separation_snapshot_before, "Binary-separation fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = binary_separation_db_path,
    run = function(study) {
      fixture_data <- study_fixture_covariates(study)
      population <- fixture_data$population
      binary_matrix <- fixture_data$binary_matrix
      gi_binary <- binary_matrix[, "prior_gi_bleed"]
      assert_true(
        nrow(population) == 32L &&
          all(population$outcomeCount == 1L) &&
          all(population$survivalTime[gi_binary == 1L] == 10) &&
          all(population$survivalTime[gi_binary == 0L] == 30) &&
          sum(
            population$treatment == 1L & population$outcomeCount == 1L
          ) == 16L &&
          sum(
            population$treatment == 0L & population$outcomeCount == 1L
          ) == 16L &&
          length(unique(fixture_data$ages)) > 1L &&
          qr(fixture_data$design)$rank == ncol(fixture_data$design) &&
          all(vapply(
            colnames(binary_matrix),
            function(term) {
              all(vapply(
                c(0L, 1L),
                function(level) {
                  any(
                    population$outcomeCount == 1L &
                      binary_matrix[, term] == level
                  )
                },
                logical(1)
              ))
            },
            logical(1)
          )),
        "Binary-separation fixture must satisfy all pre-fit checks before finite-MLE validation."
      )
      resolved <- resolve_nsaid_cox_covariates(study)
      assert_true(
        identical(resolved, fixture_data$planned),
        "Binary-separation fixture must pass resolve_nsaid_cox_covariates() before failing the independent reference fit."
      )
      expect_reference_separation_error(
        fit_nsaid_outcome_models(study),
        expected_terms = "prior_gi_bleed",
        message = "fit_nsaid_outcome_models() must reject binary risk-set separation in prior_gi_bleed with an actionable error naming only the implicated term."
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    binary_separation_db_path,
    binary_separation_hash_before,
    binary_separation_snapshot_before,
    "Binary-separation fixture"
  )

  multi_separation_subjects <- multi_binary_separation_fixture_subjects()
  assert_true(
    nrow(multi_separation_subjects) == 32L &&
      sum(!is.na(multi_separation_subjects$bleed_offset)) == 16L &&
      sum(
        multi_separation_subjects$arm == "celecoxib" &
          !is.na(multi_separation_subjects$bleed_offset)
      ) == 8L &&
      sum(
        multi_separation_subjects$arm == "non_selective_nsaid" &
          !is.na(multi_separation_subjects$bleed_offset)
      ) == 8L,
    "Multi-index separation fixture must contain 32 subjects and 8/8 events."
  )
  multi_separation_db_path <- file.path(
    scratch_root, "multi-binary-separation.duckdb"
  )
  create_fixture_db(
    db_path = multi_separation_db_path,
    subjects = multi_separation_subjects
  )
  Sys.chmod(multi_separation_db_path, mode = "0444")
  assert_source_mode_read_only(
    multi_separation_db_path, "Multi-index separation fixture"
  )
  multi_separation_hash_before <- source_md5(multi_separation_db_path)
  multi_separation_snapshot_before <- read_source_snapshot(
    multi_separation_db_path
  )
  assert_pristine_source_snapshot(
    multi_separation_snapshot_before, "Multi-index separation fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = multi_separation_db_path,
    run = function(study) {
      fixture_data <- study_fixture_covariates(study)
      population <- fixture_data$population
      binary_matrix <- fixture_data$binary_matrix
      assert_true(
        nrow(population) == 32L &&
          sum(population$outcomeCount == 1L) == 16L &&
          sum(
            population$treatment == 1L & population$outcomeCount == 1L
          ) == 8L &&
          sum(
            population$treatment == 0L & population$outcomeCount == 1L
          ) == 8L &&
          length(unique(fixture_data$ages)) > 1L &&
          qr(fixture_data$design)$rank == ncol(fixture_data$design) &&
          all(vapply(
            colnames(binary_matrix),
            function(term) {
              all(vapply(
                c(0L, 1L),
                function(level) {
                  any(
                    population$outcomeCount == 1L &
                      binary_matrix[, term] == level
                  )
                },
                logical(1)
              ))
            },
            logical(1)
          )),
        "Multi-index separation fixture must pass all pre-fit variation, rank and event checks."
      )
      resolved <- resolve_nsaid_cox_covariates(study)
      assert_true(
        identical(resolved, fixture_data$planned),
        "Multi-index separation fixture must pass resolve_nsaid_cox_covariates() before failing the independent reference fit."
      )
      expect_reference_separation_error(
        fit_nsaid_outcome_models(study),
        expected_terms = c("prior_cad", "prior_gi_bleed"),
        message = "fit_nsaid_outcome_models() must reject multi-index binary risk-set separation and name both implicated terms."
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    multi_separation_db_path,
    multi_separation_hash_before,
    multi_separation_snapshot_before,
    "Multi-index separation fixture"
  )

  duplicate_rank_subjects <- duplicate_dag_covariate_fixture_subjects()
  assert_true(
    nrow(duplicate_rank_subjects) == 130L &&
      identical(
        duplicate_rank_subjects$raw_cad_offsets,
        duplicate_rank_subjects$raw_hypertension_offsets
      ),
    "Duplicate-DAG-rank fixture must reuse the full fixture with identical CAD and hypertension raw offsets."
  )
  duplicate_rank_db_path <- file.path(
    scratch_root, "duplicate-dag-rank.duckdb"
  )
  create_fixture_db(
    db_path = duplicate_rank_db_path,
    subjects = duplicate_rank_subjects
  )
  Sys.chmod(duplicate_rank_db_path, mode = "0444")
  assert_source_mode_read_only(
    duplicate_rank_db_path, "Duplicate-DAG design-rank fixture"
  )
  duplicate_rank_hash_before <- source_md5(duplicate_rank_db_path)
  duplicate_rank_snapshot_before <- read_source_snapshot(
    duplicate_rank_db_path
  )
  assert_pristine_source_snapshot(
    duplicate_rank_snapshot_before, "Duplicate-DAG design-rank fixture"
  )
  with_nsaid_study_population(
    graph = graph,
    db_path = duplicate_rank_db_path,
    run = function(study) {
      fixture_data <- study_fixture_covariates(study)
      population <- fixture_data$population
      binary_matrix <- fixture_data$binary_matrix
      planned <- fixture_data$planned
      assert_true(
        planned[["prior_cad"]] != planned[["prior_hypertension"]] &&
          identical(
            binary_matrix[, "prior_cad"],
            binary_matrix[, "prior_hypertension"]
          ) &&
          all(c(0L, 1L) %in% binary_matrix[, "prior_cad"]) &&
          nrow(population) == 128L &&
          length(unique(fixture_data$ages)) > 1L &&
          all(vapply(
            colnames(binary_matrix),
            function(term) {
              all(vapply(
                c(0L, 1L),
                function(level) {
                  all(vapply(
                    c(1L, 2L),
                    function(arm_id) {
                      arm_value <- if (arm_id == 1L) 1 else 0
                      any(
                        population$treatment == arm_value &
                          population$outcomeCount == 1L &
                          binary_matrix[, term] == level
                      )
                    },
                    logical(1)
                  ))
                },
                logical(1)
              ))
            },
            logical(1)
          )),
        "Duplicate-DAG-rank fixture must have two distinct DAG IDs with identical varying binary values and events in both levels for both arms."
      )
      full_rank_without_duplicate <- fixture_data$design[
        , colnames(fixture_data$design) != "prior_cad", drop = FALSE
      ]
      assert_true(
        qr(fixture_data$design)$rank < ncol(fixture_data$design) &&
          qr(full_rank_without_duplicate)$rank ==
            ncol(full_rank_without_duplicate),
        "Duplicate-DAG-rank fixture must be deficient solely because prior_cad duplicates prior_hypertension."
      )
      expect_error_matching(
        resolve_nsaid_cox_covariates(study),
        pattern = "not full rank|full rank|rank",
        message = "resolve_nsaid_cox_covariates() must reject duplicated DAG binary design columns at the full-rank diagnostic.",
        mentions = c("prior_hypertension", "prior_cad")
      )
      observed <- expect_error_matching(
        fit_nsaid_outcome_models(study),
        pattern = "not full rank|full rank|rank",
        message = "Pre-fit validation must reject duplicated DAG binary design columns at the full-rank diagnostic.",
        mentions = c("prior_hypertension", "prior_cad", "2990", "3990")
      )
      assert_true(
        grepl("not full rank", observed, ignore.case = TRUE) &&
          grepl("collinear|degenerate", observed, ignore.case = TRUE) &&
          !grepl(
            "risk-set|information|monotone likelihood",
            observed,
            ignore.case = TRUE
          ),
        paste0(
          "Duplicate-DAG design-rank rejection must be the pre-fit full-rank diagnostic, not a later risk-set or separation check. Observed: ",
          observed
        )
      )
      invisible(NULL)
    }
  )
  assert_source_db_unchanged(
    duplicate_rank_db_path,
    duplicate_rank_hash_before,
    duplicate_rank_snapshot_before,
    "Duplicate-DAG design-rank fixture"
  )

  assert_true(
    identical(list_dag_scratch_dirs(), scratch_dirs_before),
    "No dag-baseline-covariates-* scratch directories should leak after execution."
  )
  assert_true(
    length(list.files(scratch_root, pattern = "\\.wal$")) == 0L,
    "No WAL files should remain in the test scratch directory."
  )

  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_nsaid_outcome_model_checks()
  cat("NSAID outcome model checks passed.\n")
}
