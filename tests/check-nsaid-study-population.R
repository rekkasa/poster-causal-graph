#!/usr/bin/env Rscript
#
# Acceptance checks for the NSAID study-population integration.
# Run from the restored project root with:
#   Rscript tests/check-nsaid-study-population.R

source("scripts/generate_simulated_cohorts.R")
source("scripts/review-causal-graph-generation.R")
source("R/dag_baseline_covariates.R")
source("R/nsaid_study_population.R")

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

date_day_diff <- function(later, earlier) {
  as.numeric(as.integer(later) - as.integer(earlier))
}

add_optional_offset <- function(index_date, offsets) {
  result <- as.Date(rep(NA_character_, length(index_date)))
  present <- !is.na(offsets)
  result[present] <- as.Date(index_date[present]) +
    as.integer(offsets[present])
  result
}

study_contract_fields <- c(
  "cohort_method_data", "population", "covariate_map",
  "dag_covariate_settings", "arm_summary", "zero_days_at_risk",
  "excluded_before_risk_start", "canonical", "connection_details",
  "follow_up_mode", "risk_window_start", "cohort_table", "cdm_schema",
  "results_schema", "outcome_table", "target_id", "comparator_id",
  "outcome_id"
)

omop_cdm_allowlist <- c(
  "condition_occurrence", "condition_era", "drug_exposure", "drug_era",
  "drug_strength", "measurement", "observation", "visit_occurrence",
  "visit_detail", "procedure_occurrence", "device_exposure", "death",
  "care_site", "provider", "location", "cdm_source", "concept",
  "concept_ancestor", "concept_relationship", "vocabulary", "domain",
  "concept_class", "relationship"
)

mode_tables <- function(mode) {
  if (identical(mode, "on_treatment")) {
    return(list(
      follow_up = "results.nsaid_on_treatment",
      follow_up_name = "nsaid_on_treatment",
      cohort = "results.cohort_on_treatment",
      cohort_name = "cohort_on_treatment",
      has_first_era_end_date = TRUE
    ))
  }
  if (identical(mode, "itt_365")) {
    return(list(
      follow_up = "results.nsaid_follow_up",
      follow_up_name = "nsaid_follow_up",
      cohort = "results.cohort",
      cohort_name = "cohort",
      has_first_era_end_date = FALSE
    ))
  }
  stop("Unknown fixture follow-up mode: ", mode, call. = FALSE)
}

fixture_subjects <- function() {
  subjects <- data.frame(
    person_id = c(
      as.character(101:126), "9007199254740995", "9007199254740997"
    ),
    cohort_definition_id = c(
      1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L, 1L,
      1L, 1L, 1L, 1L, 1L, 1L,
      2L, 2L, 2L, 2L, 2L, 2L, 2L,
      1L, 2L
    ),
    index_date = as.Date(c(
      "2020-02-29", "2021-06-15", "2022-03-10", "2023-04-20",
      "2019-07-04", "2024-01-15", "2018-11-30", "2017-08-22",
      "2016-05-05", "2020-01-10", "2021-02-01", "2021-08-10",
      "2020-07-01", "2022-02-01", "2022-04-01", "2022-06-01",
      "2022-08-01", "2022-09-01", "2021-03-01", "2022-10-01",
      "2022-11-01", "2023-01-01", "2023-02-01", "2023-03-01",
      "2023-04-01", "2023-05-01", "2021-01-10", "2022-05-05"
    )),
    year_of_birth = c(
      1980L, 1975L, 1990L, 1985L, 1970L, 1995L, 1960L, 1965L,
      1978L, 1968L, 1955L, 1962L, 1983L, 1972L, 1974L, 1976L,
      1979L, 1981L, 1982L, 1984L, 1986L, 1987L, 1988L, 1989L,
      1991L, 1992L, 1950L, 1980L
    ),
    gender_concept_id = c(
      8507L, 8532L, 8507L, 8532L, 8507L, 8532L, 8507L, 8532L,
      8507L, 8532L, 8507L, 8532L, 8507L, 8532L, 8507L, 8532L,
      8507L, 8532L, 8507L, 8532L, 8507L, 8532L, 8507L, 8532L,
      8507L, 8532L, 8532L, 8507L
    ),
    obs_end_offset = c(
      500L, 500L, 500L, 500L, 500L, 500L, 500L, 500L, 0L, 400L,
      400L, 400L, 400L, 500L, 500L, 500L, 500L, 500L, 500L,
      400L, 500L, 500L, 46L, 400L, 200L, 45L, 400L, 400L
    ),
    death_offset = as.integer(c(
      NA, NA, NA, NA, NA, 50L, 1L, 0L, NA, NA, NA, NA, NA,
      NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA
    )),
    first_era_end_offset = c(
      500L, 400L, 500L, 500L, 500L, 400L, 500L, 400L, 400L, 400L,
      400L, 400L, 400L, 500L, 500L, 200L, 45L, 46L, 500L,
      400L, 500L, 45L, 46L, 400L, 200L, 100L, 400L, 400L
    ),
    stringsAsFactors = FALSE
  )
  subjects$spell_style <- rep("single", nrow(subjects))
  subjects$spell_style[10:12] <- c("overlap", "adjacent", "duplicate_nested")
  subjects$arm <- c("celecoxib", "non_selective_nsaid")[
    subjects$cohort_definition_id
  ]
  subjects$raw_gi_offsets <- list(
    c(-800L, -500L, -10L), 1L, 365L, 366L, c(-1L, 0L), integer(0),
    1L, integer(0), integer(0), c(-50L, 10L), 250L, 250L,
    c(-20L, 250L), 46L, 45L, integer(0), integer(0), integer(0), 480L,
    -800L, 45L, integer(0), integer(0), 20L, 45L, integer(0),
    20L, integer(0)
  )
  subjects$raw_ulcer_offsets <- list(
    c(-800L, -100L), c(-365L, 0L), -1L, -500L, 1L, -1L, integer(0),
    c(-500L, -10L), integer(0), c(-50L, 0L), 1L, integer(0), -800L,
    -1L, 0L, integer(0), -500L, integer(0), 1L, -365L, integer(0),
    -800L, 0L, -1L, integer(0), 1L, -10L, integer(0)
  )
  subjects$raw_hypertension_offsets <- list(
    -500L, c(-1L, 1L), c(-800L, 0L), 1L, -1L, 0L, -1L, integer(0),
    1L, -50L, -500L, 0L, -800L, -500L, integer(0), -1L, integer(0),
    1L, -800L, -1L, integer(0), 0L, -500L, integer(0), 1L, -1L,
    -1L, -10L
  )
  subjects$raw_cad_offsets <- list(
    c(-1L, 0L), -800L, 1L, -500L, integer(0), -500L, -1L, 1L,
    -800L, integer(0), -10L, -1L, 0L, -800L, -1L, integer(0), 1L,
    -500L, integer(0), -1L, 0L, -800L, -1L, 1L, integer(0), -10L,
    -500L, -1L
  )
  subjects
}

first_recorded_bleed_offset <- function(offsets, max_offset) {
  positive <- offsets[
    !is.na(offsets) & offsets >= 1L & offsets <= max_offset
  ]
  if (length(positive) == 0L) return(NA_integer_)
  as.integer(min(positive))
}

normalize_fixture_subjects <- function(subjects) {
  normalized <- subjects
  n <- nrow(normalized)
  if (!("death_offset" %in% names(normalized))) {
    normalized$death_offset <- rep(NA_integer_, n)
  }
  normalized$death_offset <- as.integer(normalized$death_offset)
  normalized$obs_end_offset <- as.integer(normalized$obs_end_offset)
  if (!("gender_concept_id" %in% names(normalized))) {
    normalized$gender_concept_id <- rep(8507L, n)
  }
  normalized$gender_concept_id <- as.integer(normalized$gender_concept_id)
  if (!("first_era_end_offset" %in% names(normalized))) {
    normalized$first_era_end_offset <- normalized$obs_end_offset
  }
  normalized$first_era_end_offset <- as.integer(
    normalized$first_era_end_offset
  )
  if (!("spell_style" %in% names(normalized))) {
    normalized$spell_style <- rep("single", n)
  }
  if (!("arm" %in% names(normalized))) {
    normalized$arm <- c("celecoxib", "non_selective_nsaid")[
      normalized$cohort_definition_id
    ]
  }
  for (column in c(
      "raw_gi_offsets", "raw_ulcer_offsets",
      "raw_hypertension_offsets", "raw_cad_offsets")) {
    if (!(column %in% names(normalized))) {
      normalized[[column]] <- replicate(n, integer(0), simplify = FALSE)
    }
  }
  normalized
}

fixture_derived <- function(subjects, follow_up_mode = "itt_365") {
  if (!(follow_up_mode %in% c("itt_365", "on_treatment"))) {
    stop("Unknown fixture follow-up mode: ", follow_up_mode, call. = FALSE)
  }
  derived <- normalize_fixture_subjects(subjects)
  derived$observation_end_date <- derived$index_date +
    as.integer(derived$obs_end_offset)
  derived$recorded_death_date <- add_optional_offset(
    derived$index_date, derived$death_offset
  )
  derived$first_era_end_date <- derived$index_date +
    as.integer(derived$first_era_end_offset)
  prior_flag <- function(offsets) {
    any(!is.na(offsets) & offsets < 0L)
  }
  derived$prior_peptic_ulcer <- vapply(
    derived$raw_ulcer_offsets, prior_flag, logical(1)
  )
  derived$prior_gi_bleed <- vapply(
    derived$raw_gi_offsets, prior_flag, logical(1)
  )
  derived$prior_hypertension <- vapply(
    derived$raw_hypertension_offsets, prior_flag, logical(1)
  )
  derived$prior_cad <- vapply(
    derived$raw_cad_offsets, prior_flag, logical(1)
  )
  derived$age_years <- as.numeric(
    derived$index_date - as.Date(paste0(derived$year_of_birth, "-01-01"))
  ) / 365.25
  spell_starts <- c(
    single = -900L, overlap = -1000L, adjacent = -950L,
    duplicate_nested = -1000L
  )
  derived$spell_start_date <- derived$index_date +
    as.integer(spell_starts[derived$spell_style])

  if (identical(follow_up_mode, "itt_365")) {
    horizon_offset <- rep(365L, nrow(derived))
    available_offset <- pmin(
      horizon_offset,
      derived$obs_end_offset,
      ifelse(is.na(derived$death_offset), 365L, derived$death_offset)
    )
  } else {
    horizon_offset <- derived$first_era_end_offset
    available_offset <- pmin(
      horizon_offset,
      derived$obs_end_offset,
      ifelse(
        is.na(derived$death_offset),
        derived$first_era_end_offset,
        derived$death_offset
      )
    )
  }
  available_offset <- as.integer(available_offset)
  bleed_offset <- as.integer(mapply(
    first_recorded_bleed_offset,
    derived$raw_gi_offsets,
    available_offset,
    USE.NAMES = FALSE
  ))
  derived$available_end_offset <- available_offset
  derived$available_follow_up_end_date <- derived$index_date + available_offset
  derived$recorded_bleed_offset <- bleed_offset
  derived$recorded_gi_bleed_date <- add_optional_offset(
    derived$index_date, bleed_offset
  )

  if (identical(follow_up_mode, "itt_365")) {
    derived$follow_up_status <- ifelse(
      !is.na(bleed_offset),
      "recorded_gi_bleed",
      ifelse(
        !is.na(derived$death_offset) & derived$death_offset <= 365L &
          derived$death_offset <= derived$obs_end_offset,
        "recorded_death_without_bleed",
        ifelse(
          derived$obs_end_offset < 365L,
          "observation_ended_without_recorded_event",
          "completed_without_recorded_event"
        )
      )
    )
  } else {
    derived$follow_up_status <- ifelse(
      !is.na(bleed_offset),
      "recorded_gi_bleed",
      ifelse(
        !is.na(derived$death_offset) &
          derived$death_offset <= derived$first_era_end_offset &
          derived$death_offset <= derived$obs_end_offset,
        "recorded_death_without_bleed",
        ifelse(
          derived$obs_end_offset < derived$first_era_end_offset,
          "observation_ended_without_recorded_event",
          "treatment_ended_without_recorded_event"
        )
      )
    )
  }
  derived
}

fixture_observation_periods <- function(derived) {
  rows <- list()
  add <- function(person_id, start_date, end_date) {
    rows[[length(rows) + 1L]] <<- data.frame(
      person_id = person_id,
      observation_period_start_date = as.Date(start_date),
      observation_period_end_date = as.Date(end_date),
      stringsAsFactors = FALSE
    )
  }
  for (index in seq_len(nrow(derived))) {
    person_id <- derived$person_id[[index]]
    index_date <- derived$index_date[[index]]
    observation_end_date <- derived$observation_end_date[[index]]
    style <- derived$spell_style[[index]]
    if (identical(style, "single")) {
      add(person_id, index_date - 900L, observation_end_date)
    } else if (identical(style, "overlap")) {
      add(person_id, index_date - 1000L, index_date + 200L)
      add(person_id, index_date - 100L, observation_end_date)
    } else if (identical(style, "adjacent")) {
      add(person_id, index_date - 950L, index_date + 100L)
      add(person_id, index_date + 101L, observation_end_date)
    } else if (identical(style, "duplicate_nested")) {
      add(person_id, index_date - 1000L, observation_end_date)
      add(person_id, index_date - 1000L, observation_end_date)
      add(person_id, index_date - 50L, index_date + 150L)
      add(person_id, index_date - 300L, index_date + 300L)
    } else {
      stop("Unknown fixture spell style: ", style, call. = FALSE)
    }
  }
  periods <- do.call(rbind, rows)
  periods$observation_period_id <- seq_len(nrow(periods))
  periods[, c(
    "observation_period_id", "person_id",
    "observation_period_start_date", "observation_period_end_date"
  )]
}

fixture_conditions <- function(derived) {
  rows <- list()
  add <- function(person_id, concept_id, condition_date) {
    rows[[length(rows) + 1L]] <<- data.frame(
      person_id = person_id,
      condition_concept_id = as.integer(concept_id),
      condition_start_date = as.Date(condition_date),
      stringsAsFactors = FALSE
    )
  }
  for (index in seq_len(nrow(derived))) {
    person_id <- derived$person_id[[index]]
    index_date <- derived$index_date[[index]]
    groups <- list(
      list(concept = 4027663L, offsets = derived$raw_ulcer_offsets[[index]]),
      list(
        concept = 320128L,
        offsets = derived$raw_hypertension_offsets[[index]]
      ),
      list(concept = 317576L, offsets = derived$raw_cad_offsets[[index]]),
      list(concept = 192671L, offsets = derived$raw_gi_offsets[[index]])
    )
    for (group in groups) {
      for (offset in group$offsets) {
        add(person_id, group$concept, index_date + as.integer(offset))
      }
    }
  }
  conditions <- do.call(rbind, rows)
  rownames(conditions) <- NULL
  conditions$condition_occurrence_id <- seq_len(nrow(conditions))
  conditions[, c(
    "condition_occurrence_id", "person_id", "condition_concept_id",
    "condition_start_date"
  )]
}

fixture_index_dates <- function(derived) {
  stats::setNames(as.Date(derived$index_date), as.character(derived$person_id))
}

fixture_proxy_condition_rows <- function(derived) {
  index_dates <- fixture_index_dates(derived)
  specs <- data.frame(
    person_id = c(
      "101", "101", "102", "104", "105", "9007199254740995",
      "9007199254740997", "119", "125"
    ),
    offset = c(-30L, 0L, 1L, -400L, 0L, -1L, -20L, 200L, -10L),
    stringsAsFactors = FALSE
  )
  dates <- as.Date(unname(index_dates[specs$person_id]) + specs$offset)
  data.frame(
    condition_occurrence_id = 900000L + seq_len(nrow(specs)),
    person_id = specs$person_id,
    condition_concept_id = rep(80180L, nrow(specs)),
    condition_start_date = dates,
    stringsAsFactors = FALSE
  )
}

fixture_drug_era_rows <- function(derived) {
  index_dates <- fixture_index_dates(derived)
  specs <- data.frame(
    person_id = c(
      "101", "101", "102", "103", "104", "105", "108",
      "9007199254740995", "110", "124"
    ),
    drug_concept_id = c(
      1118084L, 1124300L, 1124300L, 1118084L, 1118084L, 1124300L,
      0L, 1118084L, 1124300L, 1118084L
    ),
    start_offset = c(-30L, -400L, 0L, 1L, -200L, -800L, -5L, -1L, -50L, 0L),
    end_offset = c(30L, -399L, 20L, 30L, -100L, -799L, -4L, 50L, -49L, 15L),
    stringsAsFactors = FALSE
  )
  data.frame(
    drug_era_id = seq_len(nrow(specs)),
    person_id = specs$person_id,
    drug_concept_id = specs$drug_concept_id,
    drug_era_start_date = as.Date(
      unname(index_dates[specs$person_id]) + specs$start_offset
    ),
    drug_era_end_date = as.Date(
      unname(index_dates[specs$person_id]) + specs$end_offset
    ),
    drug_exposure_count = rep(1L, nrow(specs)),
    days_supplied = pmax(1L, specs$end_offset - specs$start_offset + 1L),
    stringsAsFactors = FALSE
  )
}

fixture_measurement_rows <- function(derived) {
  index_dates <- fixture_index_dates(derived)
  specs <- data.frame(
    person_id = c(
      "101", "101", "102", "103", "104", "105", "106",
      "9007199254740995", "9007199254740997", "112"
    ),
    measurement_concept_id = c(
      3004244L, 3012888L, 3004244L, 3012888L, 3004244L, 3012888L,
      0L, 3004244L, 3012888L, 3004244L
    ),
    offset = c(-20L, 0L, 1L, -300L, -500L, -1L, -1L, -1L, -10L, 0L),
    stringsAsFactors = FALSE
  )
  data.frame(
    measurement_id = seq_len(nrow(specs)),
    person_id = specs$person_id,
    measurement_concept_id = specs$measurement_concept_id,
    measurement_date = as.Date(
      unname(index_dates[specs$person_id]) + specs$offset
    ),
    measurement_type_concept_id = rep(0L, nrow(specs)),
    value_as_number = rep(1, nrow(specs)),
    unit_concept_id = rep(0L, nrow(specs)),
    stringsAsFactors = FALSE
  )
}

fixture_observation_rows <- function(derived) {
  index_dates <- fixture_index_dates(derived)
  specs <- data.frame(
    person_id = c(
      "101", "102", "103", "104", "105", "107", "110", "112",
      "9007199254740997"
    ),
    observation_concept_id = c(
      4000001L, 4000002L, 4000001L, 4000002L, 4000001L, 0L, 4000001L,
      4000002L, 4000002L
    ),
    offset = c(-15L, 0L, -400L, 1L, -1L, -5L, -500L, -10L, -350L),
    stringsAsFactors = FALSE
  )
  data.frame(
    observation_id = seq_len(nrow(specs)),
    person_id = specs$person_id,
    observation_concept_id = specs$observation_concept_id,
    observation_date = as.Date(
      unname(index_dates[specs$person_id]) + specs$offset
    ),
    observation_type_concept_id = rep(0L, nrow(specs)),
    stringsAsFactors = FALSE
  )
}

fixture_visit_rows <- function(derived) {
  index_dates <- fixture_index_dates(derived)
  specs <- data.frame(
    person_id = c(
      "101", "101", "102", "102", "103", "104", "105", "106", "107",
      "110", "9007199254740995", "9007199254740997"
    ),
    visit_concept_id = c(
      9201L, 9202L, 9201L, 9202L, 9201L, 9201L, 9201L, 9201L, 0L,
      9201L, 9202L, 9201L
    ),
    start_offset = c(
      -300L, -10L, -400L, -100L, -365L, -366L, 0L, 1L, -10L,
      -200L, -100L, -30L
    ),
    end_offset = c(
      -299L, -9L, -380L, -95L, -360L, -365L, 0L, 2L, -9L,
      -150L, -50L, -20L
    ),
    stringsAsFactors = FALSE
  )
  data.frame(
    visit_occurrence_id = seq_len(nrow(specs)),
    person_id = specs$person_id,
    visit_concept_id = specs$visit_concept_id,
    visit_start_date = as.Date(
      unname(index_dates[specs$person_id]) + specs$start_offset
    ),
    visit_end_date = as.Date(
      unname(index_dates[specs$person_id]) + specs$end_offset
    ),
    visit_type_concept_id = rep(0L, nrow(specs)),
    stringsAsFactors = FALSE
  )
}

fixture_death_rows <- function(derived) {
  deaths <- derived[!is.na(derived$death_offset), , drop = FALSE]
  data.frame(
    person_id = deaths$person_id,
    death_date = as.Date(deaths$recorded_death_date),
    death_type_concept_id = rep(0L, nrow(deaths)),
    stringsAsFactors = FALSE
  )
}

fixture_concept_rows <- function() {
  concept_ids <- c(
    4027663L, 320128L, 317576L, 192671L, 80180L, 8507L, 8532L,
    1118084L, 1124300L, 3004244L, 3012888L, 4000001L, 4000002L,
    9201L, 9202L
  )
  concept_names <- c(
    "Peptic ulcer", "Hypertension", "Coronary artery disease",
    "GI bleed", "Osteoarthritis", "Male", "Female", "Celecoxib",
    "Naproxen", "Heart rate", "Body weight", "Synthetic observation A",
    "Synthetic observation B", "Inpatient visit", "Outpatient visit"
  )
  domain_ids <- c(
    rep("Condition", 5L), "Gender", "Gender", "Drug", "Drug",
    "Measurement", "Measurement", "Observation", "Observation",
    "Visit", "Visit"
  )
  vocabulary_ids <- c(
    rep("SNOMED", 5L), "Gender", "Gender", "RxNorm", "RxNorm",
    "LOINC", "LOINC", "SNOMED", "SNOMED", "SNOMED", "SNOMED"
  )
  concept_classes <- c(
    rep("Clinical Finding", 5L), "Gender", "Gender", "Ingredient",
    "Ingredient", "Clinical Observation", "Clinical Observation",
    "Clinical Observation", "Clinical Observation", "Visit", "Visit"
  )
  data.frame(
    concept_id = concept_ids,
    concept_name = concept_names,
    domain_id = domain_ids,
    vocabulary_id = vocabulary_ids,
    concept_class_id = concept_classes,
    standard_concept = rep("S", length(concept_ids)),
    concept_code = as.character(concept_ids),
    valid_start_date = rep(as.Date("1970-01-01"), length(concept_ids)),
    valid_end_date = rep(as.Date("2099-12-31"), length(concept_ids)),
    invalid_reason = rep(NA_character_, length(concept_ids)),
    stringsAsFactors = FALSE
  )
}

fixture_concept_ancestor_rows <- function() {
  concept_ids <- fixture_concept_rows()$concept_id
  data.frame(
    ancestor_concept_id = concept_ids,
    descendant_concept_id = concept_ids,
    min_levels_of_separation = rep(0L, length(concept_ids)),
    max_levels_of_separation = rep(0L, length(concept_ids)),
    stringsAsFactors = FALSE
  )
}

fixture_concept_relationship_rows <- function() {
  data.frame(
    concept_id_1 = c(80180L, 4027663L, 192671L),
    concept_id_2 = c(192671L, 192671L, 4027663L),
    relationship_id = c("Maps to", "Maps to", "Maps to"),
    valid_start_date = rep(as.Date("1970-01-01"), 3L),
    valid_end_date = rep(as.Date("2099-12-31"), 3L),
    invalid_reason = rep(NA_character_, 3L),
    stringsAsFactors = FALSE
  )
}

fixture_care_site_rows <- function() {
  data.frame(
    care_site_id = c(1L, 2L),
    care_site_name = c("Synthetic clinic", "Synthetic hospital"),
    place_of_service_concept_id = c(0L, 0L),
    location_id = c(0L, 0L),
    stringsAsFactors = FALSE
  )
}

fixture_provider_rows <- function() {
  data.frame(
    provider_id = c(1L, 2L),
    provider_name = c("Synthetic provider A", "Synthetic provider B"),
    gender_concept_id = c(8507L, 8532L),
    year_of_birth = c(1970L, 1980L),
    care_site_id = c(1L, 2L),
    stringsAsFactors = FALSE
  )
}

create_fixture_db <- function(db_path, subjects = fixture_subjects()) {
  assert_true(
    !file.exists(db_path),
    paste0("Fixture database already exists: ", db_path, ".")
  )
  derived_itt <- fixture_derived(subjects, "itt_365")
  derived_on_treatment <- fixture_derived(subjects, "on_treatment")
  connection <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE), dbdir = db_path
  )
  frame <- function(...) data.frame(..., stringsAsFactors = FALSE)
  append_table <- function(schema, table, data) {
    DBI::dbAppendTable(
      connection, DBI::Id(schema = schema, table = table), data
    )
  }
  tryCatch(
    {
      DBI::dbExecute(connection, "CREATE SCHEMA results")
      create_table <- function(name, columns) {
        DBI::dbExecute(connection, sprintf(
          "CREATE TABLE %s (%s)", name, paste(columns, collapse = ", ")
        ))
      }
      create_table("main.person", c(
        "person_id BIGINT", "year_of_birth INTEGER",
        "gender_concept_id INTEGER"
      ))
      create_table("main.condition_occurrence", c(
        "condition_occurrence_id BIGINT", "person_id BIGINT",
        "condition_concept_id INTEGER", "condition_type_concept_id INTEGER",
        "condition_status_concept_id INTEGER", "stop_reason VARCHAR",
        "provider_id BIGINT", "visit_occurrence_id BIGINT",
        "condition_start_date DATE", "condition_start_datetime TIMESTAMP",
        "condition_end_date DATE", "condition_end_datetime TIMESTAMP",
        "condition_source_value VARCHAR", "condition_source_concept_id INTEGER",
        "condition_status_source_value VARCHAR"
      ))
      create_table("main.observation_period", c(
        "observation_period_id BIGINT", "person_id BIGINT",
        "observation_period_start_date DATE", "observation_period_end_date DATE"
      ))
      create_table("main.concept", c(
        "concept_id INTEGER", "concept_name VARCHAR", "domain_id VARCHAR",
        "vocabulary_id VARCHAR", "concept_class_id VARCHAR",
        "standard_concept VARCHAR", "concept_code VARCHAR",
        "valid_start_date DATE", "valid_end_date DATE", "invalid_reason VARCHAR"
      ))
      create_table("main.concept_ancestor", c(
        "ancestor_concept_id INTEGER", "descendant_concept_id INTEGER",
        "min_levels_of_separation INTEGER", "max_levels_of_separation INTEGER"
      ))
      create_table("main.concept_relationship", c(
        "concept_id_1 INTEGER", "concept_id_2 INTEGER",
        "relationship_id VARCHAR", "valid_start_date DATE",
        "valid_end_date DATE", "invalid_reason VARCHAR"
      ))
      create_table("main.drug_era", c(
        "drug_era_id BIGINT", "person_id BIGINT",
        "drug_concept_id INTEGER", "drug_era_start_date DATE",
        "drug_era_end_date DATE", "drug_exposure_count INTEGER",
        "days_supplied INTEGER"
      ))
      create_table("main.measurement", c(
        "measurement_id BIGINT", "person_id BIGINT",
        "measurement_concept_id INTEGER", "measurement_date DATE",
        "measurement_type_concept_id INTEGER", "value_as_number DOUBLE",
        "unit_concept_id INTEGER"
      ))
      create_table("main.observation", c(
        "observation_id BIGINT", "person_id BIGINT",
        "observation_concept_id INTEGER", "observation_date DATE",
        "observation_type_concept_id INTEGER"
      ))
      create_table("main.visit_occurrence", c(
        "visit_occurrence_id BIGINT", "person_id BIGINT",
        "visit_concept_id INTEGER", "visit_start_date DATE",
        "visit_end_date DATE", "visit_type_concept_id INTEGER"
      ))
      create_table("main.death", c(
        "person_id BIGINT", "death_date DATE",
        "death_type_concept_id INTEGER"
      ))
      create_table("main.care_site", c(
        "care_site_id BIGINT", "care_site_name VARCHAR",
        "place_of_service_concept_id INTEGER", "location_id BIGINT"
      ))
      create_table("main.provider", c(
        "provider_id BIGINT", "provider_name VARCHAR",
        "gender_concept_id INTEGER", "year_of_birth INTEGER",
        "care_site_id BIGINT"
      ))
      create_table("main.not_a_cdm_table", c("dummy INTEGER"))
      create_table("results.cohort", c(
        "cohort_definition_id BIGINT", "subject_id BIGINT",
        "cohort_start_date DATE", "cohort_end_date DATE"
      ))
      create_table("results.nsaid_follow_up", c(
        "person_id BIGINT", "cohort_definition_id BIGINT", "arm VARCHAR",
        "index_date DATE", "age_years DOUBLE", "gender_concept_id INTEGER",
        "observation_end_date DATE", "recorded_death_date DATE",
        "available_follow_up_end_date DATE", "recorded_gi_bleed_date DATE",
        "follow_up_status VARCHAR", "prior_peptic_ulcer BOOLEAN",
        "prior_gi_bleed BOOLEAN", "prior_hypertension BOOLEAN",
        "prior_cad BOOLEAN"
      ))
      create_table("results.cohort_on_treatment", c(
        "cohort_definition_id BIGINT", "subject_id BIGINT",
        "cohort_start_date DATE", "cohort_end_date DATE"
      ))
      create_table("results.nsaid_on_treatment", c(
        "person_id BIGINT", "cohort_definition_id BIGINT", "arm VARCHAR",
        "index_date DATE", "age_years DOUBLE", "gender_concept_id INTEGER",
        "observation_end_date DATE", "recorded_death_date DATE",
        "first_era_end_date DATE", "available_follow_up_end_date DATE",
        "recorded_gi_bleed_date DATE", "follow_up_status VARCHAR",
        "prior_peptic_ulcer BOOLEAN", "prior_gi_bleed BOOLEAN",
        "prior_hypertension BOOLEAN", "prior_cad BOOLEAN"
      ))

      append_table("main", "concept", fixture_concept_rows())
      append_table(
        "main", "concept_ancestor", fixture_concept_ancestor_rows()
      )
      append_table(
        "main", "concept_relationship", fixture_concept_relationship_rows()
      )
      append_table("main", "person", frame(
        person_id = derived_itt$person_id,
        year_of_birth = derived_itt$year_of_birth,
        gender_concept_id = derived_itt$gender_concept_id
      ))
      append_table(
        "main", "observation_period",
        fixture_observation_periods(derived_itt)
      )
      baseline_conditions <- fixture_conditions(derived_itt)
      proxy_conditions <- fixture_proxy_condition_rows(derived_itt)
      all_conditions <- rbind(baseline_conditions, proxy_conditions)
      rownames(all_conditions) <- NULL
      append_table("main", "condition_occurrence", all_conditions)
      append_table("main", "drug_era", fixture_drug_era_rows(derived_itt))
      append_table("main", "measurement", fixture_measurement_rows(derived_itt))
      append_table("main", "observation", fixture_observation_rows(derived_itt))
      append_table(
        "main", "visit_occurrence", fixture_visit_rows(derived_itt)
      )
      append_table("main", "death", fixture_death_rows(derived_itt))
      append_table("main", "care_site", fixture_care_site_rows())
      append_table("main", "provider", fixture_provider_rows())
      append_table("main", "not_a_cdm_table", frame(dummy = c(1L, 2L)))

      append_table("results", "cohort", frame(
        cohort_definition_id = derived_itt$cohort_definition_id,
        subject_id = derived_itt$person_id,
        cohort_start_date = derived_itt$index_date,
        cohort_end_date = derived_itt$available_follow_up_end_date
      ))
      append_table("results", "nsaid_follow_up", frame(
        person_id = derived_itt$person_id,
        cohort_definition_id = derived_itt$cohort_definition_id,
        arm = derived_itt$arm,
        index_date = derived_itt$index_date,
        age_years = derived_itt$age_years,
        gender_concept_id = derived_itt$gender_concept_id,
        observation_end_date = derived_itt$observation_end_date,
        recorded_death_date = derived_itt$recorded_death_date,
        available_follow_up_end_date =
          derived_itt$available_follow_up_end_date,
        recorded_gi_bleed_date = derived_itt$recorded_gi_bleed_date,
        follow_up_status = derived_itt$follow_up_status,
        prior_peptic_ulcer = derived_itt$prior_peptic_ulcer,
        prior_gi_bleed = derived_itt$prior_gi_bleed,
        prior_hypertension = derived_itt$prior_hypertension,
        prior_cad = derived_itt$prior_cad
      ))
      append_table("results", "cohort_on_treatment", frame(
        cohort_definition_id = derived_on_treatment$cohort_definition_id,
        subject_id = derived_on_treatment$person_id,
        cohort_start_date = derived_on_treatment$index_date,
        cohort_end_date =
          derived_on_treatment$available_follow_up_end_date
      ))
      append_table("results", "nsaid_on_treatment", frame(
        person_id = derived_on_treatment$person_id,
        cohort_definition_id = derived_on_treatment$cohort_definition_id,
        arm = derived_on_treatment$arm,
        index_date = derived_on_treatment$index_date,
        age_years = derived_on_treatment$age_years,
        gender_concept_id = derived_on_treatment$gender_concept_id,
        observation_end_date = derived_on_treatment$observation_end_date,
        recorded_death_date = derived_on_treatment$recorded_death_date,
        first_era_end_date = derived_on_treatment$first_era_end_date,
        available_follow_up_end_date =
          derived_on_treatment$available_follow_up_end_date,
        recorded_gi_bleed_date =
          derived_on_treatment$recorded_gi_bleed_date,
        follow_up_status = derived_on_treatment$follow_up_status,
        prior_peptic_ulcer = derived_on_treatment$prior_peptic_ulcer,
        prior_gi_bleed = derived_on_treatment$prior_gi_bleed,
        prior_hypertension = derived_on_treatment$prior_hypertension,
        prior_cad = derived_on_treatment$prior_cad
      ))
    },
    finally = DBI::dbDisconnect(connection, shutdown = TRUE)
  )
  assert_true(
    !file.exists(paste0(db_path, ".wal")),
    paste0("Closed fixture database must not have a WAL: ", db_path, ".")
  )
  list(itt_365 = derived_itt, on_treatment = derived_on_treatment)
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

list_task005_scratch <- function() {
  sort(list.files(
    tempdir(),
    pattern = "^dag-baseline-covariates-",
    full.names = TRUE
  ))
}

expected_canonical <- function(derived) {
  canonical <- data.frame(
    person_id = as.character(derived$person_id),
    cohort_definition_id = as.integer(derived$cohort_definition_id),
    arm = as.character(derived$arm),
    follow_up_status = as.character(derived$follow_up_status),
    prior_gi_bleed = as.logical(derived$prior_gi_bleed),
    index_date = as.Date(derived$index_date),
    spell_start_date = as.Date(derived$spell_start_date),
    observation_end_date = as.Date(derived$observation_end_date),
    available_follow_up_end_date =
      as.Date(derived$available_follow_up_end_date),
    recorded_death_date = as.Date(derived$recorded_death_date),
    recorded_gi_bleed_date = as.Date(derived$recorded_gi_bleed_date),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  canonical <- canonical[
    order(canonical$person_id, method = "radix"), , drop = FALSE
  ]
  rownames(canonical) <- NULL
  canonical
}

expected_exclusions <- function(canonical, risk_window_start) {
  risk_end <- as.integer(canonical$available_follow_up_end_date) -
    as.integer(canonical$index_date)
  event_day <- as.integer(canonical$recorded_gi_bleed_date) -
    as.integer(canonical$index_date)
  zero_days_mask <- risk_end == 0L
  early_bleed_mask <- !zero_days_mask & !is.na(event_day) &
    event_day < risk_window_start
  short_fu_mask <- !zero_days_mask & !early_bleed_mask &
    risk_end < risk_window_start
  retained_mask <- !(zero_days_mask | early_bleed_mask | short_fu_mask)
  reason <- rep(NA_character_, nrow(canonical))
  reason[zero_days_mask] <- "zero_days_at_risk"
  reason[early_bleed_mask] <- "bleed_before_risk_start"
  reason[short_fu_mask] <- "follow_up_ended_before_risk_start"
  list(
    risk_end = risk_end,
    event_day = event_day,
    zero_days_mask = zero_days_mask,
    early_bleed_mask = early_bleed_mask,
    short_fu_mask = short_fu_mask,
    retained_mask = retained_mask,
    reason = reason
  )
}

expected_arm_summary <- function(canonical, risk_window_start) {
  masks <- expected_exclusions(canonical, risk_window_start)
  rows <- lapply(c(1L, 2L), function(arm_id) {
    in_arm <- canonical$cohort_definition_id == arm_id
    data.frame(
      cohort_definition_id = arm_id,
      arm = c("celecoxib", "non_selective_nsaid")[[arm_id]],
      n_prepared = as.integer(sum(in_arm)),
      n_ingested = as.integer(sum(in_arm)),
      n_zero_days_at_risk = as.integer(sum(
        in_arm & masks$zero_days_mask
      )),
      n_excluded_early_bleed = as.integer(sum(
        in_arm & masks$early_bleed_mask
      )),
      n_excluded_short_follow_up = as.integer(sum(
        in_arm & masks$short_fu_mask
      )),
      n_at_risk = as.integer(sum(in_arm & masks$retained_mask)),
      n_events = as.integer(sum(
        in_arm & masks$retained_mask &
          !is.na(canonical$recorded_gi_bleed_date)
      )),
      n_prior_gi_bleed_at_risk = as.integer(sum(
        in_arm & masks$retained_mask & canonical$prior_gi_bleed
      )),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

expected_excluded_rows <- function(canonical, risk_window_start) {
  masks <- expected_exclusions(canonical, risk_window_start)
  excluded <- canonical[!masks$retained_mask, , drop = FALSE]
  excluded$exclusion_reason <- masks$reason[!masks$retained_mask]
  excluded <- excluded[
    order(excluded$person_id, method = "radix"), , drop = FALSE
  ]
  rownames(excluded) <- NULL
  excluded
}

expected_population <- function(canonical, row_by_person, risk_window_start) {
  masks <- expected_exclusions(canonical, risk_window_start)
  retained <- canonical[masks$retained_mask, , drop = FALSE]
  n <- nrow(retained)
  if (n == 0L) {
    return(data.frame(
      rowId = numeric(0),
      treatment = numeric(0),
      cohortStartDate = as.Date(character(0)),
      riskStart = numeric(0),
      riskEnd = numeric(0),
      outcomeCount = integer(0),
      timeAtRisk = numeric(0),
      daysToEvent = numeric(0),
      survivalTime = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  risk_start <- as.numeric(risk_window_start)
  risk_end <- as.numeric(masks$risk_end[masks$retained_mask])
  retained_event <- !is.na(retained$recorded_gi_bleed_date)
  event_day <- date_day_diff(
    retained$recorded_gi_bleed_date, retained$index_date
  )
  data.frame(
    rowId = unname(row_by_person[retained$person_id]),
    treatment = as.numeric(
      ifelse(retained$cohort_definition_id == 1L, 1, 0)
    ),
    cohortStartDate = as.Date(retained$index_date),
    riskStart = rep(risk_start, n),
    riskEnd = risk_end,
    outcomeCount = as.integer(retained_event),
    timeAtRisk = risk_end - risk_start + 1,
    daysToEvent = ifelse(retained_event, event_day, NA_real_),
    survivalTime = ifelse(
      retained_event,
      event_day - risk_start + 1,
      risk_end - risk_start + 1
    ),
    stringsAsFactors = FALSE
  )
}

raw_offsets_for_cohort <- function(derived, source_cohort_id) {
  switch(
    as.character(source_cohort_id),
    "1" = derived$raw_ulcer_offsets,
    "2" = derived$raw_hypertension_offsets,
    "3" = derived$raw_cad_offsets,
    "4" = derived$raw_gi_offsets,
    stop("Unknown baseline source_cohort_id: ", source_cohort_id, call. = FALSE)
  )
}

expected_covariates_planned <- function(
    derived, canonical, expected_map, row_by_person) {
  derived_match <- derived[
    match(canonical$person_id, derived$person_id), , drop = FALSE
  ]
  assert_true(
    !anyNA(derived_match$person_id),
    "Expected canonical subjects must all exist in the fixture derivation."
  )
  age_id <- as.numeric(
    expected_map$covariate_id[expected_map$binding_type == "demographics"]
  )
  age_values <- as.numeric(
    as.integer(format(canonical$index_date, "%Y")) -
      derived_match$year_of_birth
  )
  pieces <- list(data.frame(
    rowId = unname(row_by_person[canonical$person_id]),
    covariateId = rep(age_id, nrow(canonical)),
    covariateValue = age_values,
    stringsAsFactors = FALSE
  ))
  capr_specs <- expected_map[
    expected_map$binding_type == "capr", , drop = FALSE
  ]
  for (index in seq_len(nrow(capr_specs))) {
    source_id <- as.integer(capr_specs$source_cohort_id[[index]])
    offsets <- raw_offsets_for_cohort(derived_match, source_id)
    positive <- vapply(
      offsets,
      function(values) any(
        !is.na(values) & values >= -99999L & values <= -1L
      ),
      logical(1)
    )
    positive_ids <- canonical$person_id[positive]
    if (length(positive_ids) == 0L) next
    pieces[[length(pieces) + 1L]] <- data.frame(
      rowId = unname(row_by_person[positive_ids]),
      covariateId = rep(
        as.numeric(capr_specs$covariate_id[[index]]), length(positive_ids)
      ),
      covariateValue = rep(1, length(positive_ids)),
      stringsAsFactors = FALSE
    )
  }
  result <- do.call(rbind, pieces)
  rownames(result) <- NULL
  result
}

empty_covariate_frame <- function() {
  data.frame(
    rowId = numeric(0),
    covariateId = numeric(0),
    covariateValue = numeric(0),
    stringsAsFactors = FALSE
  )
}

expected_proxy_covariates <- function(
    derived, canonical, row_by_person, proxy_kinds) {
  if (length(proxy_kinds) == 0L) return(empty_covariate_frame())
  person_ids <- canonical$person_id
  index_dates <- stats::setNames(as.Date(canonical$index_date), person_ids)
  derived_match <- derived[
    match(person_ids, derived$person_id), , drop = FALSE
  ]
  assert_true(
    !anyNA(derived_match$person_id),
    "Expected proxy subjects must all exist in the fixture derivation."
  )
  pieces <- list()
  add_piece <- function(data) {
    if (is.null(data) || nrow(data) == 0L) return(invisible(NULL))
    pieces[[length(pieces) + 1L]] <<- data
  }
  covariate_rows <- function(subject_ids, covariate_ids, values) {
    if (length(subject_ids) == 0L) return(empty_covariate_frame())
    data.frame(
      rowId = unname(row_by_person[subject_ids]),
      covariateId = as.numeric(covariate_ids),
      covariateValue = as.numeric(values),
      stringsAsFactors = FALSE
    )
  }
  lookup_index <- function(subject_ids) {
    as.Date(unname(index_dates[subject_ids]))
  }
  if ("gender" %in% proxy_kinds) {
    add_piece(covariate_rows(
      rep(person_ids, each = 1L),
      as.numeric(derived_match$gender_concept_id) * 1000 + 1,
      rep(1, length(person_ids))
    ))
  }
  if ("condition" %in% proxy_kinds) {
    condition_columns <- c(
      "person_id", "condition_concept_id", "condition_start_date"
    )
    rows <- rbind(
      fixture_conditions(derived)[, condition_columns, drop = FALSE],
      fixture_proxy_condition_rows(derived)[, condition_columns, drop = FALSE]
    )
    rownames(rows) <- NULL
    rows <- rows[rows$person_id %in% person_ids, , drop = FALSE]
    rows$event_date <- as.Date(rows$condition_start_date)
    rows$index_date <- lookup_index(rows$person_id)
    rows <- rows[
      rows$condition_concept_id != 0L &
        rows$event_date <= rows$index_date,
      ,
      drop = FALSE
    ]
    rows <- rows[
      !duplicated(rows[c("person_id", "condition_concept_id")]),
      ,
      drop = FALSE
    ]
    add_piece(covariate_rows(
      rows$person_id,
      rows$condition_concept_id * 1000 + 101,
      rep(1, nrow(rows))
    ))
  }
  if ("drug_era" %in% proxy_kinds) {
    rows <- fixture_drug_era_rows(derived)
    rows <- rows[rows$person_id %in% person_ids, , drop = FALSE]
    rows$event_date <- as.Date(rows$drug_era_start_date)
    rows$index_date <- lookup_index(rows$person_id)
    rows <- rows[
      rows$drug_concept_id != 0L & rows$event_date <= rows$index_date,
      ,
      drop = FALSE
    ]
    rows <- rows[
      !duplicated(rows[c("person_id", "drug_concept_id")]),
      ,
      drop = FALSE
    ]
    add_piece(covariate_rows(
      rows$person_id,
      rows$drug_concept_id * 1000 + 401,
      rep(1, nrow(rows))
    ))
  }
  if ("measurement" %in% proxy_kinds) {
    rows <- fixture_measurement_rows(derived)
    rows <- rows[rows$person_id %in% person_ids, , drop = FALSE]
    rows$event_date <- as.Date(rows$measurement_date)
    rows$index_date <- lookup_index(rows$person_id)
    rows <- rows[
      rows$measurement_concept_id != 0L &
        rows$event_date <= rows$index_date,
      ,
      drop = FALSE
    ]
    rows <- rows[
      !duplicated(rows[c("person_id", "measurement_concept_id")]),
      ,
      drop = FALSE
    ]
    add_piece(covariate_rows(
      rows$person_id,
      rows$measurement_concept_id * 1000 + 701,
      rep(1, nrow(rows))
    ))
  }
  if ("observation" %in% proxy_kinds) {
    rows <- fixture_observation_rows(derived)
    rows <- rows[rows$person_id %in% person_ids, , drop = FALSE]
    rows$event_date <- as.Date(rows$observation_date)
    rows$index_date <- lookup_index(rows$person_id)
    rows <- rows[
      rows$observation_concept_id != 0L &
        rows$event_date <= rows$index_date,
      ,
      drop = FALSE
    ]
    rows <- rows[
      !duplicated(rows[c("person_id", "observation_concept_id")]),
      ,
      drop = FALSE
    ]
    add_piece(covariate_rows(
      rows$person_id,
      rows$observation_concept_id * 1000 + 801,
      rep(1, nrow(rows))
    ))
  }
  if ("visit" %in% proxy_kinds) {
    rows <- fixture_visit_rows(derived)
    rows <- rows[rows$person_id %in% person_ids, , drop = FALSE]
    rows$visit_start <- as.Date(rows$visit_start_date)
    rows$visit_end <- as.Date(rows$visit_end_date)
    rows$index_date <- lookup_index(rows$person_id)
    rows <- rows[
      rows$visit_concept_id != 0L &
        rows$visit_start <= rows$index_date &
        rows$visit_end >= rows$index_date - 365L,
      ,
      drop = FALSE
    ]
    if (nrow(rows) > 0L) {
      counts <- table(rows$person_id)
      subject_ids <- names(counts)
      add_piece(covariate_rows(
        subject_ids,
        rep(1000 + 920, length(subject_ids)),
        as.numeric(counts)
      ))
    }
  }
  if (length(pieces) == 0L) return(empty_covariate_frame())
  result <- do.call(rbind, pieces)
  rownames(result) <- NULL
  result
}

expected_dag_covariate_settings <- function(expected_map) {
  capr_specs <- expected_map[
    expected_map$binding_type == "capr", , drop = FALSE
  ]
  list(
    age = FeatureExtraction::createCovariateSettings(useDemographicsAge = TRUE),
    baseline_conditions = FeatureExtraction::createCohortBasedCovariateSettings(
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
  )
}

column_type_ok <- function(observed, expected) {
  if (inherits(expected, "Date")) return(inherits(observed, "Date"))
  if (is.character(expected)) return(is.character(observed))
  if (is.logical(expected)) return(is.logical(observed))
  TRUE
}

column_bad <- function(observed, expected, tolerance = 1e-8) {
  if (is.character(expected) || is.logical(expected)) {
    same <- !is.na(observed) & !is.na(expected) & observed == expected
  } else {
    a <- as.numeric(observed)
    e <- as.numeric(expected)
    same <- !is.na(a) & !is.na(e) &
      abs(a - e) <= tolerance * pmax(1, abs(e))
  }
  !((is.na(observed) & is.na(expected)) | same)
}

column_equal <- function(observed, expected) {
  length(observed) == length(expected) &&
    column_type_ok(observed, expected) &&
    !any(column_bad(observed, expected))
}

format_scalar <- function(value) {
  if (length(value) == 0L || is.na(value)) return("NA")
  if (inherits(value, "Date")) return(format(value, "%Y-%m-%d"))
  as.character(value)
}

column_detail <- function(observed, expected) {
  if (length(observed) != length(expected)) {
    return(sprintf(
      "length mismatch (expected %d, observed %d)",
      length(expected), length(observed)
    ))
  }
  if (!column_type_ok(observed, expected)) {
    return(sprintf(
      "type mismatch (expected %s, observed %s)",
      paste(class(expected), collapse = "/"),
      paste(class(observed), collapse = "/")
    ))
  }
  index <- which(column_bad(observed, expected))[[1L]]
  sprintf("row %d mismatch (expected %s, observed %s)", index,
    format_scalar(expected[index]), format_scalar(observed[index]))
}

assert_table_equal <- function(
    actual, expected, label, key = NULL, ordered = FALSE,
    exact_columns = FALSE, integer_columns = character(0)) {
  fail <- function(...) stop(paste0(label, ": ", ...), call. = FALSE)
  if (!is.data.frame(actual)) fail("expected a data frame.")
  missing_columns <- setdiff(names(expected), names(actual))
  if (length(missing_columns) > 0L) {
    fail("missing column(s) ", paste(missing_columns, collapse = ", "), ".")
  }
  if (exact_columns && !setequal(names(actual), names(expected))) {
    fail("columns must be exactly ", paste(names(expected), collapse = ", "), ".")
  }
  aligned <- actual
  if (!is.null(key)) {
    key_values <- if (length(key) == 1L) {
      function(data) data[[key]]
    } else {
      function(data) do.call(
        paste,
        c(
          lapply(key, function(column) as.character(data[[column]])),
          sep = "|"
        )
      )
    }
    actual_key <- key_values(actual)
    expected_key <- key_values(expected)
    if (anyNA(actual_key) || anyNA(expected_key)) {
      fail("key ", paste(key, collapse = ", "), " must be nonmissing.")
    }
    duplicate <- anyDuplicated(actual_key)
    if (duplicate > 0L) {
      fail("duplicate key ", format_scalar(actual_key[[duplicate]]), ".")
    }
    if (ordered) {
      if (length(actual_key) != length(expected_key)) {
        fail("expected ", length(expected_key), " rows, observed ",
          length(actual_key), ".")
      }
      if (any(actual_key != expected_key)) {
        index <- which(actual_key != expected_key)[[1L]]
        fail("key order mismatch at row ", index, " (expected ",
          format_scalar(expected_key[index]), ", observed ",
          format_scalar(actual_key[index]), ").")
      }
    } else {
      matches <- match(expected_key, actual_key)
      if (anyNA(matches)) {
        absent <- which(is.na(matches))[[1L]]
        fail("missing expected key ", format_scalar(expected_key[absent]), ".")
      }
      if (length(actual_key) != length(expected_key)) {
        extra <- setdiff(actual_key, expected_key)
        fail("unexpected extra key ", format_scalar(extra[[1L]]), ".")
      }
      aligned <- actual[matches, , drop = FALSE]
    }
  } else if (nrow(actual) != nrow(expected)) {
    fail("expected ", nrow(expected), " rows, observed ", nrow(actual), ".")
  }
  for (column in names(expected)) {
    if (column_equal(aligned[[column]], expected[[column]])) next
    key_detail <- ""
    if (!is.null(key) &&
        length(aligned[[column]]) == length(expected[[column]]) &&
        column_type_ok(aligned[[column]], expected[[column]])) {
      index <- which(column_bad(aligned[[column]], expected[[column]]))[[1L]]
      keys <- vapply(key, function(name) paste0(
        name, "=", format_scalar(aligned[[name]][index])
      ), character(1))
      key_detail <- paste0("for ", paste(keys, collapse = ", "), " ")
    }
    fail(column, " ", key_detail,
      column_detail(aligned[[column]], expected[[column]]), ".")
  }
  for (column in integer_columns) {
    if (!is.integer(aligned[[column]])) fail(column, " must have integer type.")
  }
  invisible(aligned)
}

assert_scalar_integer <- function(value, expected, label) {
  assert_true(
    is.integer(value) && length(value) == 1L && !is.na(value) &&
      identical(value, as.integer(expected)),
    paste0(label, ": expected integer scalar ", as.integer(expected), ".")
  )
  invisible(TRUE)
}

assert_dag_covariate_settings <- function(actual, expected_map, label) {
  expected <- expected_dag_covariate_settings(expected_map)
  assert_true(
    identical(actual, expected),
    paste0(
      label,
      ": dag_covariate_settings must match Stage 2 baseline settings."
    )
  )
  invisible(TRUE)
}

query_table_metadata <- function(connection) {
  rows <- DBI::dbGetQuery(connection, "
    SELECT lower(table_schema) AS schema_name,
           lower(table_name) AS table_name,
           upper(table_type) AS table_type
    FROM information_schema.tables
    WHERE lower(table_schema) IN ('main', 'dag_study_cdm', 'results')
    ORDER BY schema_name, table_name
  ")
  names(rows) <- c("schema_name", "table_name", "table_type")
  rows
}

assert_staged_database <- function(connection_details, canonical, label) {
  connection <- DatabaseConnector::connect(connectionDetails = connection_details)
  on.exit(
    {
      if (!is.null(connection)) {
        try(DatabaseConnector::disconnect(connection = connection), silent = TRUE)
      }
    },
    add = TRUE
  )
  table_info <- query_table_metadata(connection)
  main_names <- sort(unique(
    table_info$table_name[table_info$schema_name == "main"]
  ))
  dag_info <- table_info[table_info$schema_name == "dag_study_cdm", , drop = FALSE]
  assert_true(
    nrow(dag_info) > 0L,
    paste0(label, ": staging must create schema dag_study_cdm.")
  )
  expected_views <- sort(unique(c(
    "person", intersect(omop_cdm_allowlist, main_names)
  )))
  expected_dag_tables <- sort(c("observation_period", expected_views))
  assert_true(
    identical(sort(dag_info$table_name), expected_dag_tables),
    paste0(
      label,
      ": dag_study_cdm must contain observation_period and views for ",
      "existing allowlisted CDM tables only; observed ",
      paste(dag_info$table_name, collapse = ", "), "."
    )
  )
  observation_info <- dag_info[
    dag_info$table_name == "observation_period", , drop = FALSE
  ]
  assert_true(
    nrow(observation_info) == 1L &&
      identical(toupper(observation_info$table_type[[1L]]), "BASE TABLE"),
    paste0(
      label,
      ": dag_study_cdm.observation_period must be a base table."
    )
  )
  for (view_name in expected_views) {
    view_info <- dag_info[dag_info$table_name == view_name, , drop = FALSE]
    assert_true(
      nrow(view_info) == 1L &&
        identical(toupper(view_info$table_type[[1L]]), "VIEW"),
      paste0(
        label, ": dag_study_cdm.", view_name, " must be a view."
      )
    )
    main_count <- as.numeric(DBI::dbGetQuery(
      connection,
      sprintf("SELECT COUNT(*) AS n FROM main.%s", view_name)
    )[[1L]])
    dag_count <- as.numeric(DBI::dbGetQuery(
      connection,
      sprintf("SELECT COUNT(*) AS n FROM dag_study_cdm.%s", view_name)
    )[[1L]])
    assert_true(
      identical(main_count, dag_count),
      paste0(
        label, ": dag_study_cdm.", view_name,
        " view row count must match main.", view_name, "."
      )
    )
  }
  assert_true(
    !("not_a_cdm_table" %in% dag_info$table_name),
    paste0(
      label,
      ": unallowlisted main.not_a_cdm_table must not be exposed in dag_study_cdm."
    )
  )

  observation_rows <- DBI::dbGetQuery(connection, "
    SELECT CAST(person_id AS VARCHAR) AS person_id,
           observation_period_start_date,
           observation_period_end_date
    FROM dag_study_cdm.observation_period
    ORDER BY CAST(person_id AS VARCHAR)
  ")
  names(observation_rows) <- c(
    "person_id", "observation_period_start_date",
    "observation_period_end_date"
  )
  observed_periods <- data.frame(
    person_id = as.character(observation_rows$person_id),
    start = as.Date(observation_rows$observation_period_start_date),
    end = as.Date(observation_rows$observation_period_end_date),
    stringsAsFactors = FALSE
  )
  expected_periods <- data.frame(
    person_id = canonical$person_id,
    start = canonical$spell_start_date,
    end = canonical$observation_end_date,
    stringsAsFactors = FALSE
  )
  assert_table_equal(
    observed_periods, expected_periods,
    paste0(label, " dag_study_cdm.observation_period"),
    key = "person_id", ordered = TRUE, exact_columns = TRUE
  )

  outcome_info <- table_info[
    table_info$schema_name == "results" &
      table_info$table_name == "dag_gi_bleed_outcome",
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(outcome_info) == 1L &&
      identical(toupper(outcome_info$table_type[[1L]]), "BASE TABLE"),
    paste0(
      label,
      ": results.dag_gi_bleed_outcome must be a base table."
    )
  )
  outcome_rows <- DBI::dbGetQuery(connection, "
    SELECT CAST(subject_id AS VARCHAR) AS subject_id,
           cohort_definition_id, cohort_start_date, cohort_end_date
    FROM results.dag_gi_bleed_outcome
    ORDER BY CAST(subject_id AS VARCHAR)
  ")
  names(outcome_rows) <- c(
    "subject_id", "cohort_definition_id", "cohort_start_date",
    "cohort_end_date"
  )
  observed_outcomes <- data.frame(
    cohort_definition_id = as.integer(outcome_rows$cohort_definition_id),
    subject_id = as.character(outcome_rows$subject_id),
    cohort_start_date = as.Date(outcome_rows$cohort_start_date),
    cohort_end_date = as.Date(outcome_rows$cohort_end_date),
    stringsAsFactors = FALSE
  )
  events <- canonical[!is.na(canonical$recorded_gi_bleed_date), , drop = FALSE]
  expected_outcomes <- data.frame(
    cohort_definition_id = rep(3L, nrow(events)),
    subject_id = as.character(events$person_id),
    cohort_start_date = as.Date(events$recorded_gi_bleed_date),
    cohort_end_date = as.Date(events$recorded_gi_bleed_date),
    stringsAsFactors = FALSE
  )
  assert_table_equal(
    observed_outcomes, expected_outcomes,
    paste0(label, " results.dag_gi_bleed_outcome"),
    key = "subject_id", ordered = TRUE, exact_columns = TRUE
  )

  disconnected_connection <- connection
  DatabaseConnector::disconnect(connection = disconnected_connection)
  connection <- NULL
  still_valid <- tryCatch(
    isTRUE(DBI::dbIsValid(disconnected_connection)),
    error = function(error) FALSE
  )
  closed_query_failed <- tryCatch(
    {
      DBI::dbGetQuery(disconnected_connection, "SELECT 1")
      FALSE
    },
    error = function(error) TRUE
  )
  assert_true(
    !still_valid && closed_query_failed,
    paste0(
      label,
      ": short-lived callback connection handle must be invalid and ",
      "closed before returning."
    )
  )
  list(connection_closed = TRUE)
}

make_study_callback <- function(
    expected_map, capture, label, source_db_path,
    expected_follow_up_mode, expected_risk_window_start,
    proxy_kinds = character(0)) {
  force(expected_map)
  force(label)
  force(source_db_path)
  force(expected_follow_up_mode)
  force(expected_risk_window_start)
  force(proxy_kinds)
  expected_cohort_table <- mode_tables(expected_follow_up_mode)$cohort_name
  function(study) {
    assert_true(
      is.list(study) && length(study) == length(study_contract_fields) &&
        !anyDuplicated(names(study)) &&
        setequal(names(study), study_contract_fields),
      paste0(
        label,
        ": callback study payload must contain the exact 18 planned fields."
      )
    )
    cmd <- study$cohort_method_data
    assert_true(
      inherits(cmd, "CohortMethodData") &&
        isTRUE(Andromeda::isValidAndromeda(cmd)),
      paste0(
        label,
        ": CohortMethodData must be a live Andromeda handle while callback runs."
      )
    )
    data_fields <- c(
      "population", "covariate_map", "arm_summary", "zero_days_at_risk",
      "excluded_before_risk_start", "canonical"
    )
    assert_true(
      all(vapply(study[data_fields], is.data.frame, logical(1))) &&
        is.list(study$dag_covariate_settings) &&
        inherits(study$connection_details, "ConnectionDetails"),
      paste0(
        label,
        ": callback values must have the planned data-frame/list/connection types."
      )
    )
    assert_true(
      identical(study$covariate_map, expected_map),
      paste0(
        label,
        ": callback covariate_map must equal the Stage 2 resolved map."
      )
    )
    assert_dag_covariate_settings(
      study$dag_covariate_settings, expected_map, label
    )
    assert_true(
      !("personId" %in% names(study$population)) &&
        !is.null(attr(study$population, "metaData")),
      paste0(
        label,
        ": population must retain metadata and omit personId."
      )
    )
    assert_true(
      identical(study$follow_up_mode, expected_follow_up_mode),
      paste0(
        label, ": study$follow_up_mode must be '", expected_follow_up_mode, "'."
      )
    )
    assert_scalar_integer(
      study$risk_window_start, as.integer(expected_risk_window_start), label
    )
    assert_true(
      identical(study$cohort_table, expected_cohort_table) &&
        identical(study$cdm_schema, "dag_study_cdm") &&
        identical(study$results_schema, "results") &&
        identical(study$outcome_table, "dag_gi_bleed_outcome"),
      paste0(
        label,
        ": study metadata must name the planned cohort/CDM/result tables."
      )
    )
    assert_scalar_integer(study$target_id, 1L, paste0(label, " target_id"))
    assert_scalar_integer(
      study$comparator_id, 2L, paste0(label, " comparator_id")
    )
    assert_scalar_integer(study$outcome_id, 3L, paste0(label, " outcome_id"))

    connection_details <- study$connection_details
    working_path <- connection_details$server()
    assert_true(
      is.character(working_path) && length(working_path) == 1L &&
        !is.na(working_path) && file.exists(working_path),
      paste0(
        label,
        ": connection_details must target an existing private DuckDB copy."
      )
    )
    if (!is.null(source_db_path)) {
      assert_true(
        normalizePath(working_path, mustWork = TRUE) !=
          normalizePath(source_db_path, mustWork = TRUE),
        paste0(
          label,
          ": private DuckDB copy must not be the source database."
        )
      )
    }
    if (.Platform$OS.type == "unix") {
      private_permissions <- as.integer(
        file.info(dirname(working_path))$mode
      )
      assert_true(
        identical(private_permissions, 448L),
        paste0(
          label,
          ": private scratch directory must have 0700 permission bits."
        )
      )
    }
    assert_true(
      identical(getOption("errorReportFileLocation"), dirname(working_path)),
      paste0(
        label,
        ": callback errorReportFileLocation must target the private directory."
      )
    )

    record_study_resources(capture, study, label)
    inspect <- assert_staged_database(
      connection_details, study$canonical, label
    )
    capture$connection_closed <- inspect$connection_closed

    collect_table <- function(name) {
      table <- cmd[[name]]
      if (is.null(table)) data.frame() else
        as.data.frame(dplyr::collect(table))
    }
    list(
      cohorts = collect_table("cohorts"),
      outcomes = collect_table("outcomes"),
      covariates = collect_table("covariates"),
      covariate_ref = collect_table("covariateRef"),
      analysis_ref = collect_table("analysisRef"),
      population = study$population,
      covariate_map = study$covariate_map,
      dag_covariate_settings = study$dag_covariate_settings,
      arm_summary = study$arm_summary,
      zero_days_at_risk = study$zero_days_at_risk,
      excluded_before_risk_start = study$excluded_before_risk_start,
      canonical = study$canonical,
      metadata = list(
        follow_up_mode = study$follow_up_mode,
        risk_window_start = study$risk_window_start,
        cohort_table = study$cohort_table,
        cdm_schema = study$cdm_schema,
        results_schema = study$results_schema,
        outcome_table = study$outcome_table,
        target_id = study$target_id,
        comparator_id = study$comparator_id,
        outcome_id = study$outcome_id
      )
    )
  }
}

assert_study_result <- function(
    actual, expected_map, derived, follow_up_mode, risk_window_start, label,
    proxy_kinds = character(0)) {
  derived_match <- derived[
    match(actual$canonical$person_id, derived$person_id), , drop = FALSE
  ]
  assert_true(
    !anyNA(derived_match$person_id),
    paste0(label, ": canonical subjects must match fixture derivation.")
  )
  assert_table_equal(
    actual$canonical, expected_canonical(derived),
    paste0(label, " canonical"), key = "person_id", ordered = TRUE,
    exact_columns = TRUE, integer_columns = c("cohort_definition_id")
  )
  assert_true(
    identical(actual$metadata$follow_up_mode, follow_up_mode) &&
      identical(as.integer(actual$metadata$risk_window_start),
        as.integer(risk_window_start)) &&
      identical(actual$metadata$cohort_table,
        mode_tables(follow_up_mode)$cohort_name),
    paste0(label, ": callback metadata snapshot must match requested mode.")
  )
  assert_true(
    is.data.frame(actual$covariate_ref) && is.data.frame(actual$analysis_ref),
    paste0(label, ": CohortMethodData must expose covariateRef/analysisRef.")
  )

  cohorts <- as.data.frame(actual$cohorts)
  assert_table_equal(
    cohorts,
    data.frame(
      personId = actual$canonical$person_id,
      treatment = as.numeric(
        ifelse(actual$canonical$cohort_definition_id == 1L, 1, 0)
      ),
      cohortStartDate = actual$canonical$index_date,
      daysFromObsStart = date_day_diff(
        actual$canonical$index_date, actual$canonical$spell_start_date
      ),
      daysToObsEnd = date_day_diff(
        actual$canonical$observation_end_date, actual$canonical$index_date
      ),
      daysToCohortEnd = date_day_diff(
        actual$canonical$available_follow_up_end_date,
        actual$canonical$index_date
      ),
      stringsAsFactors = FALSE
    ),
    paste0(label, " cohorts"), key = "personId"
  )
  assert_true(
    !anyNA(cohorts$rowId) && !anyDuplicated(cohorts$rowId) &&
      all(cohorts$rowId == floor(cohorts$rowId)),
    paste0(label, ": cohorts rowId must be unique whole numbers.")
  )
  row_by_person <- stats::setNames(cohorts$rowId, cohorts$personId)

  events <- actual$canonical[
    !is.na(actual$canonical$recorded_gi_bleed_date), , drop = FALSE
  ]
  expected_outcomes <- if (nrow(events) == 0L) {
    data.frame(
      rowId = numeric(0),
      outcomeId = numeric(0),
      daysToEvent = numeric(0),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      rowId = unname(row_by_person[events$person_id]),
      outcomeId = rep(3, nrow(events)),
      daysToEvent = date_day_diff(
        events$recorded_gi_bleed_date, events$index_date
      ),
      stringsAsFactors = FALSE
    )
  }
  assert_table_equal(
    actual$outcomes, expected_outcomes,
    paste0(label, " outcomes"), key = "rowId", exact_columns = TRUE
  )

  expected_covariates <- expected_covariates_planned(
    derived, actual$canonical, expected_map, row_by_person
  )
  if (length(proxy_kinds) > 0L) {
    expected_covariates <- rbind(
      expected_covariates,
      expected_proxy_covariates(
        derived, actual$canonical, row_by_person, proxy_kinds
      )
    )
    rownames(expected_covariates) <- NULL
  }
  assert_table_equal(
    actual$covariates, expected_covariates,
    paste0(label, " covariates"), key = c("rowId", "covariateId")
  )
  if (length(proxy_kinds) > 0L) {
    planned_ids <- as.numeric(expected_map$covariate_id)
    proxy_expected <- expected_proxy_covariates(
      derived, actual$canonical, row_by_person, proxy_kinds
    )
    assert_true(
      all(abs(as.numeric(actual$covariates$covariateId)) <= 1e15) &&
        all(planned_ids %in% as.numeric(actual$covariates$covariateId)) &&
        all(proxy_expected$covariateId %in% as.numeric(
          actual$covariates$covariateId
        )),
      paste0(
        label,
        ": proxy extraction must include all DAG and planned proxy covariates."
      )
    )
  }

  masks <- expected_exclusions(actual$canonical, risk_window_start)
  population <- as.data.frame(actual$population)
  assert_true(
    !("personId" %in% names(population)) &&
      !is.null(attr(actual$population, "metaData")),
    paste0(label, ": population must retain metadata and omit personId.")
  )
  assert_table_equal(
    population,
    expected_population(actual$canonical, row_by_person, risk_window_start),
    paste0(label, " population"), key = "rowId"
  )
  arm_summary <- actual$arm_summary
  assert_table_equal(
    arm_summary,
    expected_arm_summary(actual$canonical, risk_window_start),
    paste0(label, " arm_summary"), key = "cohort_definition_id",
    ordered = TRUE, exact_columns = TRUE,
    integer_columns = c(
      "cohort_definition_id", "n_prepared", "n_ingested",
      "n_zero_days_at_risk", "n_excluded_early_bleed",
      "n_excluded_short_follow_up", "n_at_risk", "n_events",
      "n_prior_gi_bleed_at_risk"
    )
  )
  for (index in seq_len(nrow(arm_summary))) {
    row <- arm_summary[index, , drop = FALSE]
    assert_true(
      row$n_ingested == row$n_at_risk + row$n_zero_days_at_risk +
        row$n_excluded_early_bleed + row$n_excluded_short_follow_up,
      paste0(
        label,
        ": arm_summary mutually exclusive exclusion accounting must sum ",
        "to n_ingested for arm ", row$cohort_definition_id, "."
      )
    )
  }
  zero_days <- actual$canonical[masks$zero_days_mask, , drop = FALSE]
  rownames(zero_days) <- NULL
  assert_table_equal(
    actual$zero_days_at_risk, zero_days,
    paste0(label, " zero_days_at_risk"), key = "person_id",
    ordered = TRUE, exact_columns = TRUE,
    integer_columns = c("cohort_definition_id")
  )
  assert_table_equal(
    actual$excluded_before_risk_start,
    expected_excluded_rows(actual$canonical, risk_window_start),
    paste0(label, " excluded_before_risk_start"), key = "person_id",
    ordered = TRUE, exact_columns = TRUE,
    integer_columns = c("cohort_definition_id")
  )
  invisible(TRUE)
}

assert_numeric_equal <- function(observed, expected, label) {
  assert_true(
    length(observed) == 1L && length(expected) == 1L &&
      isTRUE(all.equal(
        as.numeric(observed), as.numeric(expected),
        tolerance = 1e-8, check.attributes = FALSE
      )),
    paste0(
      label, ": expected numeric value ", expected, ", observed ",
      paste(observed, collapse = ", "), "."
    )
  )
  invisible(TRUE)
}

assert_day46_semantics <- function(actual, follow_up_mode, label) {
  population <- actual$population
  excluded <- actual$excluded_before_risk_start
  cohorts <- actual$cohorts
  row_by_person <- stats::setNames(
    cohorts$rowId, as.character(cohorts$personId)
  )
  excluded_reason <- stats::setNames(
    excluded$exclusion_reason, excluded$person_id
  )
  assert_true(
    all(c(
      "102", "107", "110", "115", "121", "124", "125",
      "9007199254740995"
    ) %in% excluded$person_id),
    paste0(label, ": days 1..45 bleeders must be excluded at day 46.")
  )
  for (subject in c(
      "102", "107", "110", "115", "121", "124", "125",
      "9007199254740995")) {
    assert_true(
      identical(unname(excluded_reason[subject]), "bleed_before_risk_start"),
      paste0(
        label, ": subject ", subject,
        " must have exclusion_reason bleed_before_risk_start."
      )
    )
  }
  for (subject in c("108", "109")) {
    assert_true(
      identical(unname(excluded_reason[subject]), "zero_days_at_risk"),
      paste0(
        label, ": subject ", subject,
        " must have exclusion_reason zero_days_at_risk."
      )
    )
  }
  short_subjects <- if (identical(follow_up_mode, "on_treatment")) {
    c("117", "122", "126")
  } else {
    "126"
  }
  for (subject in short_subjects) {
    assert_true(
      identical(
        unname(excluded_reason[subject]),
        "follow_up_ended_before_risk_start"
      ),
      paste0(
        label, ": subject ", subject,
        " must have exclusion_reason follow_up_ended_before_risk_start."
      )
    )
  }
  excluded_125 <- excluded[excluded$person_id == "125", , drop = FALSE]
  assert_true(
    nrow(excluded_125) == 1L &&
      date_day_diff(
        excluded_125$available_follow_up_end_date,
        excluded_125$index_date
      ) == 200,
    paste0(
      label,
      ": subject 125 must be a day-45 early bleed with riskEnd 200."
    )
  )
  if (identical(follow_up_mode, "on_treatment")) {
    excluded_124 <- excluded[excluded$person_id == "124", , drop = FALSE]
    assert_true(
      nrow(excluded_124) == 1L &&
        date_day_diff(
          excluded_124$available_follow_up_end_date,
          excluded_124$index_date
        ) == 400,
      paste0(
        label,
        ": subject 124 must be a day-20 early bleed with riskEnd 400."
      )
    )
  }

  pop_for <- function(subject) {
    row_id <- unname(row_by_person[subject])
    match_index <- match(as.character(row_id), as.character(population$rowId))
    assert_true(
      !is.na(match_index),
      paste0(label, ": subject ", subject, " must be retained in population.")
    )
    population[match_index, , drop = FALSE]
  }
  assert_population_row <- function(
      subject, expected_outcome, expected_days_to_event,
      expected_risk_end, expected_time_at_risk, expected_survival_time) {
    pop <- pop_for(subject)
    assert_true(
      as.integer(pop$outcomeCount[[1L]]) == as.integer(expected_outcome),
      paste0(
        label, ": subject ", subject, " outcomeCount must be ",
        expected_outcome, "."
      )
    )
    if (is.na(expected_days_to_event)) {
      assert_true(
        is.na(pop$daysToEvent[[1L]]),
        paste0(label, ": subject ", subject, " daysToEvent must be NA.")
      )
    } else {
      assert_numeric_equal(
        pop$daysToEvent[[1L]], expected_days_to_event,
        paste0(label, " subject ", subject, " daysToEvent")
      )
    }
    assert_numeric_equal(
      pop$riskStart[[1L]], 46,
      paste0(label, " subject ", subject, " riskStart")
    )
    assert_numeric_equal(
      pop$riskEnd[[1L]], expected_risk_end,
      paste0(label, " subject ", subject, " riskEnd")
    )
    assert_numeric_equal(
      pop$timeAtRisk[[1L]], expected_time_at_risk,
      paste0(label, " subject ", subject, " timeAtRisk")
    )
    assert_numeric_equal(
      pop$survivalTime[[1L]], expected_survival_time,
      paste0(label, " subject ", subject, " survivalTime")
    )
  }

  for (subject in c("101", "105", "113", "120")) {
    pop_for(subject)
    canonical_row <- actual$canonical[
      actual$canonical$person_id == subject, , drop = FALSE
    ]
    assert_true(
      nrow(canonical_row) == 1L && isTRUE(canonical_row$prior_gi_bleed),
      paste0(
        label, ": subject ", subject,
        " must have prior_gi_bleed TRUE and be retained."
      )
    )
  }
  assert_true(
    isTRUE(actual$canonical$prior_gi_bleed[
      actual$canonical$person_id == "110"
    ]) &&
      identical(unname(excluded_reason["110"]), "bleed_before_risk_start"),
    paste0(
      label,
      ": prior-bleed subject 110 with an early bleed must still be excluded."
    )
  )

  if (identical(follow_up_mode, "on_treatment")) {
    assert_population_row("114", 1L, 46, 500, 455, 1)
    assert_population_row("118", 0L, NA, 46, 1, 1)
    assert_population_row("123", 0L, NA, 46, 1, 1)
    assert_population_row("119", 1L, 480, 500, 455, 435)
    assert_population_row("104", 1L, 366, 500, 455, 321)
    assert_population_row("106", 0L, NA, 50, 5, 5)
    assert_population_row("113", 1L, 250, 400, 355, 205)
  } else {
    assert_population_row("114", 1L, 46, 365, 320, 1)
    assert_population_row("123", 0L, NA, 46, 1, 1)
    assert_population_row("119", 0L, NA, 365, 320, 320)
    assert_population_row("104", 0L, NA, 365, 320, 320)
    assert_population_row("112", 1L, 250, 365, 320, 205)
  }
  invisible(TRUE)
}

assert_source_unchanged <- function(
    db_path, hash_before, snapshot_before, label) {
  assert_true(
    identical(source_md5(db_path), hash_before) &&
      identical(read_source_snapshot(db_path), snapshot_before) &&
      !file.exists(paste0(db_path, ".wal")),
    paste0(
      label,
      ": source bytes, tables and no-WAL state must remain unchanged."
    )
  )
  assert_true(
    !("dag_study_cdm" %in% snapshot_before$schemas) &&
      !any(grepl(
        "^dag_study_cdm\\.|^results\\.dag_gi_bleed_outcome$",
        snapshot_before$tables
      )),
    paste0(label, ": source must not contain staged schema or endpoint table.")
  )
  invisible(TRUE)
}

record_study_resources <- function(capture, study, label) {
  cmd <- study$cohort_method_data
  capture$cohort_method_data <- cmd
  backing_path <- tryCatch(
    cmd@driver@dbdir, error = function(error) NA_character_
  )
  assert_true(
    is.character(backing_path) && length(backing_path) == 1L &&
      !is.na(backing_path) && nzchar(backing_path) &&
      file.exists(backing_path),
    paste0(
      label,
      ": callback must expose an existing Andromeda backing file path for ",
      "cleanup verification."
    )
  )
  capture$backing_path <- backing_path
  capture$backing_path_existed <- TRUE
  working_path <- study$connection_details$server()
  capture$working_path <- working_path
  capture$working_dir <- dirname(working_path)
  invisible(TRUE)
}

assert_callback_closed <- function(capture, label) {
  assert_true(
    !is.null(capture$cohort_method_data) &&
      isFALSE(Andromeda::isValidAndromeda(capture$cohort_method_data)),
    paste0(label, ": live CohortMethodData must be closed after callback.")
  )
  assert_true(
    is.character(capture$backing_path) &&
      length(capture$backing_path) == 1L &&
      !is.na(capture$backing_path) &&
      nzchar(capture$backing_path),
    paste0(
      label,
      ": Andromeda backing file path must be captured for cleanup check."
    )
  )
  assert_true(
    !file.exists(capture$backing_path),
    paste0(label, ": Andromeda backing file must be removed.")
  )
  if (!is.null(capture$backing_path_existed)) {
    assert_true(
      isTRUE(capture$backing_path_existed),
      paste0(
        label,
        ": Andromeda backing file must have existed while callback held it."
      )
    )
  }
  if (
    is.character(capture$working_path) &&
      length(capture$working_path) == 1L &&
      !is.na(capture$working_path)
  ) {
    working_path <- capture$working_path
    working_dir <- capture$working_dir
    assert_true(
      !file.exists(working_path) &&
        !file.exists(paste0(working_path, ".wal")) &&
        !dir.exists(working_dir),
      paste0(
        label,
        ": private DuckDB copy, WAL and scratch directory must be removed."
      )
    )
  }
  if (!is.null(capture$connection_closed)) {
    assert_true(
      isTRUE(capture$connection_closed),
      paste0(label, ": callback short-lived DB connection must be closed.")
    )
  }
  invisible(TRUE)
}

invalid_corruption_cases <- function(mode) {
  spec <- mode_tables(mode)
  fu <- spec$follow_up
  fu_name <- spec$follow_up_name
  co <- spec$cohort
  co_name <- spec$cohort_name
  select_columns <- c(
    "person_id", "cohort_definition_id", "arm",
    "CAST(index_date AS VARCHAR) AS index_date", "age_years",
    "gender_concept_id", "observation_end_date", "recorded_death_date",
    if (spec$has_first_era_end_date) "first_era_end_date",
    "available_follow_up_end_date", "recorded_gi_bleed_date",
    "follow_up_status", "prior_peptic_ulcer", "prior_gi_bleed",
    "prior_hypertension", "prior_cad"
  )
  wrong_type_statements <- c(
    paste("ALTER TABLE", fu, "RENAME TO", paste0(fu_name, "_old")),
    paste0(
      "CREATE TABLE ", fu, " AS SELECT ",
      paste(select_columns, collapse = ", "),
      " FROM results.", fu_name, "_old"
    ),
    paste0("DROP TABLE results.", fu_name, "_old")
  )
  cases <- list(
    list(
      name = "missing-follow-up-table",
      statements = paste("DROP TABLE", fu),
      pattern = "missing|do not exist|nsaid_follow_up|nsaid_on_treatment",
      mentions = c(fu_name)
    ),
    list(
      name = "missing-observation-period-table",
      statements = "DROP TABLE main.observation_period",
      pattern = paste(
        "observation_period|missing|do not exist|phenotype|generate|ulcer"
      ),
      mentions = character(0)
    ),
    list(
      name = "missing-observation-period-column",
      statements = paste(
        "ALTER TABLE main.observation_period",
        "DROP COLUMN observation_period_end_date"
      ),
      pattern = paste(
        "observation_period_end_date|observation_period|missing|column|",
        "phenotype|generate|ulcer"
      ),
      mentions = character(0)
    ),
    list(
      name = "missing-follow-up-column",
      statements = paste(
        "ALTER TABLE", fu, "DROP COLUMN recorded_gi_bleed_date"
      ),
      pattern = "recorded_gi_bleed_date|missing|column",
      mentions = c("recorded_gi_bleed_date")
    ),
    list(
      name = "missing-prepared-cohort-column",
      statements = paste(
        "ALTER TABLE", co, "DROP COLUMN cohort_end_date"
      ),
      pattern = "cohort_end_date|missing|column",
      mentions = c(paste0("results.", co_name), "cohort_end_date"),
      forbid_pattern = "itt_365|generate_simulated_cohorts"
    ),
    list(
      name = "missing-prepared-cohort-row",
      statements = paste(
        "DELETE FROM", co, "WHERE subject_id = 101"
      ),
      pattern = "parity|missing|mismatch|disagree|prepared|cohort",
      mentions = c("101"),
      forbid_pattern = "itt_365|generate_simulated_cohorts"
    ),
    list(
      name = "wrong-follow-up-date-type",
      statements = wrong_type_statements,
      pattern = "index_date|DATE|schema|type",
      mentions = c("index_date")
    ),
    list(
      name = "null-canonical-index-date",
      statements = paste(
        "UPDATE", fu, "SET index_date = NULL WHERE person_id = 101"
      ),
      pattern = "index_date|missing|NULL|invalid|date",
      mentions = c("101")
    ),
    list(
      name = "nonfinite-canonical-date",
      statements = paste(
        "UPDATE", fu, "SET observation_end_date = DATE 'infinity'",
        "WHERE person_id = 101"
      ),
      pattern = "observation_end_date|finite|invalid|date",
      mentions = c("101")
    ),
    list(
      name = "reversed-observation-dates",
      statements = paste(
        "UPDATE main.observation_period SET observation_period_end_date =",
        "observation_period_start_date - 1 WHERE person_id = 101"
      ),
      pattern = "observation_period|date|revers|order|valid|before",
      mentions = c("observation_period")
    ),
    list(
      name = "missing-canonical-row",
      statements = paste("DELETE FROM", fu, "WHERE person_id = 101"),
      pattern = "parity|missing|mismatch|disagree|canonical|follow|prepared",
      mentions = c("101"),
      forbid_pattern = "itt_365|generate_simulated_cohorts"
    ),
    list(
      name = "duplicate-canonical-row",
      statements = paste(
        "INSERT INTO", fu, "SELECT * FROM", fu, "WHERE person_id = 101"
      ),
      pattern = "duplicate|one row per person|person",
      mentions = c(fu_name)
    ),
    list(
      name = "wrong-prepared-arm",
      statements = paste(
        "UPDATE", co, "SET cohort_definition_id = 2 WHERE subject_id = 101"
      ),
      pattern = "arm|cohort_definition_id|mismatch|disagree|parity|prepared",
      mentions = c("101"),
      forbid_pattern = "itt_365|generate_simulated_cohorts"
    ),
    list(
      name = "wrong-prepared-end-date",
      statements = paste(
        "UPDATE", co, "SET cohort_end_date = cohort_end_date + 1",
        "WHERE subject_id = 103"
      ),
      pattern = "end|date|mismatch|disagree|parity|prepared",
      mentions = c("103"),
      forbid_pattern = "itt_365|generate_simulated_cohorts"
    ),
    list(
      name = "event-on-index-day",
      statements = paste(
        "UPDATE", fu, "SET recorded_gi_bleed_date = index_date,",
        "follow_up_status = 'recorded_gi_bleed' WHERE person_id = 101"
      ),
      pattern = "bleed|window|days|follow-up|index",
      mentions = c(fu_name)
    ),
    list(
      name = "event-after-window",
      statements = paste(
        "UPDATE", fu,
        "SET recorded_gi_bleed_date = available_follow_up_end_date + 1,",
        "follow_up_status = 'recorded_gi_bleed' WHERE person_id = 103"
      ),
      pattern = "bleed|window|days|follow-up",
      mentions = c(fu_name)
    ),
    list(
      name = "gap-not-bridged",
      statements = c(
        "DELETE FROM main.observation_period WHERE person_id = 111",
        paste(
          "INSERT INTO main.observation_period SELECT 9001, person_id,",
          "index_date - 500, index_date + 200",
          "FROM results.nsaid_follow_up WHERE person_id = 111"
        ),
        paste(
          "INSERT INTO main.observation_period SELECT 9002, person_id,",
          "index_date + 202, index_date + 400",
          "FROM results.nsaid_follow_up WHERE person_id = 111"
        )
      ),
      pattern = "spell|observation_period|gap|covering|end|multiple",
      mentions = c("111")
    ),
    list(
      name = "observation-end-outside-spell",
      statements = c(
        "DELETE FROM main.observation_period WHERE person_id = 112",
        paste(
          "INSERT INTO main.observation_period SELECT 9003, person_id,",
          "index_date - 420, index_date + 100",
          "FROM results.nsaid_follow_up WHERE person_id = 112"
        ),
        paste(
          "INSERT INTO main.observation_period SELECT 9004, person_id,",
          "index_date + 101, index_date + 300",
          "FROM results.nsaid_follow_up WHERE person_id = 112"
        )
      ),
      pattern = "spell|observation_period|end|covering",
      mentions = c("112")
    ),
    list(
      name = "staged-schema-collision",
      statements = "CREATE SCHEMA DAG_STUDY_CDM",
      pattern = "dag_study_cdm|collision|exist|already",
      mentions = c("dag_study_cdm")
    ),
    list(
      name = "endpoint-table-collision",
      statements = paste(
        "CREATE VIEW results.DAG_GI_BLEED_OUTCOME AS SELECT 1 AS x"
      ),
      pattern = "dag_gi_bleed_outcome|collision|exist|already",
      mentions = c("dag_gi_bleed_outcome")
    )
  )
  if (spec$has_first_era_end_date) {
    cases <- c(cases, list(
      list(
        name = "missing-first-era-end-column",
        statements = paste(
          "ALTER TABLE", fu, "DROP COLUMN first_era_end_date"
        ),
        pattern = "first_era_end_date|missing|column",
        mentions = c("first_era_end_date")
      ),
      list(
        name = "null-first-era-end-date",
        statements = paste(
          "UPDATE", fu, "SET first_era_end_date = NULL WHERE person_id = 101"
        ),
        pattern = "first_era_end_date|missing|NULL|invalid|date",
        mentions = c("first_era_end_date")
      ),
      list(
        name = "nonfinite-first-era-end-date",
        statements = paste(
          "UPDATE", fu,
          "SET first_era_end_date = DATE 'infinity' WHERE person_id = 101"
        ),
        pattern = "first_era_end_date|finite|invalid|date",
        mentions = c("first_era_end_date")
      ),
      list(
        name = "available-after-first-era",
        statements = paste(
          "UPDATE", fu,
          "SET available_follow_up_end_date = first_era_end_date + 1",
          "WHERE person_id = 103"
        ),
        pattern = paste(
          "available_follow_up_end_date|first_era_end_date|",
          "follow-up|follow_up|interval|date|valid"
        ),
        mentions = character(0)
      ),
      list(
        name = "reversed-first-era-end",
        statements = paste(
          "UPDATE", fu,
          "SET first_era_end_date = index_date - 1 WHERE person_id = 103"
        ),
        pattern = paste(
          "first_era_end_date|follow-up|follow_up|interval|date|valid|",
          "precedes|before"
        ),
        mentions = character(0)
      )
    ))
  }
  cases
}

run_nsaid_study_population_checks <- function() {
  required_packages <- c(
    "CausalGraph", "Capr", "CirceR", "CohortGenerator", "DatabaseConnector",
    "FeatureExtraction", "CohortMethod", "Andromeda", "DBI", "duckdb",
    "dplyr", "openssl", "fs"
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
  scratch_root <- tempfile("nsaid-study-population-")
  dir.create(scratch_root)
  on.exit(unlink(scratch_root, recursive = TRUE, force = TRUE), add = TRUE)

  graph <- build_review_causal_graph()
  expected_map <- resolve_dag_baseline_covariates(graph)$covariate_map
  assert_true(
    is.data.frame(expected_map) && nrow(expected_map) == 5L &&
      identical(
        as.integer(expected_map$covariate_id),
        c(1002L, 1990L, 2990L, 3990L, 4990L)
      ) &&
      identical(
        as.integer(expected_map$start_day),
        c(NA_integer_, rep(-99999L, 4L))
      ) &&
      identical(
        as.integer(expected_map$end_day),
        c(NA_integer_, rep(-1L, 4L))
      ),
    "Expected Stage 2 DAG covariate map must expose the five planned IDs and lookback."
  )

  subjects <- fixture_subjects()
  derived_itt <- fixture_derived(subjects, "itt_365")
  derived_on_treatment <- fixture_derived(subjects, "on_treatment")
  derived_by_mode <- list(
    itt_365 = derived_itt,
    on_treatment = derived_on_treatment
  )

  assert_true(
    all(c(1L, 2L) %in% subjects$cohort_definition_id) &&
      all(c(1L, 2L) %in% derived_itt$cohort_definition_id) &&
      all(c("single", "overlap", "adjacent", "duplicate_nested") %in%
        subjects$spell_style) &&
      any(subjects$index_date == as.Date("2020-02-29")),
    "Fixture must include both arms, all merged spell styles and a leap-day index."
  )
  itt_offsets <- sort(unique(
    derived_itt$recorded_bleed_offset[
      !is.na(derived_itt$recorded_bleed_offset)
    ]
  ))
  ot_offsets <- sort(unique(
    derived_on_treatment$recorded_bleed_offset[
      !is.na(derived_on_treatment$recorded_bleed_offset)
    ]
  ))
  assert_true(
    all(c(1L, 20L, 45L, 46L, 250L, 365L) %in% itt_offsets) &&
      all(c(1L, 20L, 45L, 46L, 250L, 365L, 366L, 480L) %in% ot_offsets) &&
      !(366L %in% itt_offsets) && !(480L %in% itt_offsets),
    "Fixture bleeds must cover ITT days through 365 and on-treatment days beyond 365."
  )
  for (status_value in c(
      "recorded_gi_bleed", "recorded_death_without_bleed",
      "observation_ended_without_recorded_event",
      "completed_without_recorded_event")) {
    assert_true(
      status_value %in% derived_itt$follow_up_status,
      paste0("ITT fixture must include follow-up status ", status_value, ".")
    )
  }
  for (status_value in c(
      "recorded_gi_bleed", "recorded_death_without_bleed",
      "observation_ended_without_recorded_event",
      "treatment_ended_without_recorded_event")) {
    assert_true(
      status_value %in% derived_on_treatment$follow_up_status,
      paste0(
        "On-treatment fixture must include follow-up status ",
        status_value, "."
      )
    )
  }
  for (derived_mode in list(derived_itt, derived_on_treatment)) {
    zero_rows <- derived_mode[derived_mode$available_end_offset == 0L, ]
    assert_true(
      nrow(zero_rows) == 2L &&
        setequal(
          zero_rows$follow_up_status,
          c(
            "recorded_death_without_bleed",
            "observation_ended_without_recorded_event"
          )
        ),
      "Fixture must include day-0 death/observation exits in both modes."
    )
  }
  assert_true(
    all(derived_itt$available_end_offset <= 365L) &&
      any(derived_on_treatment$available_end_offset > 365L),
    "Fixture must cap ITT at 365 days and include on-treatment follow-up beyond 365 days."
  )
  assert_true(
    any(
      derived_on_treatment$available_end_offset == 45L &
        derived_on_treatment$follow_up_status ==
          "treatment_ended_without_recorded_event"
    ) &&
      any(
        derived_on_treatment$available_end_offset == 46L &
          derived_on_treatment$follow_up_status ==
            "treatment_ended_without_recorded_event"
      ) &&
      any(
        derived_on_treatment$person_id == "124" &
          derived_on_treatment$available_end_offset == 400L &
          derived_on_treatment$recorded_bleed_offset == 20L
      ) &&
      any(
        derived_on_treatment$person_id == "125" &
          derived_on_treatment$available_end_offset == 200L &
          derived_on_treatment$recorded_bleed_offset == 45L
      ),
    "Fixture must cover on-treatment day-45/day-46 stopping and day-20/day-45 bleed examples."
  )
  has_prior_gi <- derived_itt$prior_gi_bleed
  has_post_gi <- vapply(
    subjects$raw_gi_offsets,
    function(values) any(!is.na(values) & values >= 1L),
    logical(1)
  )
  for (arm_id in c(1L, 2L)) {
    in_arm <- subjects$cohort_definition_id == arm_id
    assert_true(
      any(in_arm & has_prior_gi & !has_post_gi) &&
        any(in_arm & has_prior_gi & has_post_gi),
      paste0(
        "Arm ", arm_id,
        " must include prior GI bleed subjects with and without post-index bleeds."
      )
    )
  }
  bigints <- subjects[
    subjects$person_id %in% c("9007199254740995", "9007199254740997"),
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(bigints) == 2L &&
      any(derived_itt$person_id == "9007199254740995" &
        !is.na(derived_itt$recorded_gi_bleed_date)) &&
      any(derived_itt$person_id == "9007199254740997" &
        is.na(derived_itt$recorded_gi_bleed_date)) &&
      identical(
        as.numeric(bigints$person_id[[1L]]),
        as.numeric(bigints$person_id[[2L]])
      ),
    "Fixture must include two distinct BIGINT IDs above 2^53 with and without events."
  )
  condition_offset_lists <- list(
    "4027663" = unlist(subjects$raw_ulcer_offsets, use.names = FALSE),
    "320128" = unlist(subjects$raw_hypertension_offsets, use.names = FALSE),
    "317576" = unlist(subjects$raw_cad_offsets, use.names = FALSE),
    "192671" = unlist(subjects$raw_gi_offsets, use.names = FALSE)
  )
  for (concept_key in names(condition_offset_lists)) {
    offsets <- condition_offset_lists[[concept_key]]
    assert_true(
      all(c(-800L, -500L, -1L, 0L, 1L) %in% offsets),
      paste0(
        "Fixture condition concept ", concept_key,
        " must include historical and boundary offsets."
      )
    )
  }

  template_db <- file.path(scratch_root, "template.duckdb")
  create_fixture_db(template_db, subjects)
  fixture_copy <- function(name, statements = character(0), read_only = TRUE) {
    path <- copy_fixture_db(
      template_db,
      file.path(scratch_root, paste0(name, ".duckdb")),
      statements
    )
    if (read_only) Sys.chmod(path, mode = "0444")
    path
  }

  make_forbidden_callback <- function(called) {
    function(study) {
      called$flag <- TRUE
      stop("callback must not run for invalid input", call. = FALSE)
    }
  }

  call_with_study <- function(db_path, callback, arguments = list()) {
    args <- list(graph = graph, db_path = db_path, run = callback)
    for (name in names(arguments)) args[name] <- arguments[name]
    do.call(with_nsaid_study_population, args)
  }

  run_study <- function(db_path, callback, label, arguments = list()) {
    scratch_before <- list_task005_scratch()
    option_before <- getOption("errorReportFileLocation")
    result <- call_with_study(db_path, callback, arguments)
    assert_true(
      identical(list_task005_scratch(), scratch_before),
      paste0(label, ": private scratch directories must not leak.")
    )
    assert_true(
      identical(getOption("errorReportFileLocation"), option_before),
      paste0(label, ": errorReportFileLocation must be restored.")
    )
    result
  }

  expect_study_error <- function(
      db_path, callback, pattern, message, mentions = character(0),
      label, arguments = list()) {
    scratch_before <- list_task005_scratch()
    option_before <- getOption("errorReportFileLocation")
    observed <- expect_error_matching(
      call_with_study(db_path, callback, arguments),
      pattern, message, mentions
    )
    assert_true(
      identical(list_task005_scratch(), scratch_before) &&
        identical(getOption("errorReportFileLocation"), option_before),
      paste0(label, ": scratch must be clean and SQL options restored.")
    )
    invisible(observed)
  }

  run_and_verify_study <- function(
      db_path, derived, follow_up_mode, risk_window_start, label,
      arguments = NULL, proxy_kinds = character(0),
      source_db_path = db_path, check_isolation = TRUE) {
    if (is.null(arguments)) {
      arguments <- list(
        follow_up_mode = follow_up_mode,
        risk_window_start = risk_window_start
      )
    }
    hash_before <- if (check_isolation) source_md5(db_path) else NULL
    snapshot_before <- if (check_isolation) {
      read_source_snapshot(db_path)
    } else {
      NULL
    }
    capture <- new.env(parent = emptyenv())
    callback <- make_study_callback(
      expected_map, capture, label, source_db_path,
      follow_up_mode, risk_window_start, proxy_kinds
    )
    result <- run_study(db_path, callback, label, arguments)
    assert_study_result(
      result, expected_map, derived, follow_up_mode, risk_window_start,
      label, proxy_kinds
    )
    assert_callback_closed(capture, label)
    if (check_isolation) {
      assert_source_unchanged(db_path, hash_before, snapshot_before, label)
    }
    result
  }

  # Base handoff and all four follow-up/risk-window combinations.
  base_db <- fixture_copy("base-read-only")
  assert_true(
    file.access(base_db, mode = 2L) != 0L,
    "Base read-only fixture source must not be writable."
  )
  base_result <- run_and_verify_study(
    db_path = base_db,
    derived = derived_on_treatment,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Base study population (default on_treatment, risk 1)",
    arguments = list()
  )
  assert_true(
    all(base_result$arm_summary$n_excluded_early_bleed == 0L) &&
      all(base_result$arm_summary$n_excluded_short_follow_up == 0L),
    "Risk-1 on-treatment run must have no early-bleed or short-follow-up exclusions."
  )

  on_treatment_46 <- run_and_verify_study(
    db_path = base_db,
    derived = derived_on_treatment,
    follow_up_mode = "on_treatment",
    risk_window_start = 46L,
    label = "On-treatment day-46 landmark",
    arguments = list(
      follow_up_mode = "on_treatment", risk_window_start = 46L
    )
  )
  assert_day46_semantics(
    on_treatment_46, "on_treatment", "On-treatment day-46 landmark"
  )

  itt_1 <- run_and_verify_study(
    db_path = base_db,
    derived = derived_itt,
    follow_up_mode = "itt_365",
    risk_window_start = 1L,
    label = "ITT 365-day risk 1",
    arguments = list(follow_up_mode = "itt_365", risk_window_start = 1L)
  )
  assert_true(
    all(itt_1$arm_summary$n_excluded_early_bleed == 0L) &&
      all(itt_1$arm_summary$n_excluded_short_follow_up == 0L),
    "Risk-1 ITT run must have no early-bleed or short-follow-up exclusions."
  )

  itt_46 <- run_and_verify_study(
    db_path = base_db,
    derived = derived_itt,
    follow_up_mode = "itt_365",
    risk_window_start = 46L,
    label = "ITT 365-day day-46 landmark",
    arguments = list(follow_up_mode = "itt_365", risk_window_start = 46L)
  )
  assert_day46_semantics(
    itt_46, "itt_365", "ITT 365-day day-46 landmark"
  )

  # Edge scenarios.
  zero_event_statements <- c(
    paste(
      "UPDATE results.nsaid_follow_up SET recorded_gi_bleed_date = NULL,",
      "follow_up_status = CASE",
      "WHEN recorded_death_date IS NOT NULL",
      "AND recorded_death_date <= index_date + 365",
      "AND recorded_death_date <= observation_end_date",
      "THEN 'recorded_death_without_bleed'",
      "WHEN observation_end_date < index_date + 365",
      "THEN 'observation_ended_without_recorded_event'",
      "ELSE 'completed_without_recorded_event' END"
    ),
    paste(
      "UPDATE results.nsaid_on_treatment SET recorded_gi_bleed_date = NULL,",
      "follow_up_status = CASE",
      "WHEN recorded_death_date IS NOT NULL",
      "AND recorded_death_date <= first_era_end_date",
      "AND recorded_death_date <= observation_end_date",
      "THEN 'recorded_death_without_bleed'",
      "WHEN observation_end_date < first_era_end_date",
      "THEN 'observation_ended_without_recorded_event'",
      "ELSE 'treatment_ended_without_recorded_event' END"
    )
  )
  zero_subjects <- subjects
  zero_subjects$raw_gi_offsets <- lapply(
    zero_subjects$raw_gi_offsets, function(values) values[values <= 0L]
  )
  zero_derived <- fixture_derived(zero_subjects, "on_treatment")
  zero_result <- run_and_verify_study(
    db_path = fixture_copy("zero-events", zero_event_statements),
    derived = zero_derived,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Zero events",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  assert_true(
    nrow(zero_result$outcomes) == 0L &&
      all(zero_result$arm_summary$n_events == 0L),
    "Zero-events scenario must ingest no outcomes and retain zero event counts."
  )

  single_ids <- c("103")
  single_statements <- c(
    paste0(
      "DELETE FROM results.cohort WHERE subject_id NOT IN (",
      paste(single_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.nsaid_follow_up WHERE person_id NOT IN (",
      paste(single_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.cohort_on_treatment WHERE subject_id NOT IN (",
      paste(single_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.nsaid_on_treatment WHERE person_id NOT IN (",
      paste(single_ids, collapse = ", "), ")"
    )
  )
  single_derived <- derived_on_treatment[
    derived_on_treatment$person_id %in% single_ids, , drop = FALSE
  ]
  rownames(single_derived) <- NULL
  single_result <- run_and_verify_study(
    db_path = fixture_copy("single-arm-single-event", single_statements),
    derived = single_derived,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Single arm and event",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  assert_true(
    nrow(single_result$outcomes) == 1L &&
      single_result$arm_summary$n_at_risk[2L] == 0L &&
      single_result$arm_summary$n_events[1L] == 1L,
    "Single-arm scenario must ingest one event only for arm 1."
  )

  no_risk_ids <- c("108", "109")
  no_risk_statements <- c(
    paste0(
      "DELETE FROM results.cohort WHERE subject_id NOT IN (",
      paste(no_risk_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.nsaid_follow_up WHERE person_id NOT IN (",
      paste(no_risk_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.cohort_on_treatment WHERE subject_id NOT IN (",
      paste(no_risk_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.nsaid_on_treatment WHERE person_id NOT IN (",
      paste(no_risk_ids, collapse = ", "), ")"
    )
  )
  no_risk_derived <- derived_on_treatment[
    derived_on_treatment$person_id %in% no_risk_ids, , drop = FALSE
  ]
  rownames(no_risk_derived) <- NULL
  no_risk_result <- run_and_verify_study(
    db_path = fixture_copy("no-positive-risk", no_risk_statements),
    derived = no_risk_derived,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "No positive-risk rows",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  assert_true(
    nrow(no_risk_result$population) == 0L &&
      sum(no_risk_result$arm_summary$n_zero_days_at_risk) == 2L,
    "Zero-day scenario must produce a 0-row population and two zero-day exclusions."
  )

  partial_derived <- derived_on_treatment
  partial_derived$raw_cad_offsets <- replicate(
    nrow(partial_derived), integer(0), simplify = FALSE
  )
  partial_result <- run_and_verify_study(
    db_path = fixture_copy(
      "partial-zero-prevalence",
      paste(
        "DELETE FROM main.condition_occurrence",
        "WHERE condition_concept_id = 317576"
      )
    ),
    derived = partial_derived,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Partial zero Capr prevalence",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  planned_ids <- as.integer(expected_map$covariate_id)
  assert_true(
    !(planned_ids[[4L]] %in% as.integer(partial_result$covariates$covariateId)) &&
      all(planned_ids[c(1L, 2L, 3L, 5L)] %in%
        as.integer(partial_result$covariates$covariateId)),
    "Partial zero prevalence must emit age and three Capr covariates but omit CAD."
  )

  total_derived <- derived_on_treatment
  total_derived$raw_ulcer_offsets <- replicate(
    nrow(total_derived), integer(0), simplify = FALSE
  )
  total_derived$raw_hypertension_offsets <- replicate(
    nrow(total_derived), integer(0), simplify = FALSE
  )
  total_derived$raw_cad_offsets <- replicate(
    nrow(total_derived), integer(0), simplify = FALSE
  )
  total_derived$raw_gi_offsets <- replicate(
    nrow(total_derived), integer(0), simplify = FALSE
  )
  total_result <- run_and_verify_study(
    db_path = fixture_copy(
      "total-zero-prevalence",
      paste0(
        "DELETE FROM main.condition_occurrence WHERE condition_concept_id IN (",
        "4027663, 320128, 317576, 192671)"
      )
    ),
    derived = total_derived,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Total zero Capr prevalence",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  assert_true(
    setequal(
      as.integer(total_result$covariates$covariateId),
      planned_ids[[1L]]
    ),
    "Total zero Capr prevalence must emit age covariates only."
  )

  zero_retained_ids <- c(
    "102", "110", "115", "117", "121", "122", "125"
  )
  zero_retained_statements <- c(
    paste0(
      "DELETE FROM results.cohort WHERE subject_id NOT IN (",
      paste(zero_retained_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.nsaid_follow_up WHERE person_id NOT IN (",
      paste(zero_retained_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.cohort_on_treatment WHERE subject_id NOT IN (",
      paste(zero_retained_ids, collapse = ", "), ")"
    ),
    paste0(
      "DELETE FROM results.nsaid_on_treatment WHERE person_id NOT IN (",
      paste(zero_retained_ids, collapse = ", "), ")"
    )
  )
  zero_retained_derived <- derived_on_treatment[
    derived_on_treatment$person_id %in% zero_retained_ids, , drop = FALSE
  ]
  rownames(zero_retained_derived) <- NULL
  zero_retained_result <- run_and_verify_study(
    db_path = fixture_copy("zero-retained-risk46", zero_retained_statements),
    derived = zero_retained_derived,
    follow_up_mode = "on_treatment",
    risk_window_start = 46L,
    label = "Zero retained rows at day 46",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 46L)
  )
  assert_true(
    nrow(zero_retained_result$population) == 0L &&
      all(zero_retained_result$arm_summary$n_at_risk == 0L) &&
      sum(zero_retained_result$arm_summary$n_excluded_early_bleed) == 5L &&
      sum(zero_retained_result$arm_summary$n_excluded_short_follow_up) == 2L,
    "Day-46 scenario with no retained rows must preserve exclusion accounting and metadata."
  )

  # Minimal CDM schema without optional tables stages cleanly.
  minimal_statements <- c(
    "DROP TABLE main.drug_era",
    "DROP TABLE main.measurement",
    "DROP TABLE main.observation",
    "DROP TABLE main.visit_occurrence",
    "DROP TABLE main.death",
    "DROP TABLE main.care_site",
    "DROP TABLE main.provider",
    "DROP TABLE main.concept_relationship"
  )
  run_and_verify_study(
    db_path = fixture_copy("minimal-cdm-schema", minimal_statements),
    derived = derived_on_treatment,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Minimal CDM schema",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )

  # Proxy covariate settings: single object and list of multiple settings.
  gender_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsGender = TRUE
  )
  condition_proxy_settings <- FeatureExtraction::createCovariateSettings(
    useConditionOccurrenceAnyTimePrior = TRUE
  )
  drug_era_settings <- FeatureExtraction::createCovariateSettings(
    useDrugEraAnyTimePrior = TRUE
  )
  measurement_settings <- FeatureExtraction::createCovariateSettings(
    useMeasurementAnyTimePrior = TRUE
  )
  observation_settings <- FeatureExtraction::createCovariateSettings(
    useObservationAnyTimePrior = TRUE
  )
  visit_settings <- FeatureExtraction::createCovariateSettings(
    useVisitCountLongTerm = TRUE
  )
  single_proxy_result <- run_and_verify_study(
    db_path = base_db,
    derived = derived_on_treatment,
    follow_up_mode = "on_treatment",
    risk_window_start = 1L,
    label = "Single extra covariateSettings proxy",
    arguments = list(
      follow_up_mode = "on_treatment",
      risk_window_start = 1L,
      extra_covariate_settings = gender_settings
    ),
    proxy_kinds = "gender"
  )
  assert_true(
    all(c(8507001, 8532001) %in%
      as.numeric(single_proxy_result$covariates$covariateId)),
    "Single extra covariateSettings must extract both gender proxy covariates."
  )
  proxy_kinds_all <- c(
    "gender", "condition", "drug_era", "measurement", "observation", "visit"
  )
  multi_proxy_result <- run_and_verify_study(
    db_path = base_db,
    derived = derived_itt,
    follow_up_mode = "itt_365",
    risk_window_start = 46L,
    label = "List of proxy covariateSettings",
    arguments = list(
      follow_up_mode = "itt_365",
      risk_window_start = 46L,
      extra_covariate_settings = list(
        gender_settings, condition_proxy_settings, drug_era_settings,
        measurement_settings, observation_settings, visit_settings
      )
    ),
    proxy_kinds = proxy_kinds_all
  )

  duplicate_age_settings <- FeatureExtraction::createCovariateSettings(
    useDemographicsAge = TRUE
  )
  duplicate_age_db <- fixture_copy("duplicate-age-extra")
  duplicate_age_hash <- source_md5(duplicate_age_db)
  duplicate_age_snapshot <- read_source_snapshot(duplicate_age_db)
  duplicate_age_called <- new.env(parent = emptyenv())
  duplicate_age_called$flag <- FALSE
  expect_study_error(
    db_path = duplicate_age_db,
    callback = make_forbidden_callback(duplicate_age_called),
    pattern = "duplicate|pair|rowId|covariateId|1002",
    message = "Extra settings duplicating age covariate 1002 must fail the audit.",
    mentions = c("1002"),
    label = "Duplicate age extra covariates",
    arguments = list(
      follow_up_mode = "on_treatment",
      risk_window_start = 1L,
      extra_covariate_settings = duplicate_age_settings
    )
  )
  assert_true(
    !duplicate_age_called$flag,
    "Duplicate-age extra settings must fail before the callback runs."
  )
  assert_source_unchanged(
    duplicate_age_db, duplicate_age_hash, duplicate_age_snapshot,
    "Duplicate age extra covariates"
  )

  # Direct audit guards with captured real CohortMethod tables.
  make_fake_cmd <- function(
      actual, covariates = actual$covariates,
      cohorts = actual$cohorts, outcomes = actual$outcomes) {
    structure(
      list(
        cohorts = cohorts,
        outcomes = outcomes,
        covariates = covariates
      ),
      class = "CohortMethodData"
    )
  }
  direct_valid <- audit_nsaid_study_population(
    canonical = base_result$canonical,
    cohort_method_data = make_fake_cmd(base_result),
    population = base_result$population,
    covariate_map = expected_map,
    risk_window_start = 1L,
    allow_extra_covariates = FALSE
  )
  assert_true(
    is.list(direct_valid) &&
      setequal(
        names(direct_valid),
        c("arm_summary", "zero_days_at_risk", "excluded_before_risk_start")
      ),
    "Direct audit must return arm_summary, zero_days_at_risk and excluded_before_risk_start."
  )
  assert_table_equal(
    direct_valid$arm_summary,
    expected_arm_summary(base_result$canonical, 1L),
    "Direct audit arm_summary", key = "cohort_definition_id",
    ordered = TRUE, exact_columns = TRUE,
    integer_columns = c(
      "cohort_definition_id", "n_prepared", "n_ingested",
      "n_zero_days_at_risk", "n_excluded_early_bleed",
      "n_excluded_short_follow_up", "n_at_risk", "n_events",
      "n_prior_gi_bleed_at_risk"
    )
  )

  expect_error_matching(
    audit_nsaid_study_population(
      canonical = base_result$canonical,
      cohort_method_data = list(),
      population = base_result$population,
      covariate_map = expected_map,
      risk_window_start = 1L,
      allow_extra_covariates = FALSE
    ),
    "CohortMethodData|cohort_method_data",
    "Direct audit must reject non-CohortMethodData inputs."
  )
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = base_result$canonical,
      cohort_method_data = make_fake_cmd(base_result),
      population = base_result$population,
      covariate_map = expected_map,
      risk_window_start = 0L,
      allow_extra_covariates = FALSE
    ),
    "risk_window_start|positive|integer|whole",
    "Direct audit must reject invalid risk_window_start."
  )
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = base_result$canonical,
      cohort_method_data = make_fake_cmd(base_result),
      population = base_result$population,
      covariate_map = expected_map,
      risk_window_start = 1L,
      allow_extra_covariates = NA
    ),
    "allow_extra_covariates|logical",
    "Direct audit must reject non-logical allow_extra_covariates."
  )
  bad_map <- expected_map[
    expected_map$binding_type == "demographics", , drop = FALSE
  ]
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = base_result$canonical,
      cohort_method_data = make_fake_cmd(base_result),
      population = base_result$population,
      covariate_map = bad_map,
      risk_window_start = 1L,
      allow_extra_covariates = FALSE
    ),
    "covariate_map|demographics|capr",
    "Direct audit must require one demographics and at least one Capr row."
  )
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(multi_proxy_result),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = FALSE
    ),
    "unexpected|covariateId|planned|allowed|outside",
    "Direct audit with allow_extra_covariates = FALSE must reject proxy IDs.",
    mentions = c("1002", "1990", "2990", "3990", "4990")
  )
  direct_extra_ok <- audit_nsaid_study_population(
    canonical = multi_proxy_result$canonical,
    cohort_method_data = make_fake_cmd(multi_proxy_result),
    population = multi_proxy_result$population,
    covariate_map = expected_map,
    risk_window_start = 46L,
    allow_extra_covariates = TRUE
  )
  assert_true(
    is.list(direct_extra_ok) &&
      identical(
        sort(names(direct_extra_ok)),
        sort(c("arm_summary", "zero_days_at_risk", "excluded_before_risk_start"))
      ),
    "Direct audit with allow_extra_covariates = TRUE must accept valid proxy IDs."
  )

  proxy_covariates <- as.data.frame(multi_proxy_result$covariates)
  duplicate_covariates <- rbind(
    proxy_covariates, proxy_covariates[1L, , drop = FALSE]
  )
  rownames(duplicate_covariates) <- NULL
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(
        multi_proxy_result, duplicate_covariates
      ),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = TRUE
    ),
    "duplicate|pair|rowId|covariateId",
    "Direct audit must reject duplicate (rowId, covariateId) rows."
  )
  proxy_ids_numeric <- as.numeric(proxy_covariates$covariateId)
  nonfinite_covariates <- proxy_covariates
  proxy_row <- which(!(proxy_ids_numeric %in% as.numeric(expected_map$covariate_id)))[[1L]]
  nonfinite_covariates$covariateValue[[proxy_row]] <- Inf
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(
        multi_proxy_result, nonfinite_covariates
      ),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = TRUE
    ),
    "finite|nonfinite|non-finite|value|covariate",
    "Direct audit must reject non-finite proxy covariate values."
  )
  age_id <- as.numeric(
    expected_map$covariate_id[expected_map$binding_type == "demographics"]
  )
  age_row <- which(proxy_ids_numeric == age_id)[[1L]]
  zero_age_covariates <- proxy_covariates
  zero_age_covariates$covariateValue[[age_row]] <- 0
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(
        multi_proxy_result, zero_age_covariates
      ),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = TRUE
    ),
    "age|positive|finite|value|1002",
    "Direct audit must reject non-positive age covariate values.",
    mentions = c("1002")
  )
  missing_age_covariates <- proxy_covariates[-age_row, , drop = FALSE]
  rownames(missing_age_covariates) <- NULL
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(
        multi_proxy_result, missing_age_covariates
      ),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = TRUE
    ),
    "missing.*age|age.*missing|missing age|age covariate|1002",
    "Direct audit must reject subjects missing the age covariate.",
    mentions = c("1002")
  )
  capr_ids <- as.numeric(
    expected_map$covariate_id[expected_map$binding_type == "capr"]
  )
  capr_row <- which(proxy_ids_numeric %in% capr_ids)[[1L]]
  bad_capr_covariates <- proxy_covariates
  bad_capr_covariates$covariateValue[[capr_row]] <- 2
  bad_capr_id <- as.numeric(bad_capr_covariates$covariateId[[capr_row]])
  bad_capr_node <- expected_map$node[
    match(bad_capr_id, as.numeric(expected_map$covariate_id))
  ]
  row_to_person <- stats::setNames(
    as.character(multi_proxy_result$cohorts$personId),
    as.character(multi_proxy_result$cohorts$rowId)
  )
  bad_capr_subject <- unname(row_to_person[
    as.character(bad_capr_covariates$rowId[[capr_row]])
  ])
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(
        multi_proxy_result, bad_capr_covariates
      ),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = TRUE
    ),
    "Capr|binary|value|1|covariate",
    "Direct audit must reject binary Capr covariate values other than 1.",
    mentions = c(bad_capr_node, bad_capr_subject)
  )
  unknown_row_covariates <- proxy_covariates
  unknown_row_covariates$rowId[[1L]] <- max(
    as.numeric(unknown_row_covariates$rowId)
  ) + 100000
  expect_error_matching(
    audit_nsaid_study_population(
      canonical = multi_proxy_result$canonical,
      cohort_method_data = make_fake_cmd(
        multi_proxy_result, unknown_row_covariates
      ),
      population = multi_proxy_result$population,
      covariate_map = expected_map,
      risk_window_start = 46L,
      allow_extra_covariates = TRUE
    ),
    "unknown|rowId|covariate",
    "Direct audit must reject covariate rows for unknown study rowIds."
  )

  # Direct audit regressions for population, ingestion and maxDaysAtRisk
  # boundaries at both risk_window_start = 1L and 46L.
  clone_frame <- function(data) {
    result <- data[, seq_len(ncol(data)), drop = FALSE]
    rownames(result) <- NULL
    result
  }
  direct_audit_expect_error <- function(
      canonical, cohort_method_data, population, risk_window_start,
      pattern, message, mentions) {
    expect_error_matching(
      audit_nsaid_study_population(
        canonical = canonical,
        cohort_method_data = cohort_method_data,
        population = population,
        covariate_map = expected_map,
        risk_window_start = risk_window_start,
        allow_extra_covariates = FALSE
      ),
      pattern, message, mentions
    )
  }
  base_canonical_audit <- clone_frame(as.data.frame(base_result$canonical))
  base_population_audit <- clone_frame(as.data.frame(base_result$population))
  base_cohorts_audit <- clone_frame(as.data.frame(base_result$cohorts))
  base_outcomes_audit <- clone_frame(as.data.frame(base_result$outcomes))
  base_row_to_person <- stats::setNames(
    as.character(base_cohorts_audit$personId),
    as.character(base_cohorts_audit$rowId)
  )
  base_person_to_row <- stats::setNames(
    base_cohorts_audit$rowId,
    as.character(base_cohorts_audit$personId)
  )
  risk46_canonical_audit <- clone_frame(
    as.data.frame(on_treatment_46$canonical)
  )
  risk46_population_audit <- clone_frame(
    as.data.frame(on_treatment_46$population)
  )
  risk46_cohorts_audit <- clone_frame(
    as.data.frame(on_treatment_46$cohorts)
  )
  risk46_row_to_person <- stats::setNames(
    as.character(risk46_cohorts_audit$personId),
    as.character(risk46_cohorts_audit$rowId)
  )
  risk46_person_to_row <- stats::setNames(
    risk46_cohorts_audit$rowId,
    as.character(risk46_cohorts_audit$personId)
  )

  missing_retained_r1 <- clone_frame(base_population_audit)
  removed_r1_row <- missing_retained_r1[1L, , drop = FALSE]
  missing_retained_r1 <- missing_retained_r1[-1L, , drop = FALSE]
  rownames(missing_retained_r1) <- NULL
  removed_r1_row_id <- removed_r1_row$rowId[[1L]]
  removed_r1_subject <- unname(
    base_row_to_person[as.character(removed_r1_row_id)]
  )
  removed_r1_canonical <- base_canonical_audit[
    match(removed_r1_subject, base_canonical_audit$person_id), , drop = FALSE
  ]
  assert_true(
    nrow(removed_r1_canonical) == 1L,
    "Risk-1 missing-retained direct audit case must identify a canonical subject."
  )
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(base_result),
    population = missing_retained_r1,
    risk_window_start = 1L,
    pattern = "was expected to be retained|missing from the population",
    message = "Direct audit at risk 1 must reject a missing retained row.",
    mentions = c(
      paste0("subject ", removed_r1_subject),
      paste0("rowId ", format_scalar(removed_r1_row_id)),
      "risk_window_start 1",
      "is missing from the population",
      format(
        removed_r1_canonical$available_follow_up_end_date[[1L]], "%Y-%m-%d"
      )
    )
  )

  missing_retained_r46 <- clone_frame(risk46_population_audit)
  removed_r46_row <- missing_retained_r46[1L, , drop = FALSE]
  missing_retained_r46 <- missing_retained_r46[-1L, , drop = FALSE]
  rownames(missing_retained_r46) <- NULL
  removed_r46_row_id <- removed_r46_row$rowId[[1L]]
  removed_r46_subject <- unname(
    risk46_row_to_person[as.character(removed_r46_row_id)]
  )
  removed_r46_canonical <- risk46_canonical_audit[
    match(removed_r46_subject, risk46_canonical_audit$person_id),
    ,
    drop = FALSE
  ]
  assert_true(
    nrow(removed_r46_canonical) == 1L,
    "Risk-46 missing-retained direct audit case must identify a canonical subject."
  )
  direct_audit_expect_error(
    canonical = risk46_canonical_audit,
    cohort_method_data = make_fake_cmd(on_treatment_46),
    population = missing_retained_r46,
    risk_window_start = 46L,
    pattern = "was expected to be retained|missing from the population",
    message = "Direct audit at risk 46 must reject a missing retained row.",
    mentions = c(
      paste0("subject ", removed_r46_subject),
      paste0("rowId ", format_scalar(removed_r46_row_id)),
      "risk_window_start 46",
      "is missing from the population",
      format(
        removed_r46_canonical$available_follow_up_end_date[[1L]], "%Y-%m-%d"
      )
    )
  )

  append_excluded_population_row <- function(actual, subject, person_to_row) {
    population <- clone_frame(as.data.frame(actual$population))
    row_id <- unname(person_to_row[subject])
    assert_true(
      !is.na(row_id) && !(row_id %in% population$rowId),
      paste0(
        "Excluded subject ", subject,
        " must be absent from the captured population for extra-row case."
      )
    )
    extra_row <- population[1L, , drop = FALSE]
    extra_row$rowId <- row_id
    population <- rbind(population, extra_row)
    rownames(population) <- NULL
    list(population = population, row_id = row_id)
  }
  extra_zero_day <- append_excluded_population_row(
    base_result, "108", base_person_to_row
  )
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(base_result),
    population = extra_zero_day$population,
    risk_window_start = 1L,
    pattern = "was retained despite zero_days_at_risk|zero_days_at_risk",
    message = "Direct audit at risk 1 must reject an extra zero-day row.",
    mentions = c(
      "subject 108",
      paste0("rowId ", format_scalar(extra_zero_day$row_id)),
      "was retained despite zero_days_at_risk",
      "available_follow_up_end_date",
      "equals index_date"
    )
  )
  extra_early_bleed <- append_excluded_population_row(
    on_treatment_46, "115", risk46_person_to_row
  )
  direct_audit_expect_error(
    canonical = risk46_canonical_audit,
    cohort_method_data = make_fake_cmd(on_treatment_46),
    population = extra_early_bleed$population,
    risk_window_start = 46L,
    pattern = "was retained despite bleed_before_risk_start|bleed_before_risk_start",
    message = "Direct audit at risk 46 must reject an extra early-bleed row.",
    mentions = c(
      "subject 115",
      paste0("rowId ", format_scalar(extra_early_bleed$row_id)),
      "was retained despite bleed_before_risk_start",
      "is day 45 before risk_window_start 46"
    )
  )
  extra_short_follow_up <- append_excluded_population_row(
    on_treatment_46, "117", risk46_person_to_row
  )
  direct_audit_expect_error(
    canonical = risk46_canonical_audit,
    cohort_method_data = make_fake_cmd(on_treatment_46),
    population = extra_short_follow_up$population,
    risk_window_start = 46L,
    pattern = paste(
      "was retained despite follow_up_ended_before_risk_start|",
      "follow_up_ended_before_risk_start"
    ),
    message = "Direct audit at risk 46 must reject an extra short-follow-up row.",
    mentions = c(
      "subject 117",
      paste0("rowId ", format_scalar(extra_short_follow_up$row_id)),
      "was retained despite follow_up_ended_before_risk_start",
      "follow-up ends on day 45 before risk_window_start 46"
    )
  )

  changed_risk_end_r1 <- clone_frame(base_population_audit)
  changed_risk_end_index <- match(
    unname(base_person_to_row["101"]), changed_risk_end_r1$rowId
  )
  assert_true(
    !is.na(changed_risk_end_index),
    "Risk-1 riskEnd mismatch case must locate subject 101 in population."
  )
  old_risk_end_r1 <- changed_risk_end_r1$riskEnd[[changed_risk_end_index]]
  new_risk_end_r1 <- old_risk_end_r1 + 1
  changed_risk_end_r1$riskEnd[[changed_risk_end_index]] <- new_risk_end_r1
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(base_result),
    population = changed_risk_end_r1,
    risk_window_start = 1L,
    pattern = "Population parity failed for riskEnd",
    message = "Direct audit at risk 1 must reject a changed riskEnd.",
    mentions = c(
      "Population parity failed for riskEnd",
      "subject 101",
      paste0("rowId ", format_scalar(unname(base_person_to_row["101"]))),
      paste0("expected ", format_scalar(old_risk_end_r1)),
      paste0("observed ", format_scalar(new_risk_end_r1))
    )
  )

  changed_risk_end_r46 <- clone_frame(risk46_population_audit)
  risk46_row_118 <- unname(risk46_person_to_row["118"])
  changed_risk_end_46_index <- match(
    risk46_row_118, changed_risk_end_r46$rowId
  )
  assert_true(
    !is.na(changed_risk_end_46_index) &&
      changed_risk_end_r46$riskEnd[[changed_risk_end_46_index]] == 46,
    "Risk-46 riskEnd mismatch case must start at the day-46 boundary."
  )
  old_risk_end_r46 <- changed_risk_end_r46$riskEnd[[changed_risk_end_46_index]]
  changed_risk_end_r46$riskEnd[[changed_risk_end_46_index]] <-
    old_risk_end_r46 + 1
  direct_audit_expect_error(
    canonical = risk46_canonical_audit,
    cohort_method_data = make_fake_cmd(on_treatment_46),
    population = changed_risk_end_r46,
    risk_window_start = 46L,
    pattern = "Population parity failed for riskEnd",
    message = "Direct audit at risk 46 must reject a changed day-46 riskEnd.",
    mentions = c(
      "Population parity failed for riskEnd",
      "subject 118",
      paste0("rowId ", format_scalar(risk46_row_118)),
      "expected 46",
      "observed 47"
    )
  )

  changed_survival_r46 <- clone_frame(risk46_population_audit)
  risk46_row_119 <- unname(risk46_person_to_row["119"])
  changed_survival_index <- match(
    risk46_row_119, changed_survival_r46$rowId
  )
  assert_true(
    !is.na(changed_survival_index) &&
      changed_survival_r46$survivalTime[[changed_survival_index]] == 435,
    "Risk-46 survivalTime mismatch case must start at subject 119 survival 435."
  )
  changed_survival_r46$survivalTime[[changed_survival_index]] <- 434
  direct_audit_expect_error(
    canonical = risk46_canonical_audit,
    cohort_method_data = make_fake_cmd(on_treatment_46),
    population = changed_survival_r46,
    risk_window_start = 46L,
    pattern = "Population parity failed for survivalTime",
    message = "Direct audit at risk 46 must reject a changed survivalTime.",
    mentions = c(
      "Population parity failed for survivalTime",
      "subject 119",
      paste0("rowId ", format_scalar(risk46_row_119)),
      "expected 435",
      "observed 434"
    )
  )

  mismatched_cohorts <- clone_frame(base_cohorts_audit)
  cohort_mismatch_index <- 1L
  old_cohort_days <- mismatched_cohorts$daysToCohortEnd[[cohort_mismatch_index]]
  new_cohort_days <- old_cohort_days + 1
  mismatched_cohorts$daysToCohortEnd[[cohort_mismatch_index]] <-
    new_cohort_days
  cohort_mismatch_subject <- as.character(
    mismatched_cohorts$personId[[cohort_mismatch_index]]
  )
  cohort_mismatch_row_id <- mismatched_cohorts$rowId[[cohort_mismatch_index]]
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(
      base_result, cohorts = mismatched_cohorts
    ),
    population = base_population_audit,
    risk_window_start = 1L,
    pattern = "Cohort ingestion parity failed for daysToCohortEnd",
    message = "Direct audit must reject a mismatched ingested cohort field.",
    mentions = c(
      "Cohort ingestion parity failed for daysToCohortEnd",
      paste0("subject ", cohort_mismatch_subject),
      paste0("rowId ", format_scalar(cohort_mismatch_row_id)),
      paste0("expected ", format_scalar(old_cohort_days)),
      paste0("observed ", format_scalar(new_cohort_days))
    )
  )

  mismatched_outcomes <- clone_frame(base_outcomes_audit)
  outcome_mismatch_index <- 1L
  old_outcome_day <- mismatched_outcomes$daysToEvent[[outcome_mismatch_index]]
  new_outcome_day <- old_outcome_day + 1
  mismatched_outcomes$daysToEvent[[outcome_mismatch_index]] <- new_outcome_day
  outcome_mismatch_row_id <- mismatched_outcomes$rowId[[outcome_mismatch_index]]
  outcome_mismatch_subject <- unname(
    base_row_to_person[as.character(outcome_mismatch_row_id)]
  )
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(
      base_result, outcomes = mismatched_outcomes
    ),
    population = base_population_audit,
    risk_window_start = 1L,
    pattern = "Outcome ingestion parity failed for daysToEvent",
    message = "Direct audit must reject a mismatched ingested outcome field.",
    mentions = c(
      "Outcome ingestion parity failed for daysToEvent",
      paste0("subject ", outcome_mismatch_subject),
      paste0("rowId ", format_scalar(outcome_mismatch_row_id)),
      paste0("expected ", format_scalar(old_outcome_day)),
      paste0("observed ", format_scalar(new_outcome_day))
    )
  )

  missing_outcomes <- clone_frame(base_outcomes_audit)[-1L, , drop = FALSE]
  rownames(missing_outcomes) <- NULL
  first_outcome_row <- base_outcomes_audit[1L, , drop = FALSE]
  missing_outcome_row_id <- first_outcome_row$rowId[[1L]]
  missing_outcome_subject <- unname(
    base_row_to_person[as.character(missing_outcome_row_id)]
  )
  missing_outcome_canonical <- base_canonical_audit[
    match(missing_outcome_subject, base_canonical_audit$person_id),
    ,
    drop = FALSE
  ]
  missing_outcome_day <- as.integer(
    missing_outcome_canonical$recorded_gi_bleed_date[[1L]] -
      missing_outcome_canonical$index_date[[1L]]
  )
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(
      base_result, outcomes = missing_outcomes
    ),
    population = base_population_audit,
    risk_window_start = 1L,
    pattern = "Outcome ingestion parity failed: missing ingested outcome",
    message = "Direct audit must reject a missing ingested outcome row.",
    mentions = c(
      "Outcome ingestion parity failed: missing ingested outcome for subject",
      paste0("subject ", missing_outcome_subject),
      paste0("rowId ", format_scalar(missing_outcome_row_id)),
      paste0("expected daysToEvent ", format_scalar(missing_outcome_day))
    )
  )

  non_event_index <- which(
    is.na(base_canonical_audit$recorded_gi_bleed_date)
  )[[1L]]
  non_event_subject <- base_canonical_audit$person_id[[non_event_index]]
  non_event_row_id <- unname(base_person_to_row[non_event_subject])
  extra_outcomes <- rbind(
    base_outcomes_audit,
    data.frame(
      rowId = non_event_row_id,
      outcomeId = 3,
      daysToEvent = 1,
      stringsAsFactors = FALSE
    )
  )
  rownames(extra_outcomes) <- NULL
  direct_audit_expect_error(
    canonical = base_canonical_audit,
    cohort_method_data = make_fake_cmd(
      base_result, outcomes = extra_outcomes
    ),
    population = base_population_audit,
    risk_window_start = 1L,
    pattern = "Outcome ingestion parity failed: unexpected ingested outcome",
    message = "Direct audit must reject an unexpected ingested outcome row.",
    mentions = c(
      "Outcome ingestion parity failed: unexpected ingested outcome for subject",
      paste0("subject ", non_event_subject),
      paste0("rowId ", format_scalar(non_event_row_id)),
      "daysToEvent 1"
    )
  )

  build_too_long_audit <- function(
      actual, risk_window_start, subject = "101") {
    canonical <- clone_frame(as.data.frame(actual$canonical))
    cohorts <- clone_frame(as.data.frame(actual$cohorts))
    person_to_row <- stats::setNames(
      actual$cohorts$rowId, as.character(actual$cohorts$personId)
    )
    row_id <- unname(person_to_row[subject])
    canonical_index <- match(subject, canonical$person_id)
    cohort_index <- match(row_id, cohorts$rowId)
    assert_true(
      !is.na(row_id) && !is.na(canonical_index) && !is.na(cohort_index),
      paste0(
        "maxDaysAtRisk direct audit case must locate subject ", subject,
        " in canonical and ingested cohorts."
      )
    )
    long_offset <- as.integer(100000L + risk_window_start)
    canonical$available_follow_up_end_date[[canonical_index]] <-
      canonical$index_date[[canonical_index]] + long_offset
    cohorts$daysToCohortEnd[[cohort_index]] <- long_offset
    list(
      canonical = canonical,
      cohorts = cohorts,
      row_id = row_id,
      subject = subject,
      long_offset = long_offset,
      available_end =
        canonical$available_follow_up_end_date[[canonical_index]]
    )
  }
  too_long_r1 <- build_too_long_audit(base_result, 1L)
  direct_audit_expect_error(
    canonical = too_long_r1$canonical,
    cohort_method_data = make_fake_cmd(
      base_result, cohorts = too_long_r1$cohorts
    ),
    population = base_population_audit,
    risk_window_start = 1L,
    pattern = "exceeds maxDaysAtRisk 99999",
    message = "Direct audit at risk 1 must reject follow-up beyond maxDaysAtRisk.",
    mentions = c(
      "Canonical follow-up for subject 101",
      paste0("rowId ", format_scalar(too_long_r1$row_id)),
      "exceeds maxDaysAtRisk 99999 days after risk_window_start 1",
      paste0(
        "available_follow_up_end_date ",
        format(too_long_r1$available_end, "%Y-%m-%d")
      )
    )
  )
  too_long_r46 <- build_too_long_audit(on_treatment_46, 46L)
  direct_audit_expect_error(
    canonical = too_long_r46$canonical,
    cohort_method_data = make_fake_cmd(
      on_treatment_46, cohorts = too_long_r46$cohorts
    ),
    population = risk46_population_audit,
    risk_window_start = 46L,
    pattern = "exceeds maxDaysAtRisk 99999",
    message = "Direct audit at risk 46 must reject follow-up beyond maxDaysAtRisk.",
    mentions = c(
      "Canonical follow-up for subject 101",
      paste0("rowId ", format_scalar(too_long_r46$row_id)),
      "exceeds maxDaysAtRisk 99999 days after risk_window_start 46",
      paste0(
        "available_follow_up_end_date ",
        format(too_long_r46$available_end, "%Y-%m-%d")
      )
    )
  )
  assert_true(
    base_result$population$riskEnd[[changed_risk_end_index]] ==
      old_risk_end_r1 &&
      on_treatment_46$population$survivalTime[[changed_survival_index]] ==
        435 &&
      base_cohorts_audit$daysToCohortEnd[[cohort_mismatch_index]] ==
        old_cohort_days &&
      base_outcomes_audit$daysToEvent[[outcome_mismatch_index]] ==
        old_outcome_day,
    "Direct audit regression mutations must operate only on synthetic copies."
  )

  # Older databases without Stage 1 on-treatment tables must fail closed.
  old_drop_statements <- c(
    "DROP TABLE results.cohort_on_treatment",
    "DROP TABLE results.nsaid_on_treatment"
  )
  old_db <- fixture_copy("older-database", old_drop_statements)
  old_hash <- source_md5(old_db)
  old_snapshot <- read_source_snapshot(old_db)
  old_called <- new.env(parent = emptyenv())
  old_called$flag <- FALSE
  expect_study_error(
    db_path = old_db,
    callback = make_forbidden_callback(old_called),
    pattern = "on[-_ ]treatment|older|pre-stage|missing|regenerate|itt_365",
    message = paste0(
      "Default on_treatment mode must fail closed on an older database ",
      "without on-treatment tables."
    ),
    mentions = c(
      "cohort_on_treatment", "itt_365", "generate_simulated_cohorts.R"
    ),
    label = "Older database default on_treatment",
    arguments = list()
  )
  assert_true(
    !old_called$flag,
    "Older-database default failure must happen before the callback."
  )
  assert_source_unchanged(
    old_db, old_hash, old_snapshot, "Older database default on_treatment"
  )
  run_and_verify_study(
    db_path = old_db,
    derived = derived_itt,
    follow_up_mode = "itt_365",
    risk_window_start = 1L,
    label = "Older database explicit itt_365 risk 1",
    arguments = list(follow_up_mode = "itt_365", risk_window_start = 1L)
  )
  old_itt_46 <- run_and_verify_study(
    db_path = old_db,
    derived = derived_itt,
    follow_up_mode = "itt_365",
    risk_window_start = 46L,
    label = "Older database explicit itt_365 risk 46",
    arguments = list(follow_up_mode = "itt_365", risk_window_start = 46L)
  )
  assert_day46_semantics(
    old_itt_46, "itt_365", "Older database explicit itt_365 risk 46"
  )

  missing_nsaid_db <- fixture_copy(
    "missing-nsaid-on-treatment",
    "DROP TABLE results.nsaid_on_treatment"
  )
  missing_nsaid_hash <- source_md5(missing_nsaid_db)
  missing_nsaid_snapshot <- read_source_snapshot(missing_nsaid_db)
  missing_nsaid_called <- new.env(parent = emptyenv())
  missing_nsaid_called$flag <- FALSE
  expect_study_error(
    db_path = missing_nsaid_db,
    callback = make_forbidden_callback(missing_nsaid_called),
    pattern = "on[-_ ]treatment|older|pre-stage|missing|do not exist|itt_365",
    message = paste0(
      "Default on_treatment mode must fail closed when ",
      "results.nsaid_on_treatment is missing."
    ),
    mentions = c(
      "nsaid_on_treatment", "itt_365", "generate_simulated_cohorts.R"
    ),
    label = "Missing results.nsaid_on_treatment",
    arguments = list()
  )
  assert_true(
    !missing_nsaid_called$flag,
    "Missing on-treatment follow-up table must fail before callback."
  )
  assert_source_unchanged(
    missing_nsaid_db, missing_nsaid_hash, missing_nsaid_snapshot,
    "Missing results.nsaid_on_treatment"
  )

  # Direct staging fail-closed checks.
  direct_old_db <- fixture_copy(
    "direct-older-database", old_drop_statements, read_only = FALSE
  )
  direct_old_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE), dbdir = direct_old_db
  )
  direct_old_error <- tryCatch(
    capture_error(stage_nsaid_study_inputs(
      direct_old_con, follow_up_mode = "on_treatment"
    )),
    finally = DBI::dbDisconnect(direct_old_con, shutdown = TRUE)
  )
  assert_true(
    !is.null(direct_old_error) &&
      grepl(
        "on[-_ ]treatment|older|pre-stage|missing|itt_365",
        conditionMessage(direct_old_error),
        ignore.case = TRUE
      ),
    "Direct stage_nsaid_study_inputs() must fail closed on an older database."
  )
  for (token in c("on_treatment", "itt_365", "generate_simulated_cohorts.R")) {
    assert_true(
      grepl(
        tolower(token), tolower(conditionMessage(direct_old_error)),
        fixed = TRUE
      ),
      paste0(
        "Direct older-database error must mention ", token, "."
      )
    )
  }
  assert_true(
    !file.exists(paste0(direct_old_db, ".wal")) &&
      !any(grepl(
        "^dag_study_cdm|^results\\.dag_gi_bleed_outcome$",
        read_source_snapshot(direct_old_db)$tables
      )),
    "Direct older-database failure must not stage tables or leave a WAL."
  )

  direct_missing_nsaid_db <- fixture_copy(
    "direct-missing-nsaid-on-treatment",
    "DROP TABLE results.nsaid_on_treatment",
    read_only = FALSE
  )
  direct_missing_nsaid_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = direct_missing_nsaid_db
  )
  direct_missing_nsaid_error <- tryCatch(
    capture_error(stage_nsaid_study_inputs(
      direct_missing_nsaid_con, follow_up_mode = "on_treatment"
    )),
    finally = DBI::dbDisconnect(
      direct_missing_nsaid_con, shutdown = TRUE
    )
  )
  assert_true(
    !is.null(direct_missing_nsaid_error) &&
      grepl(
        "on[-_ ]treatment|older|pre-stage|missing|itt_365",
        conditionMessage(direct_missing_nsaid_error),
        ignore.case = TRUE
      ),
    "Direct stage must fail closed when results.nsaid_on_treatment is missing."
  )
  for (token in c(
      "nsaid_on_treatment", "itt_365", "generate_simulated_cohorts.R")) {
    assert_true(
      grepl(
        tolower(token), tolower(conditionMessage(direct_missing_nsaid_error)),
        fixed = TRUE
      ),
      paste0(
        "Direct missing-table error must mention ", token, "."
      )
    )
  }
  assert_true(
    !file.exists(paste0(direct_missing_nsaid_db, ".wal")) &&
      !any(grepl(
        "^dag_study_cdm|^results\\.dag_gi_bleed_outcome$",
        read_source_snapshot(direct_missing_nsaid_db)$tables
      )),
    "Direct missing-table failure must not stage tables or leave a WAL."
  )

  direct_db <- fixture_copy(
    "direct-missing-observation-period",
    "DROP TABLE main.observation_period",
    read_only = FALSE
  )
  direct_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = direct_db
  )
  direct_stage_error <- tryCatch(
    capture_error(stage_nsaid_study_inputs(direct_con)),
    finally = DBI::dbDisconnect(direct_con, shutdown = TRUE)
  )
  assert_true(
    !is.null(direct_stage_error) &&
      grepl(
        "observation_period",
        conditionMessage(direct_stage_error),
        ignore.case = TRUE
      ),
    "Staging must name the missing main.observation_period table."
  )
  assert_true(
    !file.exists(paste0(direct_db, ".wal")),
    "Direct staging failure must leave no WAL."
  )

  direct_missing_column_db <- fixture_copy(
    "direct-missing-observation-period-column",
    paste(
      "ALTER TABLE main.observation_period",
      "DROP COLUMN observation_period_end_date"
    ),
    read_only = FALSE
  )
  direct_missing_column_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = direct_missing_column_db
  )
  direct_missing_column_error <- tryCatch(
    capture_error(stage_nsaid_study_inputs(direct_missing_column_con)),
    finally = DBI::dbDisconnect(
      direct_missing_column_con, shutdown = TRUE
    )
  )
  assert_true(
    !is.null(direct_missing_column_error) &&
      grepl(
        "observation_period_end_date|missing|column",
        conditionMessage(direct_missing_column_error),
        ignore.case = TRUE
      ) &&
      grepl(
        "observation_period_end_date",
        conditionMessage(direct_missing_column_error),
        fixed = TRUE
      ),
    "Staging must name the missing main.observation_period_end_date column."
  )
  assert_true(
    !file.exists(paste0(direct_missing_column_db, ".wal")),
    "Direct missing-column failure must leave no WAL."
  )

  cohort_guard_cases <- list(
    list(
      name = "empty-itt-cohort",
      statements = "DELETE FROM results.cohort",
      mode = "itt_365",
      pattern = "empty|no prepared study index rows",
      mentions = c("results.cohort", "empty")
    ),
    list(
      name = "duplicate-itt-cohort",
      statements = paste(
        "INSERT INTO results.cohort SELECT * FROM results.cohort",
        "WHERE subject_id = 101"
      ),
      mode = "itt_365",
      pattern = "duplicate|each subject must appear exactly once",
      mentions = c("results.cohort", "duplicate", "101")
    ),
    list(
      name = "empty-on-treatment-cohort",
      statements = "DELETE FROM results.cohort_on_treatment",
      mode = "on_treatment",
      pattern = "empty|no prepared study index rows",
      mentions = c("results.cohort_on_treatment", "empty")
    ),
    list(
      name = "duplicate-on-treatment-cohort",
      statements = paste(
        "INSERT INTO results.cohort_on_treatment",
        "SELECT * FROM results.cohort_on_treatment",
        "WHERE subject_id = 101"
      ),
      mode = "on_treatment",
      pattern = "duplicate|each subject must appear exactly once",
      mentions = c("results.cohort_on_treatment", "duplicate", "101")
    )
  )
  for (guard_case in cohort_guard_cases) {
    guard_name <- paste0("direct-", guard_case$name)
    guard_db <- fixture_copy(
      guard_name, guard_case$statements, read_only = FALSE
    )
    guard_con <- DBI::dbConnect(
      drv = duckdb::duckdb(shared_home = FALSE), dbdir = guard_db
    )
    tryCatch(
      expect_error_matching(
        stage_nsaid_study_inputs(
          guard_con, follow_up_mode = guard_case$mode
        ),
        guard_case$pattern,
        paste0(
          "Direct staging must reject ", guard_case$name,
          " before creating staged tables."
        ),
        guard_case$mentions
      ),
      finally = DBI::dbDisconnect(guard_con, shutdown = TRUE)
    )
    assert_true(
      !file.exists(paste0(guard_db, ".wal")) &&
        !any(grepl(
          "^dag_study_cdm|^results\\.dag_gi_bleed_outcome$",
          read_source_snapshot(guard_db)$tables
        )),
      paste0(
        guard_name,
        ": rejected prepared cohort table must not stage tables or leave a WAL."
      )
    )
  }

  direct_invalid_mode_db <- fixture_copy(
    "direct-invalid-mode", read_only = FALSE
  )
  direct_invalid_mode_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = direct_invalid_mode_db
  )
  direct_invalid_mode_error <- tryCatch(
    capture_error(stage_nsaid_study_inputs(
      direct_invalid_mode_con, follow_up_mode = "on"
    )),
    finally = DBI::dbDisconnect(
      direct_invalid_mode_con, shutdown = TRUE
    )
  )
  assert_true(
    !is.null(direct_invalid_mode_error) &&
      grepl(
        "follow_up_mode|on_treatment|itt_365|invalid",
        conditionMessage(direct_invalid_mode_error),
        ignore.case = TRUE
      ),
    "Direct staging must reject partial follow_up_mode values without matching."
  )
  assert_true(
    !file.exists(paste0(direct_invalid_mode_db, ".wal")) &&
      !any(grepl(
        "^dag_study_cdm|^results\\.dag_gi_bleed_outcome$",
        read_source_snapshot(direct_invalid_mode_db)$tables
      )),
    "Direct invalid-mode rejection must not stage tables."
  )

  closed_db <- fixture_copy(
    "direct-closed-connection", read_only = FALSE
  )
  closed_con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE), dbdir = closed_db
  )
  DBI::dbDisconnect(closed_con, shutdown = TRUE)
  expect_error_matching(
    stage_nsaid_study_inputs(closed_con),
    "connection|open|valid",
    "A closed staging connection must be rejected."
  )

  # SQL corruption, schema/type, spell and collision guards for both modes.
  for (mode in c("itt_365", "on_treatment")) {
    mode_cases <- invalid_corruption_cases(mode)
    for (case in mode_cases) {
      case_name <- paste0(mode, "-", case$name)
      case_db <- fixture_copy(case_name, case$statements)
      hash_before <- source_md5(case_db)
      snapshot_before <- read_source_snapshot(case_db)
      called <- new.env(parent = emptyenv())
      called$flag <- FALSE
      observed <- expect_study_error(
        db_path = case_db,
        callback = make_forbidden_callback(called),
        pattern = case$pattern,
        message = paste0(
          "Invalid ", mode, " case '", case$name, "' must fail closed."
        ),
        mentions = case$mentions,
        label = case_name,
        arguments = list(
          follow_up_mode = mode, risk_window_start = 1L
        )
      )
      if (!is.null(case$forbid_pattern)) {
        assert_true(
          !grepl(case$forbid_pattern, observed, ignore.case = TRUE),
          paste0(
            case_name,
            ": original error must not be translated into missing-table ",
            "compatibility guidance; observed: ", observed
          )
        )
      }
      assert_true(
        !called$flag,
        paste0(case_name, ": callback must not run for invalid input.")
      )
      assert_true(
        identical(source_md5(case_db), hash_before) &&
          identical(read_source_snapshot(case_db), snapshot_before) &&
          !file.exists(paste0(case_db, ".wal")),
        paste0(
          case_name,
          ": source database bytes, tables and WAL state must remain unchanged."
        )
      )
    }
  }

  # Invalid arguments must be rejected before checking or copying db_path.
  never_created_db <- file.path(scratch_root, "never-created-source.duckdb")
  invalid_argument_cases <- list(
    list(
      name = "non-function-run",
      arguments = list(run = "not a function"),
      pattern = "run|function"
    ),
    list(
      name = "null-run",
      arguments = list(run = NULL),
      pattern = "run|function"
    )
  )
  for (invalid_mode in list(
      "on", "invalid", NA, 1L, c("on_treatment", "itt_365", "extra"))) {
    invalid_argument_cases[[length(invalid_argument_cases) + 1L]] <- list(
      name = paste0("invalid-mode-", paste(deparse(invalid_mode), collapse = "")),
      arguments = list(follow_up_mode = invalid_mode),
      pattern = "follow_up_mode|on_treatment|itt_365|invalid"
    )
  }
  for (invalid_risk in list(
      0L, -5L, 1.5, NA, "46", Inf, NULL, c(1L, 46L))) {
    invalid_argument_cases[[length(invalid_argument_cases) + 1L]] <- list(
      name = paste0(
        "invalid-risk-", paste(deparse(invalid_risk), collapse = "")
      ),
      arguments = list(risk_window_start = invalid_risk),
      pattern = "risk_window_start|positive|integer|whole|finite|>= ?1"
    )
  }
  for (invalid_extra in list(list(), "bad", list(1L))) {
    invalid_argument_cases[[length(invalid_argument_cases) + 1L]] <- list(
      name = paste0(
        "invalid-extra-",
        substr(paste(deparse(invalid_extra), collapse = ""), 1L, 30L)
      ),
      arguments = list(extra_covariate_settings = invalid_extra),
      pattern = "extra_covariate_settings|covariateSettings|covariate|settings"
    )
  }
  for (case in invalid_argument_cases) {
    called <- new.env(parent = emptyenv())
    called$flag <- FALSE
    expect_study_error(
      db_path = never_created_db,
      callback = make_forbidden_callback(called),
      pattern = case$pattern,
      message = paste0(
        "Invalid argument case '", case$name,
        "' must be rejected before copying db_path."
      ),
      label = case$name,
      arguments = case$arguments
    )
    assert_true(
      !called$flag && !file.exists(never_created_db) &&
        !file.exists(paste0(never_created_db, ".wal")),
      paste0(
        case$name,
        ": argument validation must not call callback or touch db_path."
      )
    )
  }

  # Callback errors that resemble Stage 2 missing-table text must propagate
  # unchanged rather than being rewritten as older-database guidance.
  propagation_db <- fixture_copy("callback-missing-table-like-error")
  propagation_hash <- source_md5(propagation_db)
  propagation_snapshot <- read_source_snapshot(propagation_db)
  propagation_capture <- new.env(parent = emptyenv())
  propagation_message <- paste0(
    "Required input table(s) are missing (do not exist): ",
    "results.cohort_on_treatment."
  )
  propagation_observed <- expect_study_error(
    db_path = propagation_db,
    callback = function(study) {
      record_study_resources(
        propagation_capture, study,
        "Callback missing-table-like error propagation"
      )
      stop(propagation_message, call. = FALSE)
    },
    pattern = "Required input table|results.cohort_on_treatment|missing",
    message = paste0(
      "A callback error resembling a missing results.cohort_on_treatment ",
      "table must propagate unchanged."
    ),
    mentions = c("results.cohort_on_treatment"),
    label = "Callback missing-table-like error propagation",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  assert_true(
    identical(propagation_observed, propagation_message) &&
      !grepl("itt_365", propagation_observed, fixed = TRUE),
    paste0(
      "Callback missing-table-like error must propagate verbatim without ",
      "older-database translation; observed: ", propagation_observed
    )
  )
  assert_callback_closed(
    propagation_capture, "Callback missing-table-like error propagation"
  )
  assert_source_unchanged(
    propagation_db, propagation_hash, propagation_snapshot,
    "Callback missing-table-like error propagation"
  )

  # Callback failure must close data and preserve source/scratch/options.
  failure_db <- fixture_copy("callback-failure")
  failure_hash <- source_md5(failure_db)
  failure_snapshot <- read_source_snapshot(failure_db)
  failure_capture <- new.env(parent = emptyenv())
  failure_capture$flag <- FALSE
  expect_study_error(
    db_path = failure_db,
    callback = function(study) {
      record_study_resources(failure_capture, study, "Callback failure")
      assert_true(
        isTRUE(Andromeda::isValidAndromeda(study$cohort_method_data)) &&
          length(study) == length(study_contract_fields),
        paste0(
          "Failing callback must receive the live 18-field study payload."
        )
      )
      failure_capture$flag <- TRUE
      stop("intentional study callback failure")
    },
    pattern = "intentional study callback failure",
    message = "Callback errors must propagate after cleanup.",
    label = "Callback failure",
    arguments = list(follow_up_mode = "on_treatment", risk_window_start = 1L)
  )
  assert_true(
    failure_capture$flag,
    "Failing callback must have been invoked before its intentional error."
  )
  assert_callback_closed(failure_capture, "Callback failure")
  assert_source_unchanged(
    failure_db, failure_hash, failure_snapshot, "Callback failure"
  )

  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_nsaid_study_population_checks()
  cat("NSAID study population checks passed.\n")
}
