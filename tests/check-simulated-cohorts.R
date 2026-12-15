#!/usr/bin/env Rscript
#
# Independent acceptance checks for the recorded-cohort generator.
# Run from the restored project root with:
#   Rscript tests/check-simulated-cohorts.R

source("scripts/generate_simulated_cohorts.R")

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

expect_error <- function(expression, pattern, message) {
  error <- tryCatch(
    {
      force(expression)
      NULL
    },
    error = function(condition) condition
  )
  if (is.null(error)) {
    stop(message, call. = FALSE)
  }
  if (!grepl(pattern, conditionMessage(error))) {
    stop(
      paste0(
        message,
        " Observed error: ",
        conditionMessage(error)
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

assert_numeric_equal <- function(actual, expected, message) {
  if (!isTRUE(all.equal(actual, expected, tolerance = 1e-12))) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

assert_dates_equal <- function(actual, expected, message) {
  actual_date <- as.Date(actual)
  expected_date <- as.Date(expected)
  if (!identical(actual_date, expected_date)) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

calendar_start <- as.Date("2018-01-01")
calendar_end <- as.Date("2024-01-01")
base_date <- as.Date("2020-06-01")
long_observation_start <- as.Date("2015-01-01")
long_observation_end <- as.Date("2025-01-01")
default_birth_date <- as.Date("1980-01-01")

date_text <- function(value) {
  format(value, "%Y-%m-%d")
}

new_fixture_connection <- function() {
  con <- DBI::dbConnect(
    drv = duckdb::duckdb(shared_home = FALSE),
    dbdir = ":memory:"
  )
  DBI::dbExecute(
    conn = con,
    statement = "CREATE SCHEMA results"
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.person (
      person_id BIGINT NOT NULL,
      gender_concept_id INTEGER,
      birth_datetime TIMESTAMP
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.observation_period (
      person_id BIGINT NOT NULL,
      observation_period_start_date DATE NOT NULL,
      observation_period_end_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.condition_occurrence (
      person_id BIGINT NOT NULL,
      condition_concept_id INTEGER NOT NULL,
      condition_start_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.drug_exposure (
      person_id BIGINT NOT NULL,
      drug_concept_id INTEGER NOT NULL,
      drug_exposure_start_date DATE NOT NULL,
      drug_exposure_end_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.drug_strength (
      drug_concept_id INTEGER NOT NULL,
      ingredient_concept_id INTEGER NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.concept_ancestor (
      ancestor_concept_id INTEGER NOT NULL,
      descendant_concept_id INTEGER NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE main.death (
      person_id BIGINT NOT NULL,
      death_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE results.cohort (
      cohort_definition_id BIGINT NOT NULL,
      subject_id BIGINT NOT NULL,
      cohort_start_date DATE NOT NULL,
      cohort_end_date DATE NOT NULL
    )
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
    CREATE TABLE results.cohort_definition (
      cohort_definition_id BIGINT NOT NULL,
      cohort_definition_name VARCHAR NOT NULL,
      cohort_definition_description VARCHAR,
      definition_type_concept_id INTEGER NOT NULL,
      cohort_definition_syntax VARCHAR,
      subject_concept_id INTEGER NOT NULL,
      cohort_initiation_date DATE
    )
    "
  )
  con
}

add_person <- function(con, person_id, gender_concept_id = 8532L,
                       birth_date = default_birth_date) {
  birth_text <- paste0(date_text(birth_date), " 00:00:00")
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.person (
        person_id,
        gender_concept_id,
        birth_datetime
      )
      VALUES (?, ?, CAST(? AS TIMESTAMP))
    ",
    params = list(
      as.integer(person_id),
      as.integer(gender_concept_id),
      birth_text
    )
  )
  invisible(NULL)
}

add_observation_period <- function(con, person_id, start_date, end_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.observation_period (
        person_id,
        observation_period_start_date,
        observation_period_end_date
      )
      VALUES (?, CAST(? AS DATE), CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      date_text(start_date),
      date_text(end_date)
    )
  )
  invisible(NULL)
}

add_condition <- function(con, person_id, concept_id, condition_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.condition_occurrence (
        person_id,
        condition_concept_id,
        condition_start_date
      )
      VALUES (?, ?, CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      as.integer(concept_id),
      date_text(condition_date)
    )
  )
  invisible(NULL)
}

add_drug <- function(con, person_id, drug_concept_id, start_date,
                     end_date = start_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.drug_exposure (
        person_id,
        drug_concept_id,
        drug_exposure_start_date,
        drug_exposure_end_date
      )
      VALUES (?, ?, CAST(? AS DATE), CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      as.integer(drug_concept_id),
      date_text(start_date),
      date_text(end_date)
    )
  )
  invisible(NULL)
}

add_death <- function(con, person_id, death_date) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.death (person_id, death_date)
      VALUES (?, CAST(? AS DATE))
    ",
    params = list(
      as.integer(person_id),
      date_text(death_date)
    )
  )
  invisible(NULL)
}

add_vocab_anchors <- function(con) {
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.drug_strength (
        drug_concept_id,
        ingredient_concept_id
      )
      VALUES
        (19029025, 1118084),
        (40162359, 1124300),
        (19019273, 1115008)
    "
  )
  DBI::dbExecute(
    conn = con,
    statement = "
      INSERT INTO main.concept_ancestor (
        ancestor_concept_id,
        descendant_concept_id
      )
      VALUES
        (1118084, 19029025),
        (1177480, 19019072)
    "
  )
  invisible(NULL)
}

add_standard_person <- function(con, person_id, drug_concept_id,
                                index_date = base_date,
                                birth_date = default_birth_date,
                                gender_concept_id = 8532L,
                                observation_start = long_observation_start,
                                observation_end = long_observation_end,
                                oa_date = index_date - 10L,
                                drug_end_date = index_date) {
  add_person(
    con = con,
    person_id = person_id,
    gender_concept_id = gender_concept_id,
    birth_date = birth_date
  )
  add_observation_period(
    con = con,
    person_id = person_id,
    start_date = observation_start,
    end_date = observation_end
  )
  add_condition(
    con = con,
    person_id = person_id,
    concept_id = 80180L,
    condition_date = oa_date
  )
  add_drug(
    con = con,
    person_id = person_id,
    drug_concept_id = drug_concept_id,
    start_date = index_date,
    end_date = drug_end_date
  )
  invisible(NULL)
}

expected_row <- function(
    person_id,
    cohort_definition_id,
    arm,
    index_date,
    birth_date = default_birth_date,
    gender_concept_id = 8532L,
    observation_end_date = long_observation_end,
    recorded_death_date = as.Date(NA),
    available_follow_up_end_date = index_date + 365L,
    recorded_gi_bleed_date = as.Date(NA),
    follow_up_status = "completed_without_recorded_event",
    prior_peptic_ulcer = FALSE,
    prior_gi_bleed = FALSE,
    prior_hypertension = FALSE,
    prior_cad = FALSE) {
  age_years <- as.numeric(
    as.Date(index_date) - as.Date(birth_date)
  ) / 365.25
  data.frame(
    person_id = as.integer(person_id),
    cohort_definition_id = as.integer(cohort_definition_id),
    arm = as.character(arm),
    index_date = as.Date(index_date),
    age_years = as.numeric(age_years),
    gender_concept_id = as.integer(gender_concept_id),
    observation_end_date = as.Date(observation_end_date),
    recorded_death_date = as.Date(recorded_death_date),
    available_follow_up_end_date = as.Date(
      available_follow_up_end_date
    ),
    recorded_gi_bleed_date = as.Date(recorded_gi_bleed_date),
    follow_up_status = as.character(follow_up_status),
    prior_peptic_ulcer = as.logical(prior_peptic_ulcer),
    prior_gi_bleed = as.logical(prior_gi_bleed),
    prior_hypertension = as.logical(prior_hypertension),
    prior_cad = as.logical(prior_cad),
    stringsAsFactors = FALSE
  )
}

build_comprehensive_fixture <- function() {
  con <- new_fixture_connection()
  add_vocab_anchors(con)

  # Direct ingredient, mapped products, duplicate same-arm and dual-arm starts.
  add_standard_person(con, 1L, 1118084L)
  add_standard_person(con, 2L, 1124300L)
  add_standard_person(con, 3L, 19029025L)
  add_standard_person(
    con = con,
    person_id = 4L,
    drug_concept_id = 19019072L,
    gender_concept_id = 8507L
  )
  add_standard_person(con, 5L, 1124300L)
  add_drug(con, 5L, 1124300L, base_date, base_date)
  add_drug(con, 5L, 1115008L, base_date, base_date)
  add_standard_person(con, 6L, 1118084L)
  add_drug(con, 6L, 1124300L, base_date, base_date)

  # First candidate is ineligible (OA on index day); second one is eligible.
  add_standard_person(
    con = con,
    person_id = 7L,
    drug_concept_id = 1118084L,
    index_date = base_date,
    oa_date = base_date
  )
  add_drug(
    con = con,
    person_id = 7L,
    drug_concept_id = 1124300L,
    start_date = base_date + 400L,
    end_date = base_date + 400L
  )

  # Washout boundaries and an exposure restricted to an ineligible candidate.
  add_standard_person(con, 8L, 1124300L)
  add_drug(
    con = con,
    person_id = 8L,
    drug_concept_id = 1118084L,
    start_date = base_date - 400L,
    end_date = base_date - 365L
  )
  add_standard_person(con, 9L, 1124300L)
  add_drug(
    con = con,
    person_id = 9L,
    drug_concept_id = 1118084L,
    start_date = base_date - 400L,
    end_date = base_date - 366L
  )
  add_standard_person(con, 10L, 1124300L)
  add_drug(
    con = con,
    person_id = 10L,
    drug_concept_id = 1118084L,
    start_date = as.Date("2017-12-20"),
    end_date = as.Date("2020-01-01")
  )

  # Exact baseline-history lookback boundaries and prior bleeding coexistence.
  add_standard_person(con, 11L, 1118084L)
  add_condition(con, 11L, 4027663L, base_date - 365L)
  add_condition(con, 11L, 192671L, base_date - 1L)
  add_condition(con, 11L, 320128L, base_date - 365L)
  add_condition(con, 11L, 317576L, base_date - 1L)
  add_standard_person(con, 12L, 1118084L)
  add_condition(con, 12L, 4027663L, base_date - 366L)
  add_condition(con, 12L, 192671L, base_date)
  add_condition(con, 12L, 320128L, base_date - 366L)
  add_condition(con, 12L, 317576L, base_date)

  # Administrative index boundaries and age/OA cutoffs.
  add_standard_person(
    con = con,
    person_id = 13L,
    drug_concept_id = 1118084L,
    index_date = calendar_start
  )
  add_standard_person(
    con = con,
    person_id = 14L,
    drug_concept_id = 1118084L,
    index_date = calendar_end - 365L,
    gender_concept_id = 0L
  )
  add_standard_person(
    con = con,
    person_id = 15L,
    drug_concept_id = 1118084L,
    index_date = calendar_end - 365L + 1L
  )
  add_standard_person(
    con = con,
    person_id = 18L,
    drug_concept_id = 1118084L,
    birth_date = as.Date("2002-06-02")
  )
  add_standard_person(
    con = con,
    person_id = 19L,
    drug_concept_id = 1118084L,
    birth_date = as.Date("2002-06-01")
  )
  add_standard_person(
    con = con,
    person_id = 20L,
    drug_concept_id = 1118084L,
    oa_date = base_date
  )

  # Continuous observation spells: overlap and adjacency versus a one-day gap.
  add_person(con, 16L)
  add_observation_period(
    con, 16L, long_observation_start, as.Date("2019-12-31")
  )
  add_observation_period(
    con, 16L, as.Date("2020-01-01"), as.Date("2020-03-01")
  )
  add_observation_period(
    con, 16L, as.Date("2020-02-15"), as.Date("2020-06-30")
  )
  add_observation_period(
    con, 16L, as.Date("2020-07-01"), long_observation_end
  )
  add_condition(con, 16L, 80180L, base_date - 10L)
  add_drug(con, 16L, 1118084L, base_date, base_date)

  add_person(con, 17L)
  add_observation_period(
    con, 17L, long_observation_start, as.Date("2019-12-31")
  )
  add_observation_period(
    con, 17L, as.Date("2020-01-02"), long_observation_end
  )
  add_condition(con, 17L, 80180L, base_date - 10L)
  add_drug(con, 17L, 1118084L, base_date, base_date)

  # Follow-up endpoint dating, death truncation, and observation loss.
  add_standard_person(con, 21L, 1118084L)
  add_condition(con, 21L, 192671L, base_date)
  add_standard_person(con, 22L, 1124300L)
  add_condition(con, 22L, 192671L, base_date + 1L)
  add_condition(con, 22L, 192671L, base_date + 1L)
  add_condition(con, 22L, 192671L, base_date + 3L)
  add_standard_person(con, 23L, 1118084L)
  add_condition(con, 23L, 192671L, base_date + 365L)
  add_standard_person(con, 24L, 1124300L)
  add_condition(con, 24L, 192671L, base_date + 366L)

  add_standard_person(con, 26L, 1118084L)
  add_death(con, 26L, base_date + 50L)
  add_condition(con, 26L, 192671L, base_date + 50L)
  add_standard_person(con, 27L, 1124300L)
  add_death(con, 27L, base_date)
  add_condition(con, 27L, 192671L, base_date + 10L)
  add_standard_person(
    con = con,
    person_id = 28L,
    drug_concept_id = 1118084L,
    observation_end = base_date + 100L
  )
  add_condition(con, 28L, 192671L, base_date + 101L)
  add_standard_person(
    con = con,
    person_id = 29L,
    drug_concept_id = 1124300L,
    observation_end = base_date + 100L
  )
  add_condition(con, 29L, 192671L, base_date + 100L)
  add_standard_person(con, 30L, 1118084L)
  add_death(con, 30L, base_date + 200L)
  add_standard_person(con, 31L, 1124300L)
  add_death(con, 31L, base_date + 400L)

  con
}

expected_comprehensive_rows <- function() {
  rows <- list(
    expected_row(1L, 1L, "celecoxib", base_date),
    expected_row(2L, 2L, "non_selective_nsaid", base_date),
    expected_row(3L, 1L, "celecoxib", base_date),
    expected_row(4L, 2L, "non_selective_nsaid", base_date,
                 gender_concept_id = 8507L),
    expected_row(5L, 2L, "non_selective_nsaid", base_date),
    expected_row(7L, 2L, "non_selective_nsaid", base_date + 400L),
    expected_row(9L, 2L, "non_selective_nsaid", base_date),
    expected_row(11L, 1L, "celecoxib", base_date,
                 prior_peptic_ulcer = TRUE,
                 prior_gi_bleed = TRUE,
                 prior_hypertension = TRUE,
                 prior_cad = TRUE),
    expected_row(12L, 1L, "celecoxib", base_date),
    expected_row(13L, 1L, "celecoxib", calendar_start),
    expected_row(14L, 1L, "celecoxib", calendar_end - 365L,
                 gender_concept_id = 0L),
    expected_row(16L, 1L, "celecoxib", base_date),
    expected_row(19L, 1L, "celecoxib", base_date,
                 birth_date = as.Date("2002-06-01")),
    expected_row(21L, 1L, "celecoxib", base_date),
    expected_row(22L, 2L, "non_selective_nsaid", base_date,
                 recorded_gi_bleed_date = base_date + 1L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(23L, 1L, "celecoxib", base_date,
                 recorded_gi_bleed_date = base_date + 365L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(24L, 2L, "non_selective_nsaid", base_date),
    expected_row(26L, 1L, "celecoxib", base_date,
                 recorded_death_date = base_date + 50L,
                 available_follow_up_end_date = base_date + 50L,
                 recorded_gi_bleed_date = base_date + 50L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(27L, 2L, "non_selective_nsaid", base_date,
                 recorded_death_date = base_date,
                 available_follow_up_end_date = base_date,
                 follow_up_status = "recorded_death_without_bleed"),
    expected_row(28L, 1L, "celecoxib", base_date,
                 observation_end_date = base_date + 100L,
                 available_follow_up_end_date = base_date + 100L,
                 follow_up_status =
                   "observation_ended_without_recorded_event"),
    expected_row(29L, 2L, "non_selective_nsaid", base_date,
                 observation_end_date = base_date + 100L,
                 available_follow_up_end_date = base_date + 100L,
                 recorded_gi_bleed_date = base_date + 100L,
                 follow_up_status = "recorded_gi_bleed"),
    expected_row(30L, 1L, "celecoxib", base_date,
                 recorded_death_date = base_date + 200L,
                 available_follow_up_end_date = base_date + 200L,
                 follow_up_status = "recorded_death_without_bleed"),
    expected_row(31L, 2L, "non_selective_nsaid", base_date,
                 recorded_death_date = base_date + 400L)
  )
  expected <- dplyr::bind_rows(rows)
  expected <- expected[order(expected$person_id), , drop = FALSE]
  rownames(expected) <- NULL
  expected
}

expected_summary_from_rows <- function(expected, source_persons,
                                       spec_sha256) {
  group_names <- c("celecoxib", "non_selective_nsaid", "overall")
  rows <- lapply(
    group_names,
    function(group_name) {
      group_data <- if (group_name == "overall") {
        expected
      } else {
        expected[expected$arm == group_name, , drop = FALSE]
      }
      n <- nrow(group_data)
      n_female <- sum(
        group_data$gender_concept_id %in% 8532L
      )
      n_known_sex <- sum(
        group_data$gender_concept_id %in% c(8532L, 8507L)
      )
      n_recorded_gi_bleed <- sum(
        group_data$follow_up_status == "recorded_gi_bleed"
      )
      follow_up_days <- as.numeric(
        group_data$available_follow_up_end_date - group_data$index_date
      )
      data.frame(
        arm = group_name,
        spec_sha256 = spec_sha256,
        source_persons = as.integer(source_persons),
        n_eligible = as.integer(n),
        mean_age_years = if (n > 0L) {
          mean(group_data$age_years)
        } else {
          NA_real_
        },
        sd_age_years = if (n >= 2L) {
          stats::sd(group_data$age_years)
        } else {
          NA_real_
        },
        n_female = as.integer(n_female),
        n_known_sex = as.integer(n_known_sex),
        pct_female = if (n_known_sex > 0L) {
          100 * n_female / n_known_sex
        } else {
          NA_real_
        },
        n_prior_peptic_ulcer = as.integer(
          sum(group_data$prior_peptic_ulcer)
        ),
        n_prior_gi_bleed = as.integer(
          sum(group_data$prior_gi_bleed)
        ),
        n_prior_hypertension = as.integer(
          sum(group_data$prior_hypertension)
        ),
        n_prior_cad = as.integer(
          sum(group_data$prior_cad)
        ),
        n_recorded_gi_bleed = as.integer(n_recorded_gi_bleed),
        pct_recorded_gi_bleed = if (n > 0L) {
          100 * n_recorded_gi_bleed / n
        } else {
          NA_real_
        },
        n_recorded_death_without_bleed = as.integer(sum(
          group_data$follow_up_status == "recorded_death_without_bleed"
        )),
        n_observation_ended_without_recorded_event = as.integer(sum(
          group_data$follow_up_status ==
            "observation_ended_without_recorded_event"
        )),
        n_completed_without_recorded_event = as.integer(sum(
          group_data$follow_up_status == "completed_without_recorded_event"
        )),
        median_available_follow_up_days = if (n > 0L) {
          stats::median(follow_up_days)
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    }
  )
  dplyr::bind_rows(rows)
}

# ---------------------------------------------------------------------------
# Sourcing the script exposes functions without running generation
# ---------------------------------------------------------------------------
assert_true(
  is.function(run_simulation) &&
    is.function(build_recorded_cohorts) &&
    is.function(summarise_recorded_cohorts),
  "Sourcing the script must expose the simulation entry points."
)

# ---------------------------------------------------------------------------
# Hand-checked cohort fixture covering mapping, eligibility and endpoints
# ---------------------------------------------------------------------------
con <- build_comprehensive_fixture()
on.exit(
  {
    if (DBI::dbIsValid(con)) {
      DBI::dbDisconnect(con, shutdown = TRUE)
    }
  },
  add = TRUE
)

build_result <- build_recorded_cohorts(
  con = con,
  calendar_start = calendar_start,
  calendar_end = calendar_end
)
assert_true(
  is.null(build_result),
  "build_recorded_cohorts() must return invisibly NULL."
)
expected <- expected_comprehensive_rows()
actual <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.nsaid_follow_up
    ORDER BY person_id
  "
)

assert_true(
  nrow(actual) == nrow(expected),
  paste0(
    "Expected ", nrow(expected), " recorded cohort rows; got ",
    nrow(actual), "."
  )
)
assert_true(
  identical(as.integer(actual$person_id), expected$person_id),
  "Selected person identifiers do not match the fixture expectation."
)
assert_true(
  identical(
    as.integer(actual$cohort_definition_id),
    expected$cohort_definition_id
  ),
  "Selected cohort identifiers do not match the fixture expectation."
)
assert_true(
  identical(as.character(actual$arm), expected$arm),
  "Selected arms do not match the fixture expectation."
)
assert_dates_equal(
  actual$index_date,
  expected$index_date,
  "Selected index dates do not match the fixture expectation."
)
assert_numeric_equal(
  actual$age_years,
  expected$age_years,
  "Selected ages do not match the fixture expectation."
)
assert_true(
  identical(
    as.integer(actual$gender_concept_id),
    expected$gender_concept_id
  ),
  "Selected gender values do not match the fixture expectation."
)
assert_dates_equal(
  actual$observation_end_date,
  expected$observation_end_date,
  "Selected observation end dates do not match the fixture expectation."
)
assert_dates_equal(
  actual$recorded_death_date,
  expected$recorded_death_date,
  "Recorded death dates do not match the fixture expectation."
)
assert_dates_equal(
  actual$available_follow_up_end_date,
  expected$available_follow_up_end_date,
  "Available follow-up end dates do not match the fixture expectation."
)
assert_dates_equal(
  actual$recorded_gi_bleed_date,
  expected$recorded_gi_bleed_date,
  "Recorded GI bleed dates do not match the fixture expectation."
)
assert_true(
  identical(
    as.character(actual$follow_up_status),
    expected$follow_up_status
  ),
  "Follow-up statuses do not match the fixture expectation."
)
for (flag in c(
  "prior_peptic_ulcer",
  "prior_gi_bleed",
  "prior_hypertension",
  "prior_cad"
)) {
  assert_true(
    identical(as.logical(actual[[flag]]), expected[[flag]]),
    paste0("Baseline history flag does not match: ", flag, ".")
  )
}

cohort_actual <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.cohort
    ORDER BY subject_id
  "
)
assert_true(
  nrow(cohort_actual) == nrow(expected),
  "results.cohort must have one row per selected person."
)
assert_true(
  identical(
    as.integer(cohort_actual$cohort_definition_id),
    expected$cohort_definition_id
  ) &&
    identical(
      as.integer(cohort_actual$subject_id),
      expected$person_id
    ),
  "results.cohort identifiers must match the follow-up rows."
)
assert_dates_equal(
  cohort_actual$cohort_start_date,
  expected$index_date,
  "results.cohort start dates must match index dates."
)
assert_dates_equal(
  cohort_actual$cohort_end_date,
  expected$available_follow_up_end_date,
  "results.cohort end dates must match available follow-up end dates."
)

definitions <- DBI::dbGetQuery(
  conn = con,
  statement = "
    SELECT *
    FROM results.cohort_definition
    ORDER BY cohort_definition_id
  "
)
assert_true(
  nrow(definitions) == 2L &&
    identical(
      as.integer(definitions$cohort_definition_id),
      c(1L, 2L)
    ) &&
    identical(
      as.character(definitions$cohort_definition_name),
      c("Celecoxib initiators", "Non-selective NSAID initiators")
    ),
  "The two recorded cohort definitions must be present."
)
assert_true(
  all(grepl(
    "scripts/generate_simulated_cohorts.R",
    definitions$cohort_definition_description,
    fixed = TRUE
  )) &&
    all(definitions$definition_type_concept_id == 0L) &&
    all(is.na(definitions$cohort_definition_syntax)) &&
    all(definitions$subject_concept_id == 0L) &&
    all(is.na(definitions$cohort_initiation_date)),
  "Cohort definition metadata fields must match the protocol."
)

# ---------------------------------------------------------------------------
# Pooled summary against the comprehensive fixture
# ---------------------------------------------------------------------------
summary_actual <- summarise_recorded_cohorts(
  con = con,
  source_persons = 35,
  spec_sha256 = "comprehensive-spec-sha"
)
summary_expected <- expected_summary_from_rows(
  expected = expected,
  source_persons = 35,
  spec_sha256 = "comprehensive-spec-sha"
)
assert_true(
  identical(names(summary_actual), names(summary_expected)),
  "Summary columns are not in the documented order."
)
assert_true(
  identical(as.character(summary_actual$arm), summary_expected$arm),
  "Summary rows are not in celecoxib, non_selective_nsaid, overall order."
)
assert_true(
  identical(summary_actual$spec_sha256, summary_expected$spec_sha256) &&
    identical(
      summary_actual$source_persons,
      summary_expected$source_persons
    ),
  "Summary labels and source counts must repeat on each row."
)
integer_columns <- c(
  "source_persons",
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
  "n_completed_without_recorded_event"
)
for (column_name in integer_columns) {
  assert_true(
    identical(
      as.integer(summary_actual[[column_name]]),
      as.integer(summary_expected[[column_name]])
    ),
    paste0("Summary count column mismatch: ", column_name, ".")
  )
}
continuous_columns <- c(
  "mean_age_years",
  "sd_age_years",
  "pct_female",
  "pct_recorded_gi_bleed",
  "median_available_follow_up_days"
)
for (column_name in continuous_columns) {
  assert_numeric_equal(
    summary_actual[[column_name]],
    summary_expected[[column_name]],
    paste0("Summary continuous column mismatch: ", column_name, ".")
  )
}

# ---------------------------------------------------------------------------
# Empty arm, nonempty zero-event arm, and CSV blank/zero encoding
# ---------------------------------------------------------------------------
zero_event_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(zero_event_con)) {
      DBI::dbDisconnect(zero_event_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(zero_event_con)
add_standard_person(
  con = zero_event_con,
  person_id = 101L,
  drug_concept_id = 1118084L,
  birth_date = as.Date("1990-01-01")
)
build_recorded_cohorts(
  con = zero_event_con,
  calendar_start = calendar_start,
  calendar_end = calendar_end
)
small_summary <- summarise_recorded_cohorts(
  con = zero_event_con,
  source_persons = 3,
  spec_sha256 = "exact-spec-sha"
)
small_age <- as.numeric(
  base_date - as.Date("1990-01-01")
) / 365.25
small_expected <- data.frame(
  arm = c("celecoxib", "non_selective_nsaid", "overall"),
  spec_sha256 = rep("exact-spec-sha", 3L),
  source_persons = rep(3L, 3L),
  n_eligible = c(1L, 0L, 1L),
  mean_age_years = c(small_age, NA_real_, small_age),
  sd_age_years = c(NA_real_, NA_real_, NA_real_),
  n_female = c(1L, 0L, 1L),
  n_known_sex = c(1L, 0L, 1L),
  pct_female = c(100, NA_real_, 100),
  n_prior_peptic_ulcer = c(0L, 0L, 0L),
  n_prior_gi_bleed = c(0L, 0L, 0L),
  n_prior_hypertension = c(0L, 0L, 0L),
  n_prior_cad = c(0L, 0L, 0L),
  n_recorded_gi_bleed = c(0L, 0L, 0L),
  pct_recorded_gi_bleed = c(0, NA_real_, 0),
  n_recorded_death_without_bleed = c(0L, 0L, 0L),
  n_observation_ended_without_recorded_event = c(0L, 0L, 0L),
  n_completed_without_recorded_event = c(1L, 0L, 1L),
  median_available_follow_up_days = c(365, NA_real_, 365),
  stringsAsFactors = FALSE
)
assert_true(
  identical(names(small_summary), names(small_expected)),
  "Exact summary column order mismatch."
)
assert_true(
  identical(small_summary$arm, small_expected$arm),
  "Exact summary arm order mismatch."
)
for (column_name in integer_columns) {
  assert_true(
    is.integer(small_summary[[column_name]]),
    paste0("Summary count must be integer: ", column_name, ".")
  )
  assert_true(
    identical(
      small_summary[[column_name]],
      small_expected[[column_name]]
    ),
    paste0("Exact summary count mismatch: ", column_name, ".")
  )
}
for (column_name in continuous_columns) {
  assert_true(
    is.double(small_summary[[column_name]]),
    paste0("Summary statistic must be double: ", column_name, ".")
  )
  assert_numeric_equal(
    small_summary[[column_name]],
    small_expected[[column_name]],
    paste0("Exact summary statistic mismatch: ", column_name, ".")
  )
}
assert_true(
  identical(
    small_summary$spec_sha256,
    small_expected$spec_sha256
  ) &&
    identical(
      small_summary$source_persons,
      small_expected$source_persons
    ),
  "Summary metadata must repeat on every row."
)

csv_path <- tempfile(fileext = ".csv")
on.exit(
  unlink(csv_path, force = TRUE),
  add = TRUE
)
readr::write_csv(
  x = small_summary,
  file = csv_path,
  na = ""
)
raw_csv <- readLines(csv_path, warn = FALSE)
assert_true(
  !any(grepl("NA", raw_csv, fixed = TRUE)),
  "Undefined summary cells must be blank, not literal NA."
)
csv_values <- readr::read_csv(
  file = csv_path,
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE
)
empty_arm_row <- csv_values[
  csv_values$arm == "non_selective_nsaid",
  ,
  drop = FALSE
]
assert_true(
  empty_arm_row$n_eligible == "0" &&
    empty_arm_row$n_completed_without_recorded_event == "0" &&
    is.na(empty_arm_row$mean_age_years) &&
    is.na(empty_arm_row$pct_recorded_gi_bleed) &&
    is.na(empty_arm_row$pct_female),
  "Empty groups must keep zero counts and blank undefined statistics."
)
celecoxib_row <- csv_values[
  csv_values$arm == "celecoxib",
  ,
  drop = FALSE
]
assert_true(
  celecoxib_row$pct_recorded_gi_bleed == "0" &&
    !is.na(celecoxib_row$pct_recorded_gi_bleed),
  "A nonempty zero-event group must report zero event percentage."
)

# ---------------------------------------------------------------------------
# Failed build and invalid summary behavior leave no partial results
# ---------------------------------------------------------------------------
invisible(DBI::dbExecute(
  conn = zero_event_con,
  statement = "
    UPDATE results.nsaid_follow_up
    SET follow_up_status = 'unknown_status'
  "
))
expect_error(
  summarise_recorded_cohorts(
    con = zero_event_con,
    source_persons = 3,
    spec_sha256 = "exact-spec-sha"
  ),
  "do not sum",
  "Unknown status counts must fail the summary denominator check."
)

failure_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(failure_con)) {
      DBI::dbDisconnect(failure_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_vocab_anchors(failure_con)
add_standard_person(failure_con, 201L, 1118084L)
add_observation_period(
  con = failure_con,
  person_id = 201L,
  start_date = as.Date("2024-01-01"),
  end_date = as.Date("2020-01-01")
)
expect_error(
  build_recorded_cohorts(
    con = failure_con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  ),
  "missing or reversed dates",
  "Malformed observation periods must fail the cohort build."
)
assert_true(
  DBI::dbGetQuery(
    conn = failure_con,
    statement = "SELECT COUNT(*) AS n FROM results.cohort"
  )$n[[1L]] == 0 &&
    DBI::dbGetQuery(
      conn = failure_con,
      statement = "SELECT COUNT(*) AS n FROM results.cohort_definition"
    )$n[[1L]] == 0 &&
    DBI::dbGetQuery(
      conn = failure_con,
      statement = "
        SELECT COUNT(*) AS n
        FROM information_schema.tables
        WHERE lower(table_schema) = 'results'
          AND lower(table_name) = 'nsaid_follow_up'
      "
    )$n[[1L]] == 0,
  "A failed cohort build must leave results empty and no follow-up table."
)

missing_vocab_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(missing_vocab_con)) {
      DBI::dbDisconnect(missing_vocab_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
add_standard_person(missing_vocab_con, 202L, 1118084L)
expect_error(
  build_recorded_cohorts(
    con = missing_vocab_con,
    calendar_start = calendar_start,
    calendar_end = calendar_end
  ),
  "19029025",
  "Missing bundled product mappings must fail the cohort build."
)

missing_table_con <- new_fixture_connection()
on.exit(
  {
    if (DBI::dbIsValid(missing_table_con)) {
      DBI::dbDisconnect(missing_table_con, shutdown = TRUE)
    }
  },
  add = TRUE
)
expect_error(
  summarise_recorded_cohorts(
    con = missing_table_con,
    source_persons = 1,
    spec_sha256 = "missing-table-sha"
  ),
  "missing",
  "Summarising absent follow-up table must fail."
)

cat("Simulated-cohort checks passed.\n")
