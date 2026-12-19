#!/usr/bin/env Rscript
#
# Fit and print the adjusted and crude Cox models for first recorded GI
# bleeding in the prepared NSAID study population.
#
# Run from the project root:
#   Rscript scripts/fit-nsaid-outcome-models.R [db_path]

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  usage <- "Usage: Rscript scripts/fit-nsaid-outcome-models.R [db_path]"
  if (!is.character(args)) {
    stop(
      paste0(usage, "\nargs must be a character vector."),
      call. = FALSE
    )
  }
  if (length(args) > 1L) {
    stop(
      paste0(usage, "\nExpected zero or one database path."),
      call. = FALSE
    )
  }
  if (length(args) == 1L) {
    if (is.na(args[[1L]]) || !nzchar(trimws(args[[1L]]))) {
      stop(
        paste0(usage, "\ndb_path must be a nonblank path."),
        call. = FALSE
      )
    }
    db_path <- args[[1L]]
  } else {
    db_path <- "simulation-output/gp-50000-20261217/omopsim.duckdb"
  }

  if (!file.exists(db_path)) {
    stop(sprintf("Database file does not exist: %s.", db_path), call. = FALSE)
  }
  if (dir.exists(db_path)) {
    stop(
      sprintf("Database path is not a regular file: %s.", db_path),
      call. = FALSE
    )
  }
  if (file.access(db_path, mode = 4L) != 0L) {
    stop(sprintf("Database file is not readable: %s.", db_path), call. = FALSE)
  }

  analysis <- new.env(parent = globalenv())
  for (path in c(
    "scripts/generate_simulated_cohorts.R",
    "scripts/review-causal-graph-generation.R",
    "R/dag_baseline_covariates.R",
    "R/nsaid_study_population.R",
    "R/nsaid_outcome_models.R"
  )) {
    source(path, local = analysis)
  }

  report <- analysis$with_nsaid_study_population(
    analysis$build_review_causal_graph(),
    db_path,
    run = analysis$fit_nsaid_outcome_models
  )

  estimates <- report$estimates
  arm_summary <- report$arm_summary
  format_count <- function(value) {
    format(value, big.mark = ",", scientific = FALSE, trim = TRUE)
  }
  format_estimate <- function(value) {
    fixed <- sprintf("%.4f", value)
    if (is.finite(value) && value > 0 && grepl("^0\\.0+$", fixed)) {
      return(sprintf("%.4e", value))
    }
    fixed
  }
  arm_names <- as.character(arm_summary$arm)
  arm_labels <- c(
    celecoxib = "Celecoxib",
    non_selective_nsaid = "Pooled non-selective NSAIDs"
  )
  arm_names <- unname(ifelse(
    arm_names %in% names(arm_labels),
    arm_labels[arm_names],
    arm_names
  ))
  zero_day_arms <- paste(
    sprintf(
      "%s: %s",
      arm_names,
      format_count(arm_summary$n_zero_days_at_risk)
    ),
    collapse = "; "
  )

  cat("First recorded GI bleeding Cox models (days 1-365)\n")
  cat(
    "Contrast: celecoxib versus pooled diclofenac, naproxen, and ibuprofen\n"
  )
  cat(
    paste0(
      "Endpoint and interpretation: model-based cause-specific hazard ratio ",
      "associations for first recorded GI bleeding; death without a bleed ",
      "ends follow-up.\n"
    )
  )
  cat(sprintf(
    "%-8s  %17s  %26s  %25s  %31s\n",
    "Model",
    "Cause-specific HR",
    "95% profile-likelihood CI",
    "Celecoxib events/at-risk",
    "Pooled comparator events/at-risk"
  ))
  for (index in seq_len(nrow(estimates))) {
    cat(sprintf(
      "%-8s  %17s  %26s  %25s  %31s\n",
      estimates$model[[index]],
      format_estimate(estimates$hazard_ratio[[index]]),
      sprintf(
        "%s to %s",
        format_estimate(estimates$ci_95_lower[[index]]),
        format_estimate(estimates$ci_95_upper[[index]])
      ),
      sprintf(
        "%s / %s",
        format_count(estimates$celecoxib_events[[index]]),
        format_count(estimates$celecoxib_n[[index]])
      ),
      sprintf(
        "%s / %s",
        format_count(estimates$comparator_events[[index]]),
        format_count(estimates$comparator_n[[index]])
      )
    ))
  }
  cat(
    sprintf(
      "Total index-day exclusions (zero days at risk): %s (%s)\n",
      format_count(sum(as.integer(arm_summary$n_zero_days_at_risk))),
      zero_day_arms
    )
  )

  invisible(report)
}

if (sys.nframe() == 0L) {
  main()
}
