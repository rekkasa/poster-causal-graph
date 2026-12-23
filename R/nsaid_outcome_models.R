# Fit and validate the adjusted and crude CohortMethod Cox models for the
# recorded NSAID GI-bleed outcome.
#
# Sourcing this file has no execution side effects.

.nsaid_outcome_abort <- function(format, ...) stop(sprintf(format, ...), call. = FALSE)

.nsaid_outcome_arms <- function(arm_summary) {
  if (nrow(arm_summary) != 2L ||
      anyDuplicated(arm_summary$cohort_definition_id) > 0L ||
      !setequal(arm_summary$cohort_definition_id, c(1, 2))) {
    .nsaid_outcome_abort("arm_summary must contain exactly one row for each arm ID 1 and 2.")
  }
  arm_summary[match(c(1L, 2L), arm_summary$cohort_definition_id), , drop = FALSE]
}

.eval_breslow_cox <- function(beta, X, time, status) {
  if (!is.numeric(beta) || length(beta) < 1L || any(!is.finite(beta))) {
    .nsaid_outcome_abort("Breslow Cox evaluation requires a finite numeric coefficient vector.")
  }
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 1L || ncol(X) < 1L ||
      any(!is.finite(X))) {
    .nsaid_outcome_abort("Breslow Cox evaluation requires a finite numeric design matrix with at least one row and one column.")
  }
  if (length(beta) != ncol(X)) {
    .nsaid_outcome_abort(
      "Breslow Cox coefficient length %d does not match design matrix columns %d.",
      length(beta), ncol(X)
    )
  }
  if (!is.numeric(time) || length(time) != nrow(X) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .nsaid_outcome_abort("Breslow Cox evaluation requires finite positive times matching the design matrix rows.")
  }
  if (!is.numeric(status) || length(status) != nrow(X) ||
      any(!is.finite(status)) || !all(status %in% c(0, 1))) {
    .nsaid_outcome_abort("Breslow Cox evaluation requires binary finite status values matching the design matrix rows.")
  }

  ord <- order(time, decreasing = TRUE)
  t_ord <- as.numeric(time[ord])
  s_ord <- as.integer(status[ord])
  X_ord <- X[ord, , drop = FALSE]

  eta <- as.numeric(X_ord %*% beta)
  eta_max <- max(eta)
  w <- exp(eta - eta_max)

  runs <- rle(t_ord)
  ends <- cumsum(runs$lengths)
  starts <- c(1L, utils::head(ends, -1L) + 1L)
  p <- ncol(X_ord)
  S0 <- 0
  S1 <- numeric(p)
  S2 <- matrix(0, nrow = p, ncol = p)
  ll <- 0
  score <- numeric(p)
  info <- matrix(0, nrow = p, ncol = p)

  for (g in seq_along(starts)) {
    idx <- starts[[g]]:ends[[g]]
    X_g <- X_ord[idx, , drop = FALSE]
    w_g <- w[idx]
    S0 <- S0 + sum(w_g)
    S1 <- S1 + as.numeric(crossprod(X_g, w_g))
    S2 <- S2 + crossprod(X_g, X_g * w_g)
    ev_local <- which(s_ord[idx] == 1L)
    d <- length(ev_local)
    if (d > 0L) {
      mean_X <- S1 / S0
      ll <- ll + sum(eta[idx[ev_local]]) - d * (log(S0) + eta_max)
      score <- score + colSums(X_g[ev_local, , drop = FALSE]) - d * mean_X
      info <- info + d * ((S2 / S0) - tcrossprod(mean_X))
    }
  }
  info <- 0.5 * (info + t(info))
  list(loglik = ll, score = score, info = info)
}

.check_positive_definite_info <- function(
    info, term_labels, context, min_eig = 1e-6, min_ratio = 1e-6) {
  if (!is.matrix(info) || !is.numeric(info) ||
      nrow(info) != length(term_labels) || ncol(info) != length(term_labels)) {
    .nsaid_outcome_abort(
      "%s has invalid dimensions; expected a %d x %d Fisher information matrix for terms [%s].",
      context, length(term_labels), length(term_labels),
      paste(term_labels, collapse = ", ")
    )
  }
  if (any(!is.finite(info))) {
    .nsaid_outcome_abort(
      "%s is non-finite; the Cox model term(s) [%s] are unidentifiable in the event risk sets.",
      context, paste(term_labels, collapse = ", ")
    )
  }

  eig <- eigen(0.5 * (info + t(info)), symmetric = TRUE)
  eigs <- eig$values
  if (any(!is.finite(eigs))) {
    .nsaid_outcome_abort(
      "%s has non-finite eigenvalues; the Cox model term(s) [%s] are unidentifiable in the event risk sets.",
      context, paste(term_labels, collapse = ", ")
    )
  }
  min_eig_value <- min(eigs)
  max_eig_value <- max(eigs)
  ratio <- if (max_eig_value > 0) min_eig_value / max_eig_value else NA_real_
  if (min_eig_value <= min_eig || !is.finite(ratio) || ratio <= min_ratio) {
    smallest_vector <- eig$vectors[, which.min(eigs)]
    dominant <- abs(smallest_vector) >= 0.3 * max(abs(smallest_vector))
    weak_terms <- term_labels[dominant]
    if (length(weak_terms) == 0L) {
      weak_terms <- term_labels[[which.max(abs(smallest_vector))]]
    }
    .nsaid_outcome_abort(
      "%s is not positive definite / is ill-conditioned in the event risk sets (minimum eigenvalue %.6g, maximum eigenvalue %.6g, ratio %.6g; required minimum > %.6g and ratio > %.6g). Weakly identified or collinear term(s): %s.",
      context, min_eig_value, max_eig_value, ratio, min_eig, min_ratio,
      paste(weak_terms, collapse = ", ")
    )
  }
  invisible(eigs)
}

.nsaid_outcome_validate_follow_up_mode <- function(follow_up_mode) {
  allowed_modes <- c("on_treatment", "itt_365")
  if (!is.character(follow_up_mode) || length(follow_up_mode) != 1L ||
      is.na(follow_up_mode) || !(follow_up_mode %in% allowed_modes)) {
    observed <- if (is.character(follow_up_mode) &&
        length(follow_up_mode) == 1L) {
      if (is.na(follow_up_mode)) "NA" else sprintf("'%s'", follow_up_mode)
    } else {
      "<invalid>"
    }
    .nsaid_outcome_abort(
      "Invalid follow_up_mode %s: follow_up_mode must be exactly 'on_treatment' or 'itt_365' (no partial matching).",
      observed
    )
  }
  unname(follow_up_mode)
}

.nsaid_outcome_validate_risk_window_start <- function(risk_window_start) {
  if (is.null(risk_window_start) ||
      !is.numeric(risk_window_start) ||
      length(risk_window_start) != 1L ||
      is.na(risk_window_start) ||
      !is.finite(risk_window_start) ||
      risk_window_start != floor(risk_window_start) ||
      risk_window_start < 1 ||
      risk_window_start > .Machine$integer.max) {
    .nsaid_outcome_abort(
      "Invalid risk_window_start: risk_window_start must be a single finite positive whole number day offset (>= 1)."
    )
  }
  as.integer(unname(risk_window_start))
}

.nsaid_outcome_term_name <- function(node, binding_type) {
  if (!is.character(node) || length(node) != 1L || is.na(node) ||
      !nzchar(trimws(node))) {
    .nsaid_outcome_abort(
      "covariate_map node must be one nonmissing nonblank character string."
    )
  }
  if (!is.character(binding_type) || length(binding_type) != 1L ||
      is.na(binding_type)) {
    .nsaid_outcome_abort(
      "covariate_map binding_type for node '%s' must be one nonmissing character value.",
      node
    )
  }
  if (identical(binding_type, "demographics")) {
    return("age")
  }
  if (!identical(binding_type, "capr")) {
    .nsaid_outcome_abort(
      "Unsupported binding_type '%s' for covariate_map node '%s'; expected 'demographics' or 'capr'.",
      binding_type, node
    )
  }
  canonical_names <- c(
    "Recorded prior peptic ulcer disease" = "prior_ulcer",
    "Recorded prior hypertension" = "prior_hypertension",
    "Recorded prior CAD" = "prior_cad",
    "Recorded prior GI bleeding" = "prior_gi_bleed"
  )
  if (node %in% names(canonical_names)) {
    return(unname(canonical_names[[node]]))
  }
  sanitized <- sub("^recorded[[:space:]]+", "", node, ignore.case = TRUE)
  sanitized <- tolower(sanitized)
  sanitized <- gsub("[^a-z0-9]+", "_", sanitized)
  sanitized <- gsub("^_+|_+$", "", sanitized)
  if (!nzchar(sanitized) || sanitized %in% c("treatment", "age")) {
    .nsaid_outcome_abort(
      "Capr covariate_map node '%s' cannot be mapped to a valid Cox term name (sanitized '%s'); term names must be nonempty and must not be 'treatment' or 'age'.",
      node, sanitized
    )
  }
  unname(sanitized)
}

.nsaid_outcome_resolve_covariate_map <- function(covariate_map) {
  if (!is.data.frame(covariate_map)) {
    .nsaid_outcome_abort(
      "covariate_map must be a data.frame with node, binding_type, and covariate_id columns."
    )
  }
  missing_columns <- setdiff(
    c("node", "binding_type", "covariate_id"), names(covariate_map)
  )
  if (length(missing_columns) > 0L) {
    .nsaid_outcome_abort(
      "covariate_map is missing required column(s): %s.",
      paste(missing_columns, collapse = ", ")
    )
  }
  node_values <- covariate_map$node
  if (!is.character(node_values) || anyNA(node_values)) {
    .nsaid_outcome_abort(
      "covariate_map node must contain nonmissing character values."
    )
  }
  binding_type <- covariate_map$binding_type
  if (!is.character(binding_type) || anyNA(binding_type)) {
    .nsaid_outcome_abort(
      "covariate_map binding_type must contain nonmissing character values."
    )
  }
  allowed_types <- c("demographics", "capr")
  unsupported <- which(!(binding_type %in% allowed_types))
  if (length(unsupported) > 0L) {
    index <- unsupported[[1L]]
    .nsaid_outcome_abort(
      "covariate_map binding_type for node '%s' is unsupported: '%s'; expected 'demographics' or 'capr'.",
      node_values[[index]], binding_type[[index]]
    )
  }
  demographics_rows <- which(binding_type == "demographics")
  capr_rows <- which(binding_type == "capr")
  if (length(demographics_rows) != 1L || length(capr_rows) < 1L ||
      length(demographics_rows) + length(capr_rows) != nrow(covariate_map)) {
    .nsaid_outcome_abort(
      "covariate_map must contain exactly one demographics row and at least one Capr row; found %d demographics and %d Capr row(s).",
      as.integer(length(demographics_rows)), as.integer(length(capr_rows))
    )
  }
  ordered_indices <- c(demographics_rows, capr_rows)

  if ("value_type" %in% names(covariate_map)) {
    value_type <- covariate_map$value_type
    if (!(is.character(value_type) || is.factor(value_type)) ||
        anyNA(value_type)) {
      .nsaid_outcome_abort(
        "covariate_map value_type must contain nonmissing character values."
      )
    }
    value_type_labels <- as.character(value_type)
    demographics_value_type <- value_type_labels[[demographics_rows[[1L]]]]
    if (!identical(demographics_value_type, "continuous")) {
      .nsaid_outcome_abort(
        "covariate_map demographics node '%s' must have value_type 'continuous'; found '%s'.",
        node_values[[demographics_rows[[1L]]]],
        demographics_value_type
      )
    }
    capr_value_types <- value_type_labels[capr_rows]
    if (!all(capr_value_types == "binary")) {
      bad <- capr_rows[capr_value_types != "binary"]
      index <- bad[[1L]]
      .nsaid_outcome_abort(
        "covariate_map Capr node '%s' must have value_type 'binary'; found '%s'.",
        node_values[[index]], value_type_labels[[index]]
      )
    }
  }

  map_ids <- covariate_map$covariate_id
  if (!is.numeric(map_ids) || anyNA(map_ids) || any(!is.finite(map_ids)) ||
      any(map_ids <= 0) || any(map_ids != floor(map_ids)) ||
      any(map_ids > .Machine$integer.max)) {
    .nsaid_outcome_abort(
      "covariate_map covariate_id values must be finite positive whole numbers within integer range."
    )
  }
  duplicate_id <- which(duplicated(map_ids))
  if (length(duplicate_id) > 0L) {
    index <- duplicate_id[[1L]]
    duplicate_value <- map_ids[[index]]
    conflicting_nodes <- unique(
      node_values[map_ids == duplicate_value]
    )
    .nsaid_outcome_abort(
      "covariate_map covariate_id values must be distinct; duplicate covariate_id %s found for node(s): %s.",
      format(duplicate_value, trim = TRUE, scientific = FALSE),
      paste(conflicting_nodes, collapse = ", ")
    )
  }

  terms <- character(length(ordered_indices))
  for (k in seq_along(ordered_indices)) {
    index <- ordered_indices[[k]]
    terms[[k]] <- .nsaid_outcome_term_name(
      node = node_values[[index]],
      binding_type = binding_type[[index]]
    )
  }
  duplicate_term <- which(duplicated(terms))
  if (length(duplicate_term) > 0L) {
    index <- duplicate_term[[1L]]
    duplicate_name <- terms[[index]]
    conflicting_nodes <- node_values[
      ordered_indices[terms == duplicate_name]
    ]
    .nsaid_outcome_abort(
      "covariate_map produces duplicate Cox term name '%s' for node(s): %s.",
      duplicate_name, paste(conflicting_nodes, collapse = ", ")
    )
  }

  ids <- as.integer(map_ids[ordered_indices])
  names(ids) <- terms
  planned_nodes <- node_values[ordered_indices]
  names(planned_nodes) <- terms
  list(
    planned_ids = ids,
    planned_nodes = planned_nodes,
    binary_names = terms[-1L]
  )
}

.extract_nsaid_cox_design <- function(study) {
  if (!is.list(study)) {
    .nsaid_outcome_abort("study must be a list returned by with_nsaid_study_population().")
  }
  cohort_method_data <- study[["cohort_method_data"]]
  valid_handle <- inherits(cohort_method_data, "CohortMethodData")
  if (valid_handle) {
    valid_handle <- tryCatch(
      isTRUE(Andromeda::isValidAndromeda(cohort_method_data)),
      error = function(error) FALSE
    )
  }
  if (!valid_handle) {
    .nsaid_outcome_abort("cohort_method_data must be a live CohortMethodData Andromeda handle while the study callback runs.")
  }
  population <- study[["population"]]
  if (!is.data.frame(population)) {
    .nsaid_outcome_abort("population must be a data.frame with CohortMethod metadata.")
  }
  if (!is.list(attr(population, "metaData"))) {
    .nsaid_outcome_abort("population must retain its CohortMethod metadata.")
  }
  if (nrow(population) == 0L) {
    .nsaid_outcome_abort("population must contain at least one at-risk subject.")
  }
  missing_population_columns <- setdiff(
    c("rowId", "treatment", "outcomeCount", "survivalTime"),
    names(population)
  )
  if (length(missing_population_columns) > 0L) {
    .nsaid_outcome_abort(
      "population is missing required column(s): %s.",
      paste(missing_population_columns, collapse = ", ")
    )
  }

  follow_up_mode <- .nsaid_outcome_validate_follow_up_mode(
    study[["follow_up_mode"]]
  )
  risk_window_start <- .nsaid_outcome_validate_risk_window_start(
    study[["risk_window_start"]]
  )
  resolved_map <- .nsaid_outcome_resolve_covariate_map(
    study[["covariate_map"]]
  )
  planned_ids <- resolved_map$planned_ids
  planned_nodes <- resolved_map$planned_nodes
  binary_names <- resolved_map$binary_names

  arms <- .nsaid_outcome_arms(study[["arm_summary"]])
  row_ids <- population$rowId
  if (anyNA(row_ids) || anyDuplicated(row_ids) > 0L) {
    .nsaid_outcome_abort("population rowId must contain unique, nonmissing values.")
  }
  treatment <- population$treatment
  if (anyNA(treatment) || !all(treatment %in% c(0, 1))) {
    .nsaid_outcome_abort("population treatment must contain only 1 (celecoxib) and 0 (pooled comparator).")
  }
  outcome_count <- population$outcomeCount
  if (anyNA(outcome_count) || !all(outcome_count %in% c(0, 1))) {
    .nsaid_outcome_abort("population outcomeCount must be binary (0 or 1).")
  }
  survival_time <- population$survivalTime
  if (!is.numeric(survival_time) || any(!is.finite(survival_time)) ||
      any(survival_time <= 0)) {
    .nsaid_outcome_abort("population survivalTime must be finite and positive for every at-risk subject.")
  }

  arm_index <- ifelse(treatment == 1, 1L, 2L)
  risk_counts <- c(sum(arm_index == 1L), sum(arm_index == 2L))
  event_counts <- c(
    sum(outcome_count[arm_index == 1L]),
    sum(outcome_count[arm_index == 2L])
  )
  for (index in 1:2) {
    arm_label <- sprintf(
      "Arm '%s' (cohort_definition_id %s)",
      arms$arm[[index]], arms$cohort_definition_id[[index]]
    )
    if (risk_counts[[index]] == 0L) {
      .nsaid_outcome_abort("%s has no subjects at risk; the Cox model is unestimable.", arm_label)
    }
    if (event_counts[[index]] == 0) {
      .nsaid_outcome_abort("%s has no recorded GI bleeding events; the Cox model is unestimable.", arm_label)
    }
    if (risk_counts[[index]] != arms$n_at_risk[[index]]) {
      .nsaid_outcome_abort(
        "%s has %d population rows at risk but arm_summary n_at_risk is %d.",
        arm_label, as.integer(risk_counts[[index]]),
        as.integer(arms$n_at_risk[[index]])
      )
    }
    if (!isTRUE(event_counts[[index]] == arms$n_events[[index]])) {
      .nsaid_outcome_abort(
        "%s has %s population events but arm_summary n_events is %s.",
        arm_label, event_counts[[index]], arms$n_events[[index]]
      )
    }
  }

  planned_numeric_ids <- as.numeric(unname(planned_ids))
  covariates <- cohort_method_data$covariates |>
    dplyr::filter(
      .data$rowId %in% local(row_ids) &
        .data$covariateId %in% local(planned_numeric_ids)
    ) |>
    dplyr::select("rowId", "covariateId", "covariateValue") |>
    dplyr::collect() |>
    as.data.frame()
  duplicate_pair <- duplicated(covariates[c("rowId", "covariateId")])
  if (any(duplicate_pair)) {
    i <- which(duplicate_pair)[[1L]]
    .nsaid_outcome_abort(
      "Covariates contain duplicate (rowId, covariateId) key: rowId %s, covariateId %s.",
      covariates$rowId[[i]], covariates$covariateId[[i]]
    )
  }

  age_id <- planned_ids[["age"]]
  age_rows <- covariates[covariates$covariateId == age_id, , drop = FALSE]
  age_match <- match(row_ids, age_rows$rowId)
  missing_age <- which(is.na(age_match))
  if (length(missing_age) > 0L) {
    .nsaid_outcome_abort(
      "Age covariate %s is missing for population rowId %s.",
      age_id, row_ids[[missing_age[[1L]]]]
    )
  }
  ages <- age_rows$covariateValue[age_match]
  if (!is.numeric(ages)) {
    .nsaid_outcome_abort(
      "Age covariate %s must be numeric for every population rowId.",
      age_id
    )
  }
  bad_age <- which(!is.finite(ages) | ages <= 0)
  if (length(bad_age) > 0L) {
    i <- bad_age[[1L]]
    .nsaid_outcome_abort(
      "Age covariate %s must be finite and positive for every population rowId; observed %s for rowId %s.",
      age_id, ages[[i]], row_ids[[i]]
    )
  }
  if (length(unique(ages)) < 2L) {
    .nsaid_outcome_abort(
      "Age covariate %s has no variation in the population; the age adjustment term is degenerate and unestimable.",
      age_id
    )
  }
  age_mean <- mean(ages)
  age_sd <- stats::sd(ages)
  age_max <- max(ages)
  if (!is.finite(age_mean) || !is.finite(age_sd) || age_sd <= 0 ||
      !is.finite(age_max) || age_max <= 0) {
    .nsaid_outcome_abort(
      "Age covariate %s must have finite positive variation for standardized adjustment (mean %s, sd %s, max %s).",
      age_id, age_mean, age_sd, age_max
    )
  }
  age_std <- (ages - age_mean) / age_sd

  binary_matrix <- matrix(
    0,
    nrow = length(row_ids),
    ncol = length(binary_names),
    dimnames = list(NULL, binary_names)
  )
  for (term in binary_names) {
    cov_id <- planned_ids[[term]]
    node <- planned_nodes[[term]]
    cov_rows <- covariates[covariates$covariateId == cov_id, , drop = FALSE]
    values <- cov_rows$covariateValue
    bad_binary <- if (is.numeric(values)) {
      which(!is.finite(values) | values != 1)
    } else {
      seq_along(values)
    }
    if (length(bad_binary) > 0L) {
      i <- bad_binary[[1L]]
      observed <- if (is.numeric(values)) {
        format(values[[i]], trim = TRUE, scientific = FALSE)
      } else {
        as.character(values[[i]])
      }
      .nsaid_outcome_abort(
        "Binary Capr covariate for term '%s' (node '%s', covariateId %s) must have value 1 for every emitted row; observed %s for rowId %s.",
        term, node, format(cov_id, trim = TRUE, scientific = FALSE),
        observed, as.character(cov_rows$rowId[[i]])
      )
    }
    x_j <- as.integer(row_ids %in% cov_rows$rowId)
    if (length(unique(x_j)) < 2L) {
      .nsaid_outcome_abort(
        "Binary Capr covariate for term '%s' (node '%s', covariateId %s) has no variation in the population (constant level %d); the adjustment term is degenerate and unestimable.",
        term, node, format(cov_id, trim = TRUE, scientific = FALSE),
        unique(x_j)[[1L]]
      )
    }
    for (level in c(0L, 1L)) {
      if (!any(outcome_count == 1 & x_j == level)) {
        .nsaid_outcome_abort(
          "Binary Capr covariate for term '%s' (node '%s', covariateId %s) has no recorded GI bleeding events in level %d; the adjustment term is unestimable (monotone likelihood / separation).",
          term, node, format(cov_id, trim = TRUE, scientific = FALSE), level
        )
      }
    }
    binary_matrix[, term] <- as.numeric(x_j)
  }

  design <- cbind(
    intercept = 1,
    treatment = as.numeric(treatment),
    age = age_std,
    binary_matrix
  )
  design_rank <- qr(design)$rank
  if (design_rank < ncol(design)) {
    planned_label <- paste(
      sprintf(
        "%s=%s",
        names(planned_ids),
        vapply(
          unname(planned_ids),
          function(value) format(value, trim = TRUE, scientific = FALSE),
          character(1)
        )
      ),
      collapse = ", "
    )
    .nsaid_outcome_abort(
      "Adjustment design matrix (intercept, treatment, age covariate %s, binary terms [%s]) is not full rank (rank %d of %d); planned adjustment terms [%s] are collinear or degenerate.",
      format(planned_ids[["age"]], trim = TRUE, scientific = FALSE),
      paste(binary_names, collapse = ", "),
      as.integer(design_rank), as.integer(ncol(design)), planned_label
    )
  }

  X_std <- cbind(
    treatment = as.numeric(treatment),
    age = age_std,
    binary_matrix
  )
  colnames(X_std) <- c("treatment", "age", binary_names)
  time <- as.numeric(survival_time)
  status <- as.integer(outcome_count)

  info0_adj <- .eval_breslow_cox(
    numeric(ncol(X_std)), X_std, time, status
  )$info
  .check_positive_definite_info(
    info0_adj, colnames(X_std),
    "Adjusted Cox model event risk-set information (beta = 0)",
    min_eig = 1e-8, min_ratio = 1e-8
  )
  info0_crude <- .eval_breslow_cox(
    numeric(1L), X_std[, "treatment", drop = FALSE], time, status
  )$info
  .check_positive_definite_info(
    info0_crude, "treatment",
    "Crude Cox model event risk-set information (beta = 0)",
    min_eig = 1e-8, min_ratio = 1e-8
  )

  list(
    planned_ids = planned_ids,
    planned_nodes = planned_nodes,
    binary_names = binary_names,
    follow_up_mode = follow_up_mode,
    risk_window_start = risk_window_start,
    time = time,
    status = status,
    X_std = X_std,
    age_mean = age_mean,
    age_sd = age_sd,
    age_max = age_max,
    n_events = as.integer(sum(status))
  )
}

resolve_nsaid_cox_covariates <- function(study) {
  .extract_nsaid_cox_design(study)$planned_ids
}

.fit_breslow_cox_reference <- function(X, time, status, label, offset = NULL) {
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    .nsaid_outcome_abort("Breslow reference label must be one nonmissing character string.")
  }
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 1L || ncol(X) < 1L ||
      any(!is.finite(X))) {
    .nsaid_outcome_abort("%s Cox model reference requires a finite numeric design matrix.", label)
  }
  if (is.null(colnames(X)) || anyNA(colnames(X)) ||
      any(!nzchar(colnames(X))) || anyDuplicated(colnames(X)) > 0L) {
    .nsaid_outcome_abort("%s Cox model reference requires unique, named design-matrix columns.", label)
  }
  if (!is.numeric(time) || length(time) != nrow(X) ||
      any(!is.finite(time)) || any(time <= 0)) {
    .nsaid_outcome_abort("%s Cox model reference requires finite positive times matching the design matrix rows.", label)
  }
  if (!is.numeric(status) || length(status) != nrow(X) ||
      any(!is.finite(status)) || !all(status %in% c(0, 1))) {
    .nsaid_outcome_abort("%s Cox model reference requires binary finite status values matching the design matrix rows.", label)
  }
  if (!is.null(offset) &&
      (!is.numeric(offset) || length(offset) != nrow(X) || any(!is.finite(offset)))) {
    .nsaid_outcome_abort("%s Cox model reference offset must be a finite numeric vector matching the design matrix rows.", label)
  }

  terms <- colnames(X)
  p <- ncol(X)
  df <- data.frame(
    time = as.numeric(time),
    status = as.integer(status),
    stringsAsFactors = FALSE
  )
  for (j in seq_len(p)) {
    df[[paste0("x_", j)]] <- as.numeric(X[, j])
  }
  rhs_terms <- paste0("x_", seq_len(p))
  if (!is.null(offset)) {
    df$offset_term <- as.numeric(offset)
    rhs_terms <- c(rhs_terms, "offset(offset_term)")
  }
  formula <- stats::as.formula(
    paste("survival::Surv(time, status) ~", paste(rhs_terms, collapse = " + ")),
    env = environment()
  )

  captured_warnings <- character(0)
  captured_error <- NULL
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        formula,
        data = df,
        ties = "breslow",
        control = survival::coxph.control(
          eps = 1e-09,
          toler.chol = .Machine$double.eps^0.75,
          iter.max = 50L
        )
      ),
      warning = function(w) {
        captured_warnings <<- c(captured_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      captured_error <<- conditionMessage(e)
      NULL
    }
  )

  flagged_terms <- character(0)
  for (warning_text in captured_warnings) {
    hits <- regmatches(
      warning_text,
      gregexpr(
        "variable[[:space:]]+([0-9]+(?:[[:space:],]+[0-9]+)*)",
        warning_text,
        ignore.case = TRUE, perl = TRUE
      )
    )[[1L]]
    for (hit in hits) {
      index_text <- sub(
        "^.*?variable[[:space:]]+", "", hit,
        ignore.case = TRUE, perl = TRUE
      )
      index_values <- suppressWarnings(as.integer(
        strsplit(index_text, "[[:space:],]+", perl = TRUE)[[1L]]
      ))
      index_values <- index_values[
        !is.na(index_values) & index_values >= 1L & index_values <= p
      ]
      if (length(index_values) > 0L) {
        flagged_terms <- c(flagged_terms, terms[index_values])
      }
    }
  }
  if (!is.null(fit)) {
    fit_coefficients <- tryCatch(
      as.numeric(stats::coef(fit)),
      error = function(error) numeric(0)
    )
    if (length(fit_coefficients) == p) {
      nonfinite_terms <- terms[!is.finite(fit_coefficients)]
      if (length(nonfinite_terms) > 0L) {
        flagged_terms <- c(flagged_terms, nonfinite_terms)
      }
    }
  }
  flagged_terms <- unique(flagged_terms)
  format_term_text <- function(flagged) {
    if (length(flagged) > 0L) {
      sprintf(" for covariate(s) [%s]", paste(flagged, collapse = ", "))
    } else if (length(terms) > 0L) {
      sprintf(
        " for model term(s) [%s] (the failure did not identify a specific coefficient)",
        paste(terms, collapse = ", ")
      )
    } else {
      ""
    }
  }

  if (is.null(fit) || length(captured_warnings) > 0L) {
    captured_text <- c(
      if (!is.null(captured_error)) captured_error else character(0),
      captured_warnings
    )
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow finite-MLE validation%s: risk-set separation / monotone likelihood / non-convergence / singular information; the fit is unidentifiable or has no finite maximum. Captured: %s",
      label, format_term_text(flagged_terms),
      if (length(captured_text) > 0L) paste(captured_text, collapse = "; ") else "<no detail>"
    )
  }

  beta_values <- tryCatch(
    as.numeric(stats::coef(fit)),
    error = function(e) numeric(0)
  )
  if (length(beta_values) != p || any(!is.finite(beta_values))) {
    bad_terms <- if (length(beta_values) == p) {
      terms[!is.finite(beta_values)]
    } else {
      character(0)
    }
    if (length(bad_terms) > 0L) flagged_terms <- unique(c(flagged_terms, bad_terms))
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow finite-MLE validation%s: non-finite or missing coefficients from non-convergence or risk-set separation / monotone likelihood.",
      label, format_term_text(flagged_terms)
    )
  }
  beta_ref <- stats::setNames(beta_values, terms)

  variance_matrix <- fit$var
  if (!is.matrix(variance_matrix) ||
      !identical(dim(variance_matrix), c(p, p)) ||
      any(!is.finite(variance_matrix))) {
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow finite-MLE validation%s: non-finite or singular coefficient variance matrix (non-convergence or singular information).",
      label, format_term_text(flagged_terms)
    )
  }

  if (is.null(offset)) {
    evaluated <- .eval_breslow_cox(beta_ref, X, time, status)
    score <- evaluated$score
    info <- evaluated$info
    loglik <- evaluated$loglik
  } else {
    evaluated <- .eval_breslow_cox(
      c(1, beta_ref), cbind(offset, X), time, status
    )
    score <- evaluated$score[-1L]
    info <- evaluated$info[-1L, -1L, drop = FALSE]
    loglik <- evaluated$loglik
  }

  n_events <- sum(status)
  if (!is.finite(loglik)) {
    .nsaid_outcome_abort(
      "%s Cox model independent Breslow reference produced a non-finite log-likelihood.",
      label
    )
  }
  stationarity_tolerance <- 1e-4 * max(1, n_events)
  max_score <- max(abs(score))
  if (!is.finite(max_score) || max_score > stationarity_tolerance) {
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow stationarity check: max |score| %.6g exceeds tolerance %.6g at beta (%s); the fit is unidentifiable or has no finite maximum.",
      label, max_score, stationarity_tolerance,
      paste(sprintf("%s=%.6g", terms, beta_ref), collapse = ", ")
    )
  }
  .check_positive_definite_info(
    info, terms,
    sprintf("%s Cox model observed Fisher information", label),
    min_eig = 1e-6, min_ratio = 1e-6
  )

  list(
    beta = beta_ref,
    loglik = loglik,
    score = score,
    info = info,
    X = X,
    time = time,
    status = status,
    n_events = as.integer(n_events)
  )
}

.verify_nsaid_cox_profile_ci <- function(
    reference, label, log_lb, log_ub, cutoff_tol = 1e-2) {
  target_drop <- 0.5 * stats::qchisq(0.95, df = 1)
  bounds <- list(lower = log_lb, upper = log_ub)
  drops <- numeric(0)
  for (bound_name in names(bounds)) {
    beta1_star <- bounds[[bound_name]]
    if (!is.numeric(beta1_star) || length(beta1_star) != 1L ||
        !is.finite(beta1_star)) {
      .nsaid_outcome_abort(
        "%s Cox model %s 95%% profile-likelihood CI bound must be one finite value; observed %s.",
        label, bound_name,
        if (length(beta1_star) == 0L) "<missing>" else paste(as.character(beta1_star), collapse = ", ")
      )
    }
    if (ncol(reference$X) == 1L) {
      profile_ll <- .eval_breslow_cox(
        beta1_star, reference$X, reference$time, reference$status
      )$loglik
      if (!is.finite(profile_ll)) {
        .nsaid_outcome_abort(
          "%s Cox model %s 95%% profile-likelihood CI bound %.6g produced a non-finite constrained Breslow log-likelihood.",
          label, bound_name, beta1_star
        )
      }
    } else {
      nuisance_reference <- .fit_breslow_cox_reference(
        X = reference$X[, -1L, drop = FALSE],
        time = reference$time,
        status = reference$status,
        label = sprintf("%s %s 95%% profile CI nuisance", label, bound_name),
        offset = beta1_star * reference$X[, 1L]
      )
      profile_ll <- nuisance_reference$loglik
    }
    drop <- reference$loglik - profile_ll
    if (!is.finite(drop) || abs(drop - target_drop) > cutoff_tol) {
      .nsaid_outcome_abort(
        "%s Cox model %s 95%% profile-likelihood CI bound %.6g failed the independent Breslow profile-likelihood cutoff check: observed log-likelihood drop %.6g, expected %.4f (tolerance %.3g).",
        label, bound_name, beta1_star, drop, target_drop, cutoff_tol
      )
    }
    drops[[bound_name]] <- drop
  }
  invisible(drops[c("lower", "upper")])
}

.verify_nsaid_cox_fit_against_reference <- function(
    model, label, expected_covariate_ids, reference, log_hr, log_lb, log_ub) {
  if (!is.list(reference)) {
    .nsaid_outcome_abort(
      "%s Cox model reference must be a list containing beta, loglik, X, time, status, and n_events.",
      label
    )
  }
  reference_beta_names <- names(reference$beta)
  if (!is.numeric(reference$beta) || is.null(reference_beta_names) ||
      anyNA(reference_beta_names) ||
      any(!nzchar(reference_beta_names)) ||
      anyDuplicated(reference_beta_names) > 0L ||
      !("treatment" %in% reference_beta_names)) {
    .nsaid_outcome_abort(
      "%s Cox model reference beta must be named numeric values containing treatment.",
      label
    )
  }
  reference_treatment_value <- reference$beta[["treatment"]]
  if (!is.numeric(reference_treatment_value) ||
      length(reference_treatment_value) != 1L ||
      is.na(reference_treatment_value) ||
      !is.finite(reference_treatment_value)) {
    .nsaid_outcome_abort(
      "%s Cox model independent Breslow reference treatment coefficient must be one finite numeric value.",
      label
    )
  }
  if (!is.numeric(reference$loglik) || length(reference$loglik) != 1L ||
      is.na(reference$loglik) || !is.finite(reference$loglik)) {
    .nsaid_outcome_abort(
      "%s Cox model independent Breslow reference log-likelihood must be one finite numeric value.",
      label
    )
  }
  if (!is.matrix(reference$X) || !is.numeric(reference$X) ||
      nrow(reference$X) < 1L || ncol(reference$X) < 1L ||
      any(!is.finite(reference$X))) {
    .nsaid_outcome_abort(
      "%s Cox model reference must contain a finite numeric design matrix X.",
      label
    )
  }
  reference_terms <- colnames(reference$X)
  if (is.null(reference_terms) || anyNA(reference_terms) ||
      any(!nzchar(reference_terms)) ||
      anyDuplicated(reference_terms) > 0L) {
    .nsaid_outcome_abort(
      "%s Cox model reference design matrix must have unique, nonempty column names.",
      label
    )
  }
  if (!identical(reference_terms[[1L]], "treatment")) {
    .nsaid_outcome_abort(
      "%s Cox model reference design matrix must place treatment in the first column for profile-likelihood verification; observed [%s].",
      label, paste(reference_terms, collapse = ", ")
    )
  }
  if (!is.numeric(reference$time) ||
      length(reference$time) != nrow(reference$X) ||
      anyNA(reference$time) || any(!is.finite(reference$time)) ||
      any(reference$time <= 0)) {
    .nsaid_outcome_abort(
      "%s Cox model reference time must contain finite positive values matching the design matrix rows.",
      label
    )
  }
  if (!is.numeric(reference$status) ||
      length(reference$status) != nrow(reference$X) ||
      anyNA(reference$status) || any(!is.finite(reference$status)) ||
      !all(reference$status %in% c(0, 1))) {
    .nsaid_outcome_abort(
      "%s Cox model reference status must contain binary finite values matching the design matrix rows.",
      label
    )
  }
  reference_n_events <- reference$n_events
  if (!is.numeric(reference_n_events) || length(reference_n_events) != 1L ||
      is.na(reference_n_events) || !is.finite(reference_n_events) ||
      reference_n_events < 0 ||
      reference_n_events != floor(reference_n_events)) {
    .nsaid_outcome_abort(
      "%s Cox model reference n_events must be one nonnegative whole number.",
      label
    )
  }
  reference_status_events <- sum(reference$status)
  if (!isTRUE(reference_n_events == reference_status_events)) {
    .nsaid_outcome_abort(
      "%s Cox model reference n_events (%s) must equal the number of events in reference$status (%s).",
      label,
      format(reference_n_events, trim = TRUE, scientific = FALSE),
      format(reference_status_events, trim = TRUE, scientific = FALSE)
    )
  }
  reference_n_events <- as.numeric(reference_n_events)
  model_loglik <- model$outcomeModelLogLikelihood
  if (!is.numeric(model_loglik) || length(model_loglik) != 1L ||
      is.na(model_loglik) || !is.finite(model_loglik)) {
    .nsaid_outcome_abort(
      "%s Cox model outcomeModelLogLikelihood must be one finite numeric value during reference verification.",
      label
    )
  }
  reference_loglik <- as.numeric(reference$loglik)
  loglik_tolerance <- 1e-4 * max(1, abs(reference_loglik))
  if (abs(model_loglik - reference_loglik) > loglik_tolerance) {
    .nsaid_outcome_abort(
      "%s Cox model Cyclops log-likelihood %.6g disagrees with the independent Breslow reference log-likelihood %.6g (difference %.6g, tolerance %.6g).",
      label, model_loglik, reference_loglik,
      abs(model_loglik - reference_loglik), loglik_tolerance
    )
  }

  reference_treatment <- as.numeric(reference_treatment_value)
  treatment_tolerance <- 1e-4 * max(1, abs(reference_treatment))
  if (abs(log_hr - reference_treatment) > treatment_tolerance) {
    .nsaid_outcome_abort(
      "%s Cox model Cyclops treatment log HR %.6g disagrees with the independent Breslow reference %.6g (difference %.6g, tolerance %.6g).",
      label, log_hr, reference_treatment,
      abs(log_hr - reference_treatment), treatment_tolerance
    )
  }

  if (identical(label, "Crude")) {
    if (length(reference_terms) != 1L ||
        !identical(reference_terms, "treatment")) {
      .nsaid_outcome_abort(
        "%s Cox model reference design columns [%s] must be exactly [treatment].",
        label, paste(reference_terms, collapse = ", ")
      )
    }
    if (length(reference$beta) != 1L ||
        !identical(reference_beta_names, "treatment")) {
      .nsaid_outcome_abort(
        "%s Cox model reference beta must contain exactly the treatment term.",
        label
      )
    }
  }

  if (identical(label, "Adjusted")) {
    if (!is.numeric(expected_covariate_ids) ||
        length(expected_covariate_ids) < 1L ||
        anyNA(expected_covariate_ids) ||
        any(!is.finite(expected_covariate_ids)) ||
        any(expected_covariate_ids <= 0) ||
        any(expected_covariate_ids != floor(expected_covariate_ids)) ||
        any(expected_covariate_ids > .Machine$integer.max) ||
        anyDuplicated(expected_covariate_ids) > 0L) {
      .nsaid_outcome_abort(
        "%s Cox model reference verification requires distinct finite positive whole-number expected covariate IDs.",
        label
      )
    }
    planned_ids <- reference$planned_ids
    if (is.null(planned_ids) || !is.numeric(planned_ids) ||
        is.null(names(planned_ids)) || anyNA(names(planned_ids)) ||
        any(!nzchar(names(planned_ids))) ||
        anyNA(planned_ids) || any(!is.finite(planned_ids)) ||
        any(planned_ids <= 0) ||
        any(planned_ids != floor(planned_ids)) ||
        any(planned_ids > .Machine$integer.max) ||
        !("age" %in% names(planned_ids)) ||
        length(names(planned_ids)) < 2L ||
        anyDuplicated(names(planned_ids)) > 0L ||
        anyDuplicated(planned_ids) > 0L ||
        length(planned_ids) != length(expected_covariate_ids) ||
        !setequal(
          as.integer(unname(planned_ids)),
          as.integer(expected_covariate_ids)
        )) {
      .nsaid_outcome_abort(
        "%s Cox model reference must provide named distinct planned_ids containing 'age' and at least one binary term matching expected covariate IDs [%s].",
        label, paste(as.character(expected_covariate_ids), collapse = ", ")
      )
    }
    binary_names <- if (!is.null(reference$binary_names)) {
      reference$binary_names
    } else {
      setdiff(names(planned_ids), "age")
    }
    if (!is.character(binary_names) || length(binary_names) < 1L ||
        anyNA(binary_names) || any(!nzchar(binary_names)) ||
        anyDuplicated(binary_names) > 0L ||
        !all(binary_names %in% names(planned_ids)) ||
        "age" %in% binary_names || "treatment" %in% binary_names ||
        !setequal(names(planned_ids), c("age", binary_names))) {
      .nsaid_outcome_abort(
        "%s Cox model reference binary_names must be a nonempty set of named planned_ids terms excluding 'age' and 'treatment'.",
        label
      )
    }
    age_sd <- reference$age_sd
    age_max <- reference$age_max
    if (!is.numeric(age_sd) || length(age_sd) != 1L ||
        !is.finite(age_sd) || age_sd <= 0 ||
        !is.numeric(age_max) || length(age_max) != 1L ||
        !is.finite(age_max) || age_max <= 0) {
      .nsaid_outcome_abort(
        "%s Cox model reference requires positive finite age_sd and age_max for standardized coefficient mapping.",
        label
      )
    }
    coefficients <- model$outcomeModelCoefficients
    age_key <- as.character(planned_ids[["age"]])
    binary_keys <- vapply(
      binary_names,
      function(term) as.character(planned_ids[[term]]),
      character(1)
    )
    required_keys <- c(age = age_key, binary_keys)
    coefficient_names <- names(coefficients)
    if (!is.numeric(coefficients) || is.null(coefficient_names) ||
        anyNA(coefficient_names) || any(!nzchar(coefficient_names)) ||
        anyDuplicated(coefficient_names) > 0L) {
      .nsaid_outcome_abort(
        "%s Cox model coefficients must be named numeric values for reference mapping.",
        label
      )
    }
    missing_keys <- setdiff(required_keys, coefficient_names)
    if (length(missing_keys) > 0L) {
      .nsaid_outcome_abort(
        "%s Cox model is missing reference-mapped coefficient(s) for covariate ID(s) [%s] (terms: %s).",
        label,
        paste(as.character(missing_keys), collapse = ", "),
        paste(names(required_keys), collapse = ", ")
      )
    }
    coefficient_lookup <- stats::setNames(
      numeric(length(required_keys)), names(required_keys)
    )
    for (term in names(required_keys)) {
      key <- required_keys[[term]]
      value <- coefficients[[key]]
      if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
          !is.finite(value)) {
        .nsaid_outcome_abort(
          "%s Cox model coefficient for covariate ID %s (term '%s') must be one finite numeric value.",
          label, key, term
        )
      }
      coefficient_lookup[[term]] <- as.numeric(value)
    }
    beta_cm_std <- c(
      treatment = log_hr,
      age = unname(coefficient_lookup[["age"]]) * (age_sd / age_max)
    )
    for (term in binary_names) {
      beta_cm_std[[term]] <- unname(coefficient_lookup[[term]])
    }
    if (length(reference_terms) != length(beta_cm_std) ||
        !setequal(reference_terms, names(beta_cm_std))) {
      .nsaid_outcome_abort(
        "%s Cox model reference design columns [%s] must match standardized terms [%s].",
        label,
        paste(reference_terms, collapse = ", "),
        paste(names(beta_cm_std), collapse = ", ")
      )
    }
    if (length(reference$beta) != length(beta_cm_std) ||
        !setequal(reference_beta_names, names(beta_cm_std))) {
      .nsaid_outcome_abort(
        "%s Cox model reference beta terms [%s] must match standardized terms [%s].",
        label,
        paste(reference_beta_names, collapse = ", "),
        paste(names(beta_cm_std), collapse = ", ")
      )
    }
    beta_cm_std <- beta_cm_std[reference_terms]
    for (term in names(beta_cm_std)) {
      reference_value <- reference$beta[[term]]
      if (!is.numeric(reference_value) || length(reference_value) != 1L ||
          is.na(reference_value) || !is.finite(reference_value)) {
        .nsaid_outcome_abort(
          "%s Cox model reference coefficient for term '%s' must be one finite numeric value.",
          label, term
        )
      }
      reference_value <- as.numeric(reference_value)
      tolerance <- 1e-3 * max(1, abs(reference_value))
      if (!is.finite(beta_cm_std[[term]]) ||
          abs(beta_cm_std[[term]] - reference_value) > tolerance) {
        .nsaid_outcome_abort(
          "%s Cox model rescaled Cyclops coefficient for term '%s' (%.6g) disagrees with the independent Breslow reference coefficient (%.6g) (difference %.6g, tolerance %.6g).",
          label, term, beta_cm_std[[term]], reference_value,
          abs(beta_cm_std[[term]] - reference_value), tolerance
        )
      }
    }

    evaluated_cm <- .eval_breslow_cox(
      beta_cm_std, reference$X, reference$time, reference$status
    )
    score_tolerance <- 1e-3 * max(1, reference_n_events)
    max_score <- max(abs(evaluated_cm$score))
    if (!is.finite(max_score) || max_score > score_tolerance) {
      .nsaid_outcome_abort(
        "%s Cox model Cyclops fitted estimate is not stationary under the exact Breslow score: max |score| %.6g exceeds tolerance %.6g (terms: %s).",
        label, max_score, score_tolerance,
        paste(
          sprintf("%s=%.6g", reference_terms, evaluated_cm$score),
          collapse = ", "
        )
      )
    }
    .check_positive_definite_info(
      evaluated_cm$info, reference_terms,
      "Adjusted Cyclops fit observed Fisher information",
      min_eig = 1e-6, min_ratio = 1e-6
    )
  }

  .verify_nsaid_cox_profile_ci(
    reference = reference,
    label = label,
    log_lb = log_lb,
    log_ub = log_ub,
    cutoff_tol = 1e-2
  )
  invisible(TRUE)
}

summarize_nsaid_cox_fit <- function(
    model, label, expected_covariate_ids, arm_summary, reference = NULL,
    follow_up_mode = "on_treatment", risk_window_start = 1L) {
  if (!is.character(label) || length(label) != 1L || !label %in% c("Adjusted", "Crude")) {
    .nsaid_outcome_abort("label must be either 'Adjusted' or 'Crude'.")
  }
  validated_mode <- .nsaid_outcome_validate_follow_up_mode(follow_up_mode)
  validated_risk_start <- .nsaid_outcome_validate_risk_window_start(
    risk_window_start
  )
  if (identical(label, "Crude")) {
    if (length(expected_covariate_ids) != 0L) {
      .nsaid_outcome_abort(
        "%s model requires 0 expected adjustment covariate IDs; found %d.",
        label, length(expected_covariate_ids)
      )
    }
    expected_ids <- integer(0L)
  } else {
    if (!is.numeric(expected_covariate_ids) ||
        length(expected_covariate_ids) < 1L ||
        anyNA(expected_covariate_ids) ||
        any(!is.finite(expected_covariate_ids)) ||
        any(expected_covariate_ids <= 0) ||
        any(expected_covariate_ids != floor(expected_covariate_ids)) ||
        any(expected_covariate_ids > .Machine$integer.max)) {
      .nsaid_outcome_abort(
        "%s model requires at least one finite positive whole-number expected adjustment covariate ID within integer range; found %s.",
        label,
        if (length(expected_covariate_ids) == 0L) {
          "<none>"
        } else {
          paste(as.character(expected_covariate_ids), collapse = ", ")
        }
      )
    }
    duplicate_index <- which(duplicated(expected_covariate_ids))
    if (length(duplicate_index) > 0L) {
      .nsaid_outcome_abort(
        "%s model requires distinct expected adjustment covariate IDs; duplicate %s found.",
        label,
        format(
          expected_covariate_ids[[duplicate_index[[1L]]]],
          trim = TRUE, scientific = FALSE
        )
      )
    }
    expected_ids <- as.integer(expected_covariate_ids)
  }
  arms <- .nsaid_outcome_arms(arm_summary)
  arm_context <- paste(
    sprintf(
      "%s (%d subjects, %d events)",
      arms$arm, as.integer(arms$n_at_risk), as.integer(arms$n_events)
    ),
    collapse = "; "
  )

  status <- model$outcomeModelStatus
  if (!identical(status, "OK")) {
    status_text <- if (length(status) == 0L) "<missing>" else paste(as.character(status), collapse = ", ")
    .nsaid_outcome_abort(
      "%s Cox model did not return status 'OK'; status was '%s' (arms: %s).",
      label, status_text, arm_context
    )
  }

  treatment_id <- model$outcomeModelTreatmentVarId
  if (!is.numeric(treatment_id) || length(treatment_id) != 1L || is.na(treatment_id) ||
      !is.finite(treatment_id) || treatment_id != floor(treatment_id)) {
    .nsaid_outcome_abort("%s Cox model has an invalid outcomeModelTreatmentVarId.", label)
  }
  if (any(treatment_id == expected_ids)) {
    .nsaid_outcome_abort(
      "%s Cox model treatment term ID %s conflicts with a planned adjustment covariate ID [%s].",
      label, treatment_id, paste(expected_ids, collapse = ", ")
    )
  }
  treatment_key <- as.character(treatment_id)
  expected_keys <- c(treatment_key, as.character(expected_ids))
  coefficients <- model$outcomeModelCoefficients
  coefficient_names <- names(coefficients)
  duplicate_terms <- unique(coefficient_names[duplicated(coefficient_names)])
  missing_terms <- setdiff(expected_keys, coefficient_names)
  unexpected_terms <- setdiff(coefficient_names, expected_keys)
  if (!is.numeric(coefficients) || is.null(coefficient_names) ||
      anyNA(coefficient_names) || any(!nzchar(coefficient_names)) ||
      length(duplicate_terms) > 0L || length(missing_terms) > 0L ||
      length(unexpected_terms) > 0L) {
    .nsaid_outcome_abort(
      "%s Cox model coefficient terms must be named, unique, and match planned terms: missing [%s], unexpected [%s], duplicate [%s]; expected [%s], observed [%s].",
      label, paste(missing_terms, collapse = ", "), paste(unexpected_terms, collapse = ", "),
      paste(duplicate_terms, collapse = ", "), paste(expected_keys, collapse = ", "),
      paste(coefficient_names, collapse = ", ")
    )
  }
  if (any(!is.finite(coefficients))) {
    .nsaid_outcome_abort("%s Cox model coefficients must all be finite.", label)
  }
  treatment_coefficient <- unname(coefficients[[treatment_key]])

  risk <- c(target = as.numeric(arms$n_at_risk[[1L]]), comparator = as.numeric(arms$n_at_risk[[2L]]))
  events <- c(target = as.numeric(arms$n_events[[1L]]), comparator = as.numeric(arms$n_events[[2L]]))
  count_specs <- list(
    populationCounts = list(
      table = model$populationCounts,
      expected = c(
        targetPersons = risk[["target"]], targetExposures = risk[["target"]],
        comparatorPersons = risk[["comparator"]], comparatorExposures = risk[["comparator"]]
      ),
      arms = c(
        targetPersons = 1L, targetExposures = 1L,
        comparatorPersons = 2L, comparatorExposures = 2L
      ),
      quantity = "at-risk subjects"
    ),
    outcomeCounts = list(
      table = model$outcomeCounts,
      expected = c(targetOutcomes = events[["target"]], comparatorOutcomes = events[["comparator"]]),
      arms = c(targetOutcomes = 1L, comparatorOutcomes = 2L),
      quantity = "recorded GI bleeding events"
    )
  )
  for (table_name in names(count_specs)) {
    spec <- count_specs[[table_name]]
    fields <- names(spec$expected)
    if (!is.data.frame(spec$table) || nrow(spec$table) != 1L || !all(fields %in% names(spec$table))) {
      .nsaid_outcome_abort(
        "%s Cox model %s must contain one row with fields %s.",
        label, table_name, paste(fields, collapse = ", ")
      )
    }
    observed <- vapply(fields, function(field) as.numeric(spec$table[[field]][[1L]]), numeric(1))
    bad <- fields[is.na(observed) | observed != spec$expected]
    if (length(bad) > 0L) {
      field <- bad[[1L]]
      arm_index <- spec$arms[[field]]
      .nsaid_outcome_abort(
        "%s Cox model count check failed for arm '%s' (cohort_definition_id %s): %s$%s is %s, expected %s %s from arm_summary.",
        label, arms$arm[[arm_index]], arms$cohort_definition_id[[arm_index]], table_name,
        field, observed[[field]], spec$expected[[field]], spec$quantity
      )
    }
  }

  log_hr <- stats::coef(model)
  if (!is.numeric(log_hr) || length(log_hr) != 1L || !is.finite(log_hr)) {
    .nsaid_outcome_abort("%s Cox model stats::coef(model) must be one finite log hazard ratio.", label)
  }
  log_hr <- as.numeric(log_hr)
  if (!isTRUE(abs(log_hr - treatment_coefficient) <= 1e-8 * max(1, abs(treatment_coefficient)))) {
    .nsaid_outcome_abort(
      "%s Cox model stats::coef estimate %s does not agree with named treatment coefficient %s for term %s.",
      label, log_hr, treatment_coefficient, treatment_key
    )
  }
  log_ci <- stats::confint(model, level = 0.95)
  if (!is.numeric(log_ci) || length(log_ci) != 2L || any(!is.finite(log_ci))) {
    .nsaid_outcome_abort(
      "%s Cox model log-scale 95%% confidence interval must contain two finite bounds.", label
    )
  }
  log_lb <- as.numeric(log_ci[[1L]])
  log_ub <- as.numeric(log_ci[[2L]])
  if (!(log_lb < log_ub) || log_hr < log_lb || log_hr > log_ub) {
    .nsaid_outcome_abort(
      "%s Cox model log-scale 95%% confidence interval must be ordered and contain the estimate %s: [%s, %s].",
      label, log_hr, log_lb, log_ub
    )
  }
  hazard_ratio <- exp(log_hr)
  ci_lower <- exp(log_lb)
  ci_upper <- exp(log_ub)
  values <- c(hazard_ratio, ci_lower, ci_upper)
  if (any(!is.finite(values)) || any(values <= 0) || !(ci_lower < ci_upper) ||
      hazard_ratio < ci_lower || hazard_ratio > ci_upper) {
    .nsaid_outcome_abort(
      "%s Cox model hazard ratio and 95%% confidence limits must be finite, strictly positive, and ordered (HR %s, 95%% CI [%s, %s]).",
      label, hazard_ratio, ci_lower, ci_upper
    )
  }

  loglik <- model$outcomeModelLogLikelihood
  if (!is.numeric(loglik) || length(loglik) != 1L || is.na(loglik) ||
      !is.finite(loglik)) {
    observed_loglik <- if (length(loglik) == 0L) {
      "<missing>"
    } else {
      paste(as.character(loglik), collapse = ", ")
    }
    .nsaid_outcome_abort(
      "%s Cox model outcomeModelLogLikelihood must be one finite numeric value; observed %s.",
      label, observed_loglik
    )
  }

  if (label == "Adjusted" &&
      !is.null(model$outcomeModelmainEffectEstimates)) {
    main_effects <- model$outcomeModelmainEffectEstimates
    required_fields <- c(
      "covariateId", "logRr", "logLb95", "logUb95", "seLogRr"
    )
    if (!is.data.frame(main_effects) ||
        !all(required_fields %in% names(main_effects))) {
      missing_fields <- setdiff(required_fields, names(main_effects))
      .nsaid_outcome_abort(
        "%s Cox model outcomeModelmainEffectEstimates must be a data.frame with columns [%s]; missing [%s].",
        label, paste(required_fields, collapse = ", "),
        paste(missing_fields, collapse = ", ")
      )
    }
    covariate_ids <- main_effects$covariateId
    if (!is.numeric(covariate_ids) || length(covariate_ids) < 1L ||
        anyNA(covariate_ids) || any(!is.finite(covariate_ids)) ||
        any(covariate_ids <= 0) ||
        any(covariate_ids != floor(covariate_ids)) ||
        any(covariate_ids > .Machine$integer.max) ||
        anyDuplicated(covariate_ids) > 0L) {
      .nsaid_outcome_abort(
        "%s Cox model outcomeModelmainEffectEstimates covariateId must contain distinct finite positive whole-number IDs with no duplicate covariate IDs; observed [%s].",
        label,
        if (length(covariate_ids) == 0L) {
          "<missing>"
        } else {
          paste(as.character(covariate_ids), collapse = ", ")
        }
      )
    }
    observed_main_ids <- as.integer(covariate_ids)
    missing_main_ids <- expected_ids[!(expected_ids %in% observed_main_ids)]
    unexpected_main_ids <- observed_main_ids[
      !(observed_main_ids %in% expected_ids)
    ]
    if (length(missing_main_ids) > 0L ||
        length(unexpected_main_ids) > 0L ||
        length(observed_main_ids) != length(expected_ids)) {
      .nsaid_outcome_abort(
        "%s Cox model outcomeModelmainEffectEstimates covariateId set must match planned IDs [%s] exactly; missing [%s], unexpected [%s].",
        label,
        paste(expected_ids, collapse = ", "),
        paste(missing_main_ids, collapse = ", "),
        paste(unexpected_main_ids, collapse = ", ")
      )
    }
    for (covariate_id in expected_ids) {
      matches <- which(
        !is.na(main_effects$covariateId) &
          as.character(main_effects$covariateId) == as.character(covariate_id)
      )
      if (length(matches) == 0L) {
        .nsaid_outcome_abort(
          "%s Cox model outcomeModelmainEffectEstimates is missing expected covariateId %s.",
          label, covariate_id
        )
      }
      if (length(matches) > 1L) {
        .nsaid_outcome_abort(
          "%s Cox model outcomeModelmainEffectEstimates has duplicate rows for covariateId %s.",
          label, covariate_id
        )
      }
      row_index <- matches[[1L]]
      parsed <- list()
      for (field in c("logRr", "logLb95", "logUb95", "seLogRr")) {
        column <- main_effects[[field]]
        value <- column[[row_index]]
        if (!is.numeric(column) || !is.numeric(value) ||
            length(value) != 1L || is.na(value) || !is.finite(value)) {
          bound_text <- if (field %in% c("logLb95", "logUb95")) {
            " confidence-interval bound"
          } else {
            ""
          }
          .nsaid_outcome_abort(
            "%s Cox model outcomeModelmainEffectEstimates covariateId %s has non-finite or missing%s %s value %s.",
            label, covariate_id, bound_text, field,
            if (length(value) == 0L) "<missing>" else paste(as.character(value), collapse = ", ")
          )
        }
        parsed[[field]] <- as.numeric(value)
      }
      if (parsed$seLogRr <= 0) {
        .nsaid_outcome_abort(
          "%s Cox model outcomeModelmainEffectEstimates covariateId %s must have a finite positive seLogRr; observed %s.",
          label, covariate_id, parsed$seLogRr
        )
      }
      if (!(parsed$logLb95 < parsed$logUb95) ||
          parsed$logRr < parsed$logLb95 ||
          parsed$logRr > parsed$logUb95) {
        .nsaid_outcome_abort(
          "%s Cox model outcomeModelmainEffectEstimates covariateId %s confidence-interval bounds [%s, %s] must be ordered and contain logRr %s.",
          label, covariate_id, parsed$logLb95, parsed$logUb95,
          parsed$logRr
        )
      }
    }
  }

  treatment_estimate <- model$outcomeModelTreatmentEstimate
  if (!is.data.frame(treatment_estimate) ||
      nrow(treatment_estimate) != 1L ||
      !("seLogRr" %in% names(treatment_estimate))) {
    .nsaid_outcome_abort(
      "%s Cox model outcomeModelTreatmentEstimate must be a one-row data.frame containing seLogRr.",
      label
    )
  }
  se_column <- treatment_estimate$seLogRr
  if (length(se_column) != 1L || !is.numeric(se_column) ||
      is.na(se_column) || !is.finite(se_column) || se_column <= 0) {
    .nsaid_outcome_abort(
      "%s Cox model outcomeModelTreatmentEstimate$seLogRr must be one finite positive numeric value; observed %s.",
      label,
      if (length(se_column) == 0L) {
        "<missing>"
      } else {
        paste(as.character(se_column), collapse = ", ")
      }
    )
  }
  se_log_hr <- as.double(se_column)
  expected_se <- (log_ub - log_lb) / (2 * stats::qnorm(0.975))
  se_tolerance <- 1e-6 * max(1, expected_se)
  if (abs(se_log_hr - expected_se) > se_tolerance) {
    .nsaid_outcome_abort(
      "%s Cox model outcomeModelTreatmentEstimate$seLogRr %.8g is inconsistent with the expected width derived from the lower and upper 95%% profile-likelihood confidence interval bounds (expected %.8g, difference %.8g, tolerance %.8g).",
      label, se_log_hr, expected_se, abs(se_log_hr - expected_se),
      se_tolerance
    )
  }

  if (!is.null(reference)) {
    .verify_nsaid_cox_fit_against_reference(
      model = model,
      label = label,
      expected_covariate_ids = expected_ids,
      reference = reference,
      log_hr = log_hr,
      log_lb = log_lb,
      log_ub = log_ub
    )
  }

  data.frame(
    model = label,
    follow_up_mode = validated_mode,
    risk_window_start = validated_risk_start,
    hazard_ratio = as.double(hazard_ratio),
    ci_95_lower = as.double(ci_lower),
    ci_95_upper = as.double(ci_upper),
    log_hr = as.double(log_hr),
    se_log_hr = as.double(se_log_hr),
    celecoxib_n = as.integer(arms$n_at_risk[[1L]]),
    celecoxib_events = as.integer(arms$n_events[[1L]]),
    comparator_n = as.integer(arms$n_at_risk[[2L]]),
    comparator_events = as.integer(arms$n_events[[2L]]),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

fit_nsaid_outcome_models <- function(study, record_coefficients = NULL) {
  if (!is.null(record_coefficients) && !is.function(record_coefficients)) {
    .nsaid_outcome_abort("record_coefficients must be NULL or a function.")
  }
  design <- .extract_nsaid_cox_design(study)
  expected_ids <- unname(design$planned_ids)

  adjusted_reference <- .fit_breslow_cox_reference(
    X = design$X_std,
    time = design$time,
    status = design$status,
    label = "Adjusted"
  )
  adjusted_reference$planned_ids <- design$planned_ids
  adjusted_reference$binary_names <- design$binary_names
  adjusted_reference$age_sd <- design$age_sd
  adjusted_reference$age_max <- design$age_max
  crude_reference <- .fit_breslow_cox_reference(
    X = design$X_std[, "treatment", drop = FALSE],
    time = design$time,
    status = design$status,
    label = "Crude"
  )

  make_args <- function(use_covariates, include_covariate_ids = NULL) {
    args <- list(
      modelType = "cox", stratified = FALSE, useCovariates = use_covariates,
      inversePtWeighting = FALSE, bootstrapCi = FALSE, profileBounds = NULL,
      prior = Cyclops::createPrior(priorType = "none", useCrossValidation = FALSE),
      control = Cyclops::createControl(
        threads = 1L, tolerance = 2e-07, noiseLevel = "quiet"
      )
    )
    if (!is.null(include_covariate_ids)) args$includeCovariateIds <- include_covariate_ids
    do.call(CohortMethod::createFitOutcomeModelArgs, args)
  }

  adjusted_model <- CohortMethod::fitOutcomeModel(
    population = study[["population"]],
    cohortMethodData = study[["cohort_method_data"]],
    fitOutcomeModelArgs = make_args(use_covariates = TRUE, include_covariate_ids = expected_ids)
  )
  adjusted_estimate <- summarize_nsaid_cox_fit(
    model = adjusted_model,
    label = "Adjusted",
    expected_covariate_ids = expected_ids,
    arm_summary = study[["arm_summary"]],
    reference = adjusted_reference,
    follow_up_mode = design$follow_up_mode,
    risk_window_start = design$risk_window_start
  )
  if (!is.null(record_coefficients)) {
    record_coefficients(
      model = "dag_adjusted_cox",
      outcome = "gi_bleeding",
      coefficients = adjusted_model$outcomeModelCoefficients,
      treatment_key = as.character(adjusted_model$outcomeModelTreatmentVarId)
    )
  }

  crude_model <- CohortMethod::fitOutcomeModel(
    population = study[["population"]],
    fitOutcomeModelArgs = make_args(use_covariates = FALSE)
  )
  crude_estimate <- summarize_nsaid_cox_fit(
    model = crude_model,
    label = "Crude",
    expected_covariate_ids = integer(0),
    arm_summary = study[["arm_summary"]],
    reference = crude_reference,
    follow_up_mode = design$follow_up_mode,
    risk_window_start = design$risk_window_start
  )
  if (!is.null(record_coefficients)) {
    record_coefficients(
      model = "crude_cox",
      outcome = "gi_bleeding",
      coefficients = crude_model$outcomeModelCoefficients,
      treatment_key = as.character(crude_model$outcomeModelTreatmentVarId)
    )
  }

  estimates <- rbind(adjusted_estimate, crude_estimate)
  rownames(estimates) <- NULL
  list(
    estimates = estimates,
    arm_summary = study[["arm_summary"]],
    adjusted_model = adjusted_model,
    crude_model = crude_model
  )
}
