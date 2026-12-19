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

.extract_nsaid_cox_design <- function(study) {
  cohort_method_data <- study$cohort_method_data
  if (!inherits(cohort_method_data, "CohortMethodData") ||
      !isTRUE(Andromeda::isValidAndromeda(cohort_method_data))) {
    .nsaid_outcome_abort("cohort_method_data must be a live CohortMethodData handle while the study callback runs.")
  }
  population <- study$population
  if (!is.list(attr(population, "metaData"))) {
    .nsaid_outcome_abort("population must retain its CohortMethod metadata.")
  }

  covariate_map <- study$covariate_map
  planned_nodes <- c(age = "Age at initiation", prior_ulcer = "Recorded prior peptic ulcer disease")
  planned_types <- c(age = "demographics", prior_ulcer = "capr")
  planned_ids <- stats::setNames(integer(2L), names(planned_nodes))
  for (name in names(planned_nodes)) {
    node <- planned_nodes[[name]]
    matches <- which(as.character(covariate_map$node) == node)
    if (length(matches) != 1L) {
      .nsaid_outcome_abort(
        "covariate_map must contain exactly one row for planned %s covariate node '%s'; found %d.",
        name, node, length(matches)
      )
    }
    row_index <- matches[[1L]]
    found_type <- as.character(covariate_map$binding_type[[row_index]])
    if (!identical(found_type, planned_types[[name]])) {
      .nsaid_outcome_abort(
        "covariate_map node '%s' (%s) must have binding_type '%s'; found '%s'.",
        node, name, planned_types[[name]], paste(found_type, collapse = ", ")
      )
    }
    covariate_id <- covariate_map$covariate_id[[row_index]]
    if (length(covariate_id) != 1L || is.na(covariate_id) ||
        !is.finite(covariate_id) || covariate_id <= 0 ||
        covariate_id != floor(covariate_id)) {
      .nsaid_outcome_abort(
        "covariate_map node '%s' (%s) must resolve to a finite positive whole-number covariate_id; found %s.",
        node, name, paste(as.character(covariate_id), collapse = ", ")
      )
    }
    planned_ids[[name]] <- as.integer(covariate_id)
  }
  if (planned_ids[["age"]] == planned_ids[["prior_ulcer"]]) {
    .nsaid_outcome_abort(
      "Planned age covariate '%s' and prior ulcer covariate '%s' must resolve to distinct IDs; both resolved to %s.",
      planned_nodes[["age"]], planned_nodes[["prior_ulcer"]], planned_ids[["age"]]
    )
  }

  arms <- .nsaid_outcome_arms(study$arm_summary)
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
  if (any(!is.finite(survival_time)) || any(survival_time <= 0)) {
    .nsaid_outcome_abort("population survivalTime must be finite and positive for every at-risk subject.")
  }

  arm_index <- ifelse(treatment == 1, 1L, 2L)
  risk_counts <- c(sum(arm_index == 1L), sum(arm_index == 2L))
  event_counts <- c(sum(outcome_count[arm_index == 1L]), sum(outcome_count[arm_index == 2L]))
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
        arm_label, as.integer(risk_counts[[index]]), as.integer(arms$n_at_risk[[index]])
      )
    }
    if (!isTRUE(event_counts[[index]] == arms$n_events[[index]])) {
      .nsaid_outcome_abort(
        "%s has %s population events but arm_summary n_events is %s.",
        arm_label, event_counts[[index]], arms$n_events[[index]]
      )
    }
  }

  covariates <- cohort_method_data$covariates |>
    dplyr::filter(.data$rowId %in% local(row_ids)) |>
    dplyr::select("rowId", "covariateId", "covariateValue") |>
    dplyr::collect() |>
    as.data.frame()
  age_id <- planned_ids[["age"]]
  ulcer_id <- planned_ids[["prior_ulcer"]]
  unexpected <- which(!(covariates$covariateId %in% planned_ids))
  if (length(unexpected) > 0L) {
    i <- unexpected[[1L]]
    .nsaid_outcome_abort(
      "Covariates for the population contain unexpected covariateId %s for rowId %s; only age (%s) and prior ulcer (%s) IDs are allowed.",
      covariates$covariateId[[i]], covariates$rowId[[i]], age_id, ulcer_id
    )
  }
  duplicate_pair <- duplicated(covariates[c("rowId", "covariateId")])
  if (any(duplicate_pair)) {
    i <- which(duplicate_pair)[[1L]]
    .nsaid_outcome_abort(
      "Covariates contain duplicate (rowId, covariateId) key: rowId %s, covariateId %s.",
      covariates$rowId[[i]], covariates$covariateId[[i]]
    )
  }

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
  bad_age <- which(!is.finite(ages) | ages <= 0)
  if (length(bad_age) > 0L) {
    i <- bad_age[[1L]]
    .nsaid_outcome_abort(
      "Age covariate %s must be finite and positive for every population rowId; observed %s for rowId %s.",
      age_id, ages[[i]], row_ids[[i]]
    )
  }
  ulcer_rows <- covariates[covariates$covariateId == ulcer_id, , drop = FALSE]
  bad_ulcer <- which(!is.finite(ulcer_rows$covariateValue) | ulcer_rows$covariateValue != 1)
  if (length(bad_ulcer) > 0L) {
    i <- bad_ulcer[[1L]]
    .nsaid_outcome_abort(
      "Prior ulcer covariate %s must have value 1 for every emitted row; observed %s for rowId %s.",
      ulcer_id, ulcer_rows$covariateValue[[i]], ulcer_rows$rowId[[i]]
    )
  }
  ulcer <- as.integer(row_ids %in% ulcer_rows$rowId)

  if (length(unique(ages)) < 2L) {
    .nsaid_outcome_abort(
      "Age covariate %s has no variation in the population; the age adjustment term is degenerate and unestimable.",
      age_id
    )
  }
  if (length(unique(ulcer)) < 2L) {
    .nsaid_outcome_abort(
      "Prior ulcer covariate %s has no variation in the population; the ulcer adjustment term is degenerate and unestimable.",
      ulcer_id
    )
  }
  for (level in c(0L, 1L)) {
    if (!any(outcome_count == 1 & ulcer == level)) {
      .nsaid_outcome_abort(
        "Prior ulcer covariate %s has no recorded GI bleeding events in level %d; the ulcer adjustment term is unestimable.",
        ulcer_id, level
      )
    }
  }
  design <- cbind(
    intercept = 1, treatment = treatment,
    age = (ages - mean(ages)) / stats::sd(ages), prior_ulcer = ulcer
  )
  if (qr(design)$rank < ncol(design)) {
    .nsaid_outcome_abort(
      "Adjustment design matrix (intercept, treatment, age covariate %s, prior ulcer covariate %s) is not full rank; age or ulcer is collinear or degenerate.",
      age_id, ulcer_id
    )
  }
  age_mean <- mean(ages)
  age_sd <- stats::sd(ages)
  age_max <- max(ages)
  X_std <- cbind(
    treatment = as.numeric(treatment),
    age = (ages - age_mean) / age_sd,
    prior_ulcer = as.numeric(ulcer)
  )
  colnames(X_std) <- c("treatment", "age", "prior_ulcer")
  time <- as.numeric(survival_time)
  status <- as.integer(outcome_count)

  info0_adj <- .eval_breslow_cox(numeric(3L), X_std, time, status)$info
  .check_positive_definite_info(
    info0_adj, colnames(X_std),
    "Adjusted Cox model event risk-set information (beta = 0)",
    min_eig = 1e-8, min_ratio = 1e-8
  )
  info0_crude <- .eval_breslow_cox(
    0, X_std[, 1L, drop = FALSE], time, status
  )$info
  .check_positive_definite_info(
    info0_crude, "treatment",
    "Crude Cox model event risk-set information (beta = 0)",
    min_eig = 1e-8, min_ratio = 1e-8
  )

  list(
    planned_ids = planned_ids,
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
      gregexpr("before variable\\s+([0-9]+)", warning_text,
        ignore.case = TRUE, perl = TRUE)
    )[[1L]]
    for (hit in hits) {
      index <- suppressWarnings(as.integer(
        sub("^.*?([0-9]+)\\s*$", "\\1", hit)
      ))
      if (!is.na(index) && index >= 1L && index <= p) {
        flagged_terms <- c(flagged_terms, terms[[index]])
      }
    }
  }
  flagged_terms <- unique(flagged_terms)

  if (is.null(fit) || length(captured_warnings) > 0L) {
    captured_text <- c(
      if (!is.null(captured_error)) captured_error else character(0),
      captured_warnings
    )
    term_text <- if (length(flagged_terms) > 0L) {
      sprintf(" for covariate(s) [%s]", paste(flagged_terms, collapse = ", "))
    } else {
      ""
    }
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow finite-MLE validation%s: risk-set separation / monotone likelihood / non-convergence / singular information; the fit is unidentifiable or has no finite maximum. Captured: %s",
      label, term_text,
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
    term_text <- if (length(flagged_terms) > 0L) {
      sprintf(" for covariate(s) [%s]", paste(flagged_terms, collapse = ", "))
    } else {
      ""
    }
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow finite-MLE validation%s: non-finite or missing coefficients from non-convergence or risk-set separation / monotone likelihood.",
      label, term_text
    )
  }
  beta_ref <- stats::setNames(beta_values, terms)

  variance_matrix <- fit$var
  if (!is.matrix(variance_matrix) ||
      !identical(dim(variance_matrix), c(p, p)) ||
      any(!is.finite(variance_matrix))) {
    term_text <- if (length(flagged_terms) > 0L) {
      sprintf(" for covariate(s) [%s]", paste(flagged_terms, collapse = ", "))
    } else {
      ""
    }
    .nsaid_outcome_abort(
      "%s Cox model failed independent Breslow finite-MLE validation%s: non-finite or singular coefficient variance matrix (non-convergence or singular information).",
      label, term_text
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
    reference, label, log_lb, log_ub, cutoff_tol = 5e-3) {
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
  if (!is.list(reference) || is.null(reference$beta) ||
      is.null(reference$loglik) || is.null(reference$beta[["treatment"]])) {
    .nsaid_outcome_abort(
      "%s Cox model reference must contain named treatment beta and loglik.",
      label
    )
  }
  model_loglik <- model$outcomeModelLogLikelihood
  if (!is.numeric(model_loglik) || length(model_loglik) != 1L ||
      is.na(model_loglik) || !is.finite(model_loglik)) {
    .nsaid_outcome_abort(
      "%s Cox model outcomeModelLogLikelihood must be one finite numeric value during reference verification.",
      label
    )
  }
  reference_loglik <- as.numeric(reference$loglik)
  if (!is.finite(reference_loglik)) {
    .nsaid_outcome_abort(
      "%s Cox model independent Breslow reference log-likelihood is non-finite.",
      label
    )
  }
  loglik_tolerance <- 1e-4 * max(1, abs(reference_loglik))
  if (abs(model_loglik - reference_loglik) > loglik_tolerance) {
    .nsaid_outcome_abort(
      "%s Cox model Cyclops log-likelihood %.6g disagrees with the independent Breslow reference log-likelihood %.6g (difference %.6g, tolerance %.6g).",
      label, model_loglik, reference_loglik,
      abs(model_loglik - reference_loglik), loglik_tolerance
    )
  }

  reference_treatment <- as.numeric(reference$beta[["treatment"]])
  if (!is.finite(reference_treatment)) {
    .nsaid_outcome_abort(
      "%s Cox model independent Breslow reference treatment coefficient is non-finite.",
      label
    )
  }
  treatment_tolerance <- 1e-4 * max(1, abs(reference_treatment))
  if (abs(log_hr - reference_treatment) > treatment_tolerance) {
    .nsaid_outcome_abort(
      "%s Cox model Cyclops treatment log HR %.6g disagrees with the independent Breslow reference %.6g (difference %.6g, tolerance %.6g).",
      label, log_hr, reference_treatment,
      abs(log_hr - reference_treatment), treatment_tolerance
    )
  }

  if (identical(label, "Adjusted")) {
    planned_ids <- reference$planned_ids
    if (is.null(planned_ids) || is.null(names(planned_ids)) ||
        !all(c("age", "prior_ulcer") %in% names(planned_ids)) ||
        anyNA(planned_ids[c("age", "prior_ulcer")])) {
      .nsaid_outcome_abort(
        "%s Cox model reference must provide named planned_ids for age and prior_ulcer.",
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
    ulcer_key <- as.character(planned_ids[["prior_ulcer"]])
    if (is.null(coefficients) || is.null(names(coefficients)) ||
        !all(c(age_key, ulcer_key) %in% names(coefficients))) {
      .nsaid_outcome_abort(
        "%s Cox model is missing reference-mapped coefficient(s) for covariate IDs age %s and/or prior_ulcer %s.",
        label, age_key, ulcer_key
      )
    }
    beta_cm_std <- c(
      treatment = log_hr,
      age = unname(coefficients[[age_key]]) * (age_sd / age_max),
      prior_ulcer = unname(coefficients[[ulcer_key]])
    )
    reference_terms <- colnames(reference$X)
    if (is.null(reference_terms) ||
        !all(names(beta_cm_std) %in% reference_terms) ||
        !all(reference_terms %in% names(beta_cm_std))) {
      .nsaid_outcome_abort(
        "%s Cox model reference design columns [%s] must match standardized terms [%s].",
        label, paste(reference_terms, collapse = ", "),
        paste(names(beta_cm_std), collapse = ", ")
      )
    }
    beta_cm_std <- beta_cm_std[reference_terms]
    for (term in names(beta_cm_std)) {
      reference_value <- as.numeric(reference$beta[[term]])
      tolerance <- 1e-3 * max(1, abs(reference_value))
      if (!is.finite(beta_cm_std[[term]]) ||
          !is.finite(reference_value) ||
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
    score_tolerance <- 1e-3 * max(1, reference$n_events)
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
    cutoff_tol = 5e-3
  )
  invisible(TRUE)
}

summarize_nsaid_cox_fit <- function(
    model, label, expected_covariate_ids, arm_summary, reference = NULL) {
  if (!is.character(label) || length(label) != 1L || !label %in% c("Adjusted", "Crude")) {
    .nsaid_outcome_abort("label must be either 'Adjusted' or 'Crude'.")
  }
  expected_count <- if (label == "Adjusted") 2L else 0L
  if (length(expected_covariate_ids) != expected_count || anyNA(expected_covariate_ids) ||
      anyDuplicated(expected_covariate_ids) > 0L) {
    .nsaid_outcome_abort(
      "%s model requires %d distinct expected adjustment covariate ID(s); found %d.",
      label, expected_count, length(expected_covariate_ids)
    )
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
  if (any(treatment_id == expected_covariate_ids)) {
    .nsaid_outcome_abort(
      "%s Cox model treatment term ID %s conflicts with a planned adjustment covariate ID [%s].",
      label, treatment_id, paste(expected_covariate_ids, collapse = ", ")
    )
  }
  treatment_key <- as.character(treatment_id)
  expected_keys <- c(treatment_key, as.character(expected_covariate_ids))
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
    for (covariate_id in expected_covariate_ids) {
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

  if (!is.null(reference)) {
    .verify_nsaid_cox_fit_against_reference(
      model = model,
      label = label,
      expected_covariate_ids = expected_covariate_ids,
      reference = reference,
      log_hr = log_hr,
      log_lb = log_lb,
      log_ub = log_ub
    )
  }

  data.frame(
    model = label, hazard_ratio = hazard_ratio, ci_95_lower = ci_lower,
    ci_95_upper = ci_upper, celecoxib_n = as.integer(arms$n_at_risk[[1L]]),
    celecoxib_events = as.integer(arms$n_events[[1L]]),
    comparator_n = as.integer(arms$n_at_risk[[2L]]),
    comparator_events = as.integer(arms$n_events[[2L]]),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

fit_nsaid_outcome_models <- function(study) {
  design <- .extract_nsaid_cox_design(study)
  expected_ids <- unname(design$planned_ids)

  adjusted_reference <- .fit_breslow_cox_reference(
    X = design$X_std,
    time = design$time,
    status = design$status,
    label = "Adjusted"
  )
  adjusted_reference$planned_ids <- design$planned_ids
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
    population = study$population,
    cohortMethodData = study$cohort_method_data,
    fitOutcomeModelArgs = make_args(use_covariates = TRUE, include_covariate_ids = expected_ids)
  )
  adjusted_estimate <- summarize_nsaid_cox_fit(
    model = adjusted_model,
    label = "Adjusted",
    expected_covariate_ids = expected_ids,
    arm_summary = study$arm_summary,
    reference = adjusted_reference
  )

  crude_model <- CohortMethod::fitOutcomeModel(
    population = study$population,
    fitOutcomeModelArgs = make_args(use_covariates = FALSE)
  )
  crude_estimate <- summarize_nsaid_cox_fit(
    model = crude_model,
    label = "Crude",
    expected_covariate_ids = integer(0),
    arm_summary = study$arm_summary,
    reference = crude_reference
  )

  estimates <- rbind(adjusted_estimate, crude_estimate)
  rownames(estimates) <- NULL
  list(estimates = estimates, arm_summary = study$arm_summary)
}
