# Project entry points for the NSAID / GI-bleed causal graph.
#
# Sourcing this file has no execution side effects. The public entry points are
# read_graph_spec(), build_causal_graph() and summarise_adjustment().

.causalgraph_pin <- "a478b92e06af0ebaca03e4f1c4754281b8fb54a4"
.omopsim_pin <- "6705c783f294bec274325bd7cc76474c6d104ab4"
.nsaid_exposure <- "NSAID choice"
.gi_outcome <- "True GI bleed within 365 days"

.node_columns <- c(
  "node", "layer", "timing", "definition", "role", "cdm_field",
  "oracle_access", "oracle_source", "baseline_candidate", "show_compact",
  "concept_id", "domain", "source_ref"
)
.edge_columns <- c("cause", "effect", "basis", "source_ref", "rationale")
.node_layers <- c("structural", "recorded", "protocol")
.node_timings <- c(
  "fixed", "pre_choice", "index", "trajectory", "follow_up", "derived"
)
.node_roles <- c("exposure", "outcome", "none")
.oracle_access_values <- c("cdm", "export", "internal", "unavailable")
.edge_bases <- c("dgp", "summary", "protocol")
.omop_domains <- c(
  "Condition", "Drug", "Procedure", "Measurement", "Observation",
  "Device", "Visit", "Specimen", "Note", "Death", "Demographics",
  "Metadata", "Type Concept", "Unit", "Currency", "Cost",
  "Provider", "Plan", "Sponsor", "Race", "Gender", "Ethnicity",
  "Geography", "Regimen", "Route", "Spec Anatomic Site",
  "Spec Disease Status", "Episode", "Relationship", "Revenue Code",
  "Place of Service", "Language", "Visit Detail", "Meas Value",
  "Condition Status", "Drug Exposure", "Drug Era", "Dose Era",
  "Condition Era"
)

.abort <- function(message, ...) {
  stop(sprintf(message, ...), call. = FALSE)
}

.sha256_file <- function(path) {
  bytes <- readBin(path, what = "raw", n = file.info(path)$size)
  paste0(openssl::sha256(bytes))
}

.read_graph_csv <- function(path, expected_columns, label) {
  data <- utils::read.csv(
    file = path,
    header = TRUE,
    colClasses = "character",
    check.names = FALSE,
    na.strings = "NA",
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
  if (!identical(names(data), expected_columns)) {
    missing <- setdiff(expected_columns, names(data))
    extra <- setdiff(names(data), expected_columns)
    .abort(
      "%s has wrong columns. Missing: %s. Unexpected: %s.",
      label,
      if (length(missing)) paste(missing, collapse = ", ") else "<none>",
      if (length(extra)) paste(extra, collapse = ", ") else "<none>"
    )
  }
  data
}

.coerce_integer_column <- function(values, field, label) {
  out <- rep(NA_integer_, length(values))
  present <- !is.na(values)
  if (any(present)) {
    text <- trimws(values[present])
    if (any(!grepl("^[0-9]+$", text))) {
      .abort(
        "%s: field '%s' must be an integer or NA; offending value(s): %s.",
        label, field, paste(unique(text[!grepl("^[0-9]+$", text)]), collapse = ", ")
      )
    }
    parsed <- suppressWarnings(as.integer(text))
    if (anyNA(parsed)) {
      .abort("%s: field '%s' contains an integer outside the supported range.", label, field)
    }
    if (any(parsed <= 0L)) {
      .abort("%s: field '%s' must contain positive concept identifiers or NA.", label, field)
    }
    out[present] <- parsed
  }
  out
}

.coerce_logical_column <- function(values, field, label) {
  out <- rep(NA, length(values))
  present <- !is.na(values)
  if (any(present)) {
    text <- trimws(values[present])
    bad <- !text %in% c("TRUE", "FALSE")
    if (any(bad)) {
      .abort(
        "%s: field '%s' must be TRUE, FALSE or NA; offending value(s): %s.",
        label, field, paste(unique(text[bad]), collapse = ", ")
      )
    }
    out[present] <- text == "TRUE"
  }
  out
}

.empty_to_na <- function(values) {
  values[!is.na(values) & !nzchar(trimws(values))] <- NA_character_
  values
}

.coerce_nodes <- function(nodes, label) {
  nodes$node <- .empty_to_na(nodes$node)
  nodes$layer <- .empty_to_na(nodes$layer)
  nodes$timing <- .empty_to_na(nodes$timing)
  nodes$role <- .empty_to_na(nodes$role)
  nodes$cdm_field <- .empty_to_na(nodes$cdm_field)
  nodes$oracle_access <- .empty_to_na(nodes$oracle_access)
  nodes$oracle_source <- .empty_to_na(nodes$oracle_source)
  nodes$domain <- .empty_to_na(nodes$domain)
  nodes$source_ref <- .empty_to_na(nodes$source_ref)
  nodes$definition <- .empty_to_na(nodes$definition)
  nodes$baseline_candidate <- .coerce_logical_column(
    nodes$baseline_candidate, "baseline_candidate", label
  )
  nodes$show_compact <- .coerce_logical_column(
    nodes$show_compact, "show_compact", label
  )
  nodes$concept_id <- .coerce_integer_column(nodes$concept_id, "concept_id", label)
  nodes
}

.coerce_edges <- function(edges, label) {
  edges$cause <- .empty_to_na(edges$cause)
  edges$effect <- .empty_to_na(edges$effect)
  edges$basis <- .empty_to_na(edges$basis)
  edges$source_ref <- .empty_to_na(edges$source_ref)
  edges$rationale <- .empty_to_na(edges$rationale)
  edges
}

.spec_value <- function(spec, path) {
  value <- spec
  for (key in path) {
    if (!is.list(value) || is.null(value[[key]])) {
      return(NULL)
    }
    value <- value[[key]]
  }
  value
}

.check_spec_value <- function(spec, path, expected, label) {
  actual <- .spec_value(spec, path)
  if (is.null(actual) || length(actual) != 1L || !identical(actual, expected)) {
    .abort(
      "graph/omopsim-spec.json: key '%s' must be %s; got %s.",
      paste(path, collapse = "."),
      deparse(expected),
      if (is.null(actual)) "<missing>" else deparse(actual)
    )
  }
  invisible(TRUE)
}

.check_spec_length <- function(spec, path, expected_length, label) {
  actual <- .spec_value(spec, path)
  if (is.null(actual) || length(actual) != expected_length) {
    .abort(
      "graph/omopsim-spec.json: key '%s' must have length %d.",
      paste(path, collapse = "."), expected_length
    )
  }
  invisible(TRUE)
}

.check_spec_empty <- function(spec, path) {
  actual <- .spec_value(spec, path)
  if (!is.null(actual) && length(actual) != 0L) {
    .abort(
      "graph/omopsim-spec.json: key '%s' must be empty.",
      paste(path, collapse = ".")
    )
  }
  invisible(TRUE)
}

.validate_simulator_spec <- function(simulator_spec) {
  if (!is.list(simulator_spec) || is.null(names(simulator_spec))) {
    .abort("graph/omopsim-spec.json: the JSON root must be a named object.")
  }

  .check_spec_value(simulator_spec, c("schema_version"), 1L)
  .check_spec_value(simulator_spec, c("dgp_version"), 3L)
  .check_spec_value(simulator_spec, c("cdm_version"), "5.4")
  .check_spec_value(simulator_spec, c("seed"), 42L)
  .check_spec_value(simulator_spec, c("chunk_size"), 8192L)
  .check_spec_value(simulator_spec, c("allow_int64_keys"), FALSE)
  .check_spec_value(simulator_spec, c("population", "n"), 10000L)
  .check_spec_value(simulator_spec, c("population", "calendar_start"), "2016-01-01")
  .check_spec_value(simulator_spec, c("population", "calendar_end"), "2024-12-31")
  .check_spec_value(simulator_spec, c("population", "age_dist"), "general_adult")
  .check_spec_value(simulator_spec, c("population", "female_fraction"), 0.51)
  .check_spec_value(simulator_spec, c("population", "deprivation_std"), 1)
  .check_spec_value(simulator_spec, c("population", "age_shift_years"), 0)
  .check_spec_value(simulator_spec, c("population", "person_id_offset"), 0L)
  .check_spec_length(simulator_spec, c("population", "latent_shift"), 5L)
  .check_spec_value(simulator_spec, c("clinical", "model"), "general_population")
  .check_spec_value(simulator_spec, c("clinical", "unmeasured_confounding"), 0.5)
  .check_spec_value(simulator_spec, c("clinical", "chronic_recognition_lag_days"), 0)
  .check_spec_value(simulator_spec, c("clinical", "baseline_hazard_multiplier"), 1)
  .check_spec_empty(simulator_spec, c("clinical", "overrides"))
  .check_spec_empty(simulator_spec, c("clinical", "custom_tcos"))
  .check_spec_empty(simulator_spec, c("clinical", "effects"))
  .check_spec_empty(simulator_spec, c("clinical", "calendar_shocks"))
  .check_spec_value(simulator_spec, c("clinical", "causal_scenario", "enabled"), FALSE)
  .check_spec_value(simulator_spec, c("clinical", "drug_utilization", "enabled"), FALSE)
  .check_spec_value(simulator_spec, c("clinical", "sccs", "enabled"), FALSE)
  .check_spec_value(simulator_spec, c("clinical", "nonlinear_hazards", "enabled"), FALSE)
  .check_spec_value(simulator_spec, c("site", "name"), "gp")
  .check_spec_value(simulator_spec, c("site", "observation_mode"), "registration")
  .check_spec_value(simulator_spec, c("site", "discharge_coding_lag_days"), 14)
  .check_spec_value(simulator_spec, c("site", "median_obs_years"), 9)
  .check_spec_value(simulator_spec, c("site", "ltfu_frailty_slope"), 0.1)
  .check_spec_value(simulator_spec, c("site", "misclassification", "enabled"), FALSE)
  .check_spec_value(simulator_spec, c("site", "quirks", "day0_outcome_leakage_prob"), 0)
  .check_spec_value(simulator_spec, c("site", "quirks", "drop_death_table"), FALSE)
  .check_spec_value(simulator_spec, c("vocab", "tier"), "core")
  if (!is.null(.spec_value(simulator_spec, c("vocab", "path")))) {
    .abort("graph/omopsim-spec.json: key 'vocab.path' must be null for the bundled core vocabulary.")
  }
  if (!is.null(.spec_value(simulator_spec, c("site", "quirks", "truncate_lookback_days")))) {
    .abort("graph/omopsim-spec.json: the lookback truncation quirk must be disabled.")
  }
  invisible(TRUE)
}

.validate_nodes <- function(nodes, label = "graph/nodes.csv") {
  if (!is.data.frame(nodes) || !identical(names(nodes), .node_columns)) {
    .abort("%s does not have the required node columns.", label)
  }
  if (nrow(nodes) == 0L) {
    .abort("%s contains no nodes.", label)
  }
  required <- c(
    "node", "layer", "timing", "definition", "role", "oracle_access",
    "baseline_candidate", "show_compact", "source_ref"
  )
  for (field in required) {
    bad <- is.na(nodes[[field]]) | !nzchar(trimws(as.character(nodes[[field]])))
    if (any(bad)) {
      .abort(
        "%s: field '%s' is required and must be non-empty (row(s): %s).",
        label, field, paste(which(bad), collapse = ", ")
      )
    }
  }
  raw_names <- nodes$node
  nodes$node <- trimws(nodes$node)
  if (any(raw_names != nodes$node)) {
    .abort("%s: field 'node' must not have leading or trailing whitespace.", label)
  }
  if (anyDuplicated(nodes$node)) {
    .abort(
      "%s: field 'node' must be unique; duplicate(s): %s.",
      label, paste(unique(nodes$node[duplicated(nodes$node)]), collapse = ", ")
    )
  }
  if (any(grepl("__", nodes$node, fixed = TRUE))) {
    .abort("%s: field 'node' must not contain the pair-key delimiter '__'.", label)
  }
  if (any(!nodes$layer %in% .node_layers)) {
    .abort(
      "%s: field 'layer' has invalid value(s): %s.",
      label, paste(unique(nodes$layer[!nodes$layer %in% .node_layers]), collapse = ", ")
    )
  }
  if (any(!nodes$timing %in% .node_timings)) {
    .abort(
      "%s: field 'timing' has invalid value(s): %s.",
      label, paste(unique(nodes$timing[!nodes$timing %in% .node_timings]), collapse = ", ")
    )
  }
  if (any(!nodes$role %in% .node_roles)) {
    .abort(
      "%s: field 'role' has invalid value(s): %s.",
      label, paste(unique(nodes$role[!nodes$role %in% .node_roles]), collapse = ", ")
    )
  }
  if (any(!nodes$oracle_access %in% .oracle_access_values)) {
    .abort(
      "%s: field 'oracle_access' has invalid value(s): %s.",
      label, paste(unique(nodes$oracle_access[!nodes$oracle_access %in% .oracle_access_values]), collapse = ", ")
    )
  }
  if (anyNA(nodes$baseline_candidate) || anyNA(nodes$show_compact)) {
    .abort("%s: logical fields 'baseline_candidate' and 'show_compact' must not be NA.", label)
  }

  exposures <- nodes$node[nodes$role == "exposure"]
  outcomes <- nodes$node[nodes$role == "outcome"]
  if (!identical(exposures, .nsaid_exposure)) {
    .abort(
      "%s: exactly one exposure is required and it must be '%s'; got: %s.",
      label, .nsaid_exposure,
      if (length(exposures)) paste(exposures, collapse = ", ") else "<none>"
    )
  }
  if (!identical(outcomes, .gi_outcome)) {
    .abort(
      "%s: exactly one outcome is required and it must be '%s'; got: %s.",
      label, .gi_outcome,
      if (length(outcomes)) paste(outcomes, collapse = ", ") else "<none>"
    )
  }
  endpoints <- c(exposures, outcomes)
  if (any(nodes$baseline_candidate & nodes$node %in% endpoints)) {
    .abort("%s: an exposure or outcome must not be a baseline candidate.", label)
  }
  invalid_baseline <- nodes$baseline_candidate &
    !nodes$timing %in% c("fixed", "pre_choice")
  if (any(invalid_baseline)) {
    .abort(
      "%s: baseline_candidate = TRUE is only allowed for fixed or pre_choice nodes; offending node(s): %s.",
      label, paste(nodes$node[invalid_baseline], collapse = ", ")
    )
  }

  has_cdm <- !is.na(nodes$cdm_field)
  if (any(nodes$oracle_access == "cdm" & !has_cdm)) {
    .abort(
      "%s: oracle_access = 'cdm' requires a cdm_field; offending node(s): %s.",
      label, paste(nodes$node[nodes$oracle_access == "cdm" & !has_cdm], collapse = ", ")
    )
  }
  if (any(has_cdm & nodes$oracle_access != "cdm")) {
    .abort(
      "%s: a cdm_field is present but oracle_access is not 'cdm'; offending node(s): %s.",
      label, paste(nodes$node[has_cdm & nodes$oracle_access != "cdm"], collapse = ", ")
    )
  }
  needs_locator <- nodes$oracle_access %in% c("export", "internal")
  if (any(needs_locator & is.na(nodes$oracle_source))) {
    .abort(
      "%s: oracle_access 'export' or 'internal' requires an oracle_source; offending node(s): %s.",
      label, paste(nodes$node[needs_locator & is.na(nodes$oracle_source)], collapse = ", ")
    )
  }
  if (any(nodes$oracle_access == "unavailable" & !is.na(nodes$oracle_source))) {
    .abort("%s: oracle_access 'unavailable' must have oracle_source = NA.", label)
  }
  if (any(nodes$oracle_access == "cdm" & !is.na(nodes$oracle_source))) {
    .abort("%s: oracle_access 'cdm' must have oracle_source = NA.", label)
  }

  has_concept <- !is.na(nodes$concept_id)
  has_domain <- !is.na(nodes$domain)
  if (any(has_concept != has_domain)) {
    .abort(
      "%s: concept_id and domain must both be present or both be NA; offending node(s): %s.",
      label, paste(nodes$node[has_concept != has_domain], collapse = ", ")
    )
  }
  if (any(has_domain & !nodes$domain %in% .omop_domains)) {
    .abort(
      "%s: field 'domain' has invalid OMOP domain value(s): %s.",
      label, paste(unique(nodes$domain[has_domain & !nodes$domain %in% .omop_domains]), collapse = ", ")
    )
  }
  invisible(TRUE)
}

.validate_edges <- function(edges, nodes, label = "graph/edges.csv") {
  if (!is.data.frame(edges) || !identical(names(edges), .edge_columns)) {
    .abort("%s does not have the required edge columns.", label)
  }
  if (nrow(edges) == 0L) {
    .abort("%s contains no edges.", label)
  }
  for (field in .edge_columns) {
    bad <- is.na(edges[[field]]) | !nzchar(trimws(as.character(edges[[field]])))
    if (any(bad)) {
      .abort(
        "%s: field '%s' is required and must be non-empty (row(s): %s).",
        label, field, paste(which(bad), collapse = ", ")
      )
    }
  }
  unknown <- setdiff(c(edges$cause, edges$effect), nodes$node)
  if (length(unknown)) {
    .abort(
      "%s: edge endpoint(s) not present in nodes.csv: %s.",
      label, paste(sort(unique(unknown)), collapse = ", ")
    )
  }
  if (any(edges$cause == edges$effect)) {
    .abort(
      "%s: self-loop edge(s): %s.",
      label, paste(edges$cause[edges$cause == edges$effect], collapse = ", ")
    )
  }
  pair <- paste(edges$cause, edges$effect, sep = "__")
  if (anyDuplicated(pair)) {
    .abort(
      "%s: duplicate ordered pair(s): %s.",
      label, paste(unique(pair[duplicated(pair)]), collapse = ", ")
    )
  }
  if (any(!edges$basis %in% .edge_bases)) {
    .abort(
      "%s: field 'basis' has invalid value(s): %s.",
      label, paste(unique(edges$basis[!edges$basis %in% .edge_bases]), collapse = ", ")
    )
  }
  protocol <- edges$basis == "protocol"
  if (any(protocol & !grepl("^Study definition:", edges$source_ref))) {
    .abort(
      "%s: every protocol edge must cite a named rule in Study definition; offending edge(s): %s.",
      label, paste(pair[protocol & !grepl("^Study definition:", edges$source_ref)], collapse = ", ")
    )
  }
  data_edges <- edges$basis %in% c("dgp", "summary")
  if (any(data_edges & !grepl("rust/src/", edges$source_ref, fixed = TRUE))) {
    .abort(
      "%s: every dgp or summary edge must carry a pinned rust/src/ locator; offending edge(s): %s.",
      label, paste(pair[data_edges & !grepl("rust/src/", edges$source_ref, fixed = TRUE)], collapse = ", ")
    )
  }
  choice_parents <- edges$cause[edges$effect == .nsaid_exposure]
  parent_timing <- nodes$timing[match(choice_parents, nodes$node)]
  if (length(choice_parents) && any(!parent_timing %in% c("fixed", "pre_choice"))) {
    .abort(
      "%s: non-pre-choice parent(s) of '%s': %s.",
      label, .nsaid_exposure,
      paste(choice_parents[!parent_timing %in% c("fixed", "pre_choice")], collapse = ", ")
    )
  }
  invisible(TRUE)
}

validate_graph_spec <- function(nodes, edges, simulator_spec,
                                nodes_label = "graph/nodes.csv",
                                edges_label = "graph/edges.csv") {
  .validate_simulator_spec(simulator_spec)
  .validate_nodes(nodes, nodes_label)
  .validate_edges(edges, nodes, edges_label)
  invisible(TRUE)
}

read_graph_spec <- function(graph_dir = "graph") {
  if (!is.character(graph_dir) || length(graph_dir) != 1L ||
      is.na(graph_dir) || !nzchar(trimws(graph_dir))) {
    .abort("'graph_dir' must be a single non-empty character string.")
  }
  if (!dir.exists(graph_dir)) {
    .abort("Graph directory does not exist: %s.", graph_dir)
  }
  spec_path <- file.path(graph_dir, "omopsim-spec.json")
  nodes_path <- file.path(graph_dir, "nodes.csv")
  edges_path <- file.path(graph_dir, "edges.csv")
  missing <- c(spec_path, nodes_path, edges_path)[
    !file.exists(c(spec_path, nodes_path, edges_path))
  ]
  if (length(missing)) {
    .abort("Missing required graph file(s): %s.", paste(missing, collapse = ", "))
  }
  simulator_spec <- tryCatch(
    jsonlite::fromJSON(spec_path, simplifyVector = FALSE),
    error = function(error) {
      .abort(
        "Could not parse %s: %s", spec_path, conditionMessage(error)
      )
    }
  )
  nodes <- .coerce_nodes(
    .read_graph_csv(nodes_path, .node_columns, nodes_path),
    nodes_path
  )
  edges <- .coerce_edges(
    .read_graph_csv(edges_path, .edge_columns, edges_path),
    edges_path
  )
  validate_graph_spec(
    nodes = nodes,
    edges = edges,
    simulator_spec = simulator_spec,
    nodes_label = nodes_path,
    edges_label = edges_path
  )
  list(
    nodes = nodes,
    edges = edges,
    simulator_spec = simulator_spec,
    spec_sha256 = .sha256_file(spec_path)
  )
}

.check_causalgraph_provenance <- function(expected_sha = .causalgraph_pin) {
  if (!requireNamespace("CausalGraph", quietly = TRUE)) {
    .abort(
      "CausalGraph is not installed. Expected rekkasa/CausalGraph at %s.",
      expected_sha
    )
  }
  namespace <- asNamespace("CausalGraph")
  package_path <- getNamespaceInfo(namespace, "path")
  description_path <- file.path(package_path, "DESCRIPTION")
  if (!file.exists(description_path)) {
    .abort(
      "The loaded CausalGraph namespace has no DESCRIPTION at %s; expected rekkasa/CausalGraph at %s.",
      package_path, expected_sha
    )
  }
  description <- tryCatch(
    read.dcf(description_path),
    error = function(error) {
      .abort(
        "Could not read CausalGraph DESCRIPTION at %s: %s",
        description_path, conditionMessage(error)
      )
    }
  )
  fields <- stats::setNames(
    as.character(description[1L, ]),
    colnames(description)
  )
  expected <- c(
    RemoteType = "github",
    RemoteHost = "api.github.com",
    RemoteUsername = "rekkasa",
    RemoteRepo = "CausalGraph",
    RemoteSha = expected_sha
  )
  observed <- fields[names(expected)]
  observed[is.na(observed)] <- "<missing>"
  if (!identical(unname(observed), unname(expected))) {
    .abort(
      paste0(
        "The loaded CausalGraph package does not have the expected provenance.\n",
        "Expected: %s.\nObserved: %s.\nLoaded namespace path: %s."
      ),
      paste(sprintf("%s=%s", names(expected), expected), collapse = ", "),
      paste(sprintf("%s=%s", names(observed), observed), collapse = ", "),
      package_path
    )
  }
  invisible(fields)
}

.has_directed_path <- function(edges, from, to) {
  visited <- character(0)
  frontier <- from
  while (length(frontier)) {
    node <- frontier[[1L]]
    frontier <- frontier[-1L]
    if (identical(node, to)) {
      return(TRUE)
    }
    if (node %in% visited) {
      next
    }
    visited <- c(visited, node)
    frontier <- c(frontier, edges$effect[edges$cause == node])
  }
  FALSE
}

.build_view_nodes <- function(spec, compact) {
  keep <- rep(TRUE, nrow(spec$nodes))
  if (compact) {
    keep <- spec$nodes$show_compact
    endpoints <- c(.nsaid_exposure, .gi_outcome)
    missing <- setdiff(endpoints, spec$nodes$node[keep])
    if (length(missing)) {
      .abort(
        "The compact node set must contain both endpoints; missing: %s.",
        paste(missing, collapse = ", ")
      )
    }
  }
  nodes <- spec$nodes[keep, , drop = FALSE]
  edges <- spec$edges[
    spec$edges$cause %in% nodes$node & spec$edges$effect %in% nodes$node,
    ,
    drop = FALSE
  ]
  if (nrow(edges) == 0L) {
    .abort("The requested graph view contains no edges.")
  }
  list(nodes = nodes, edges = edges)
}

build_causal_graph <- function(spec, view, compact = FALSE) {
  .check_causalgraph_provenance()
  if (!is.list(spec) ||
      !all(c("nodes", "edges", "simulator_spec", "spec_sha256") %in% names(spec))) {
    .abort("'spec' must be the list returned by read_graph_spec().")
  }
  if (!is.character(view) || length(view) != 1L || is.na(view) ||
      !view %in% c("oracle", "omop")) {
    .abort("'view' must be exactly 'oracle' or 'omop'.")
  }
  if (!is.logical(compact) || length(compact) != 1L || is.na(compact)) {
    .abort("'compact' must be a single TRUE or FALSE value.")
  }
  validate_graph_spec(
    nodes = spec$nodes,
    edges = spec$edges,
    simulator_spec = spec$simulator_spec
  )
  view_data <- .build_view_nodes(spec, compact = compact)
  if (compact &&
      !.has_directed_path(view_data$edges, .nsaid_exposure, .gi_outcome)) {
    .abort(
      "The compact node set breaks the directed chain from '%s' to '%s'.",
      .nsaid_exposure, .gi_outcome
    )
  }

  graph <- CausalGraph::emptyCausalGraph(
    name = sprintf(
      "Celecoxib versus non-selective NSAIDs: %s%s view",
      view,
      if (compact) " compact" else " full"
    ),
    description = paste(
      "Simulator-informed DAG at omopsim",
      .omopsim_pin,
      "with availability asserted for the",
      view,
      "view."
    )
  )
  for (i in seq_len(nrow(view_data$nodes))) {
    row <- view_data$nodes[i, , drop = FALSE]
    graph <- CausalGraph::addNode(
      causalGraph = graph,
      name = row$node[[1L]],
      conceptId = row$concept_id[[1L]],
      domain = row$domain[[1L]]
    )
  }
  for (i in seq_len(nrow(view_data$edges))) {
    row <- view_data$edges[i, , drop = FALSE]
    evidence <- sprintf(
      "%s | %s | %s",
      row$basis[[1L]], row$source_ref[[1L]], row$rationale[[1L]]
    )
    graph <- tryCatch(
      CausalGraph::addCausal(
        causalGraph = graph,
        cause = row$cause[[1L]],
        effect = row$effect[[1L]],
        evidence = evidence
      ),
      error = function(error) {
        .abort(
          "Failed to add edge '%s' -> '%s' (%s). Evidence: %s. Error: %s",
          row$cause[[1L]], row$effect[[1L]], row$basis[[1L]],
          evidence, conditionMessage(error)
        )
      }
    )
  }

  graph <- CausalGraph::setExposure(graph, .nsaid_exposure)
  graph <- CausalGraph::setOutcome(graph, .gi_outcome)

  unavailable <- if (view == "omop") {
    view_data$nodes$node[is.na(view_data$nodes$cdm_field)]
  } else {
    view_data$nodes$node[view_data$nodes$oracle_access == "unavailable"]
  }
  for (node in unavailable) {
    graph <- CausalGraph::setUnobserved(graph, node)
  }

  native <- graph$caugiGraph()
  if (!caugi::is_simple(cg = native, force_check = TRUE)) {
    .abort("The %s graph is not a simple directed graph.", view)
  }
  if (!caugi::is_dag(cg = native, force_check = TRUE)) {
    .abort(
      "The %s graph is not acyclic. Inspect graph/edges.csv for the offending back edge.",
      view
    )
  }
  graph
}

.adjacency_table <- function(graph) {
  edges <- graph$edges()
  if (nrow(edges) == 0L) {
    return(data.frame(cause = character(0), effect = character(0)))
  }
  edges[, c("cause", "effect"), drop = FALSE]
}

.summarise_adjustment <- function(graph, spec, query_graph, exposure, outcome) {
  result <- CausalGraph::getAdjustmentSets(
    causalGraph = query_graph,
    type = "all"
  )
  key <- paste0(exposure, "__", outcome)
  if (!is.list(result) || length(result) != 1L || is.null(result[[key]])) {
    .abort(
      "getAdjustmentSets() must return exactly one '%s' entry for this graph.",
      key
    )
  }
  pair_result <- result[[key]]
  strategies <- c("optimal", "parents", "backdoor")
  if (!is.list(pair_result) || !all(strategies %in% names(pair_result))) {
    .abort(
      "Malformed adjustment result for '%s': expected strategies %s.",
      key, paste(strategies, collapse = ", ")
    )
  }

  allowed <- spec$nodes$node[
    spec$nodes$baseline_candidate &
      !spec$nodes$node %in% c(exposure, outcome)
  ]
  unobserved_now <- query_graph$roles()
  unobserved_now <- unobserved_now$node[unobserved_now$role == "unobserved"]

  status <- character(length(strategies))
  node_sets <- vector("list", length(strategies))
  reasons <- rep(NA_character_, length(strategies))
  for (i in seq_along(strategies)) {
    strategy <- strategies[[i]]
    item <- pair_result[[strategy]]
    if (!is.list(item) || !all(c("nodes", "reason") %in% names(item))) {
      .abort(
        "Malformed adjustment result for '%s' strategy '%s': expected nodes and reason.",
        key, strategy
      )
    }
    reason <- item$reason
    nodes <- item$nodes
    if (!is.null(reason)) {
      if (!is.character(reason) || length(reason) != 1L ||
          is.na(reason) || !nzchar(reason)) {
        .abort(
          "Malformed adjustment reason for '%s' strategy '%s'.",
          key, strategy
        )
      }
      if (!is.null(nodes)) {
        .abort(
          "Malformed adjustment result for '%s' strategy '%s': both nodes and a reason were returned.",
          key, strategy
        )
      }
      status[[i]] <- "unavailable"
      node_sets[i] <- list(NULL)
      reasons[[i]] <- reason
      next
    }
    if (is.null(nodes)) {
      .abort(
        "Malformed adjustment result for '%s' strategy '%s': neither nodes nor a reason was returned.",
        key, strategy
      )
    }
    if (!is.character(nodes) || anyNA(nodes)) {
      .abort(
        "Malformed adjustment node set for '%s' strategy '%s'.",
        key, strategy
      )
    }
    if (length(nodes) == 0L) {
      status[[i]] <- "empty"
      node_sets[[i]] <- character(0)
      next
    }
    if (!all(nodes %in% allowed)) {
      .abort(
        "Adjustment strategy '%s' returned node(s) outside the baseline mask: %s.",
        strategy, paste(setdiff(nodes, allowed), collapse = ", ")
      )
    }
    if (any(nodes %in% unobserved_now)) {
      .abort(
        "Adjustment strategy '%s' returned unobserved node(s): %s.",
        strategy, paste(intersect(nodes, unobserved_now), collapse = ", ")
      )
    }
    status[[i]] <- "available"
    node_sets[[i]] <- nodes
  }

  out <- data.frame(
    strategy = strategies,
    status = status,
    reason = reasons,
    stringsAsFactors = FALSE
  )
  out$nodes <- node_sets
  out[, c("strategy", "status", "nodes", "reason"), drop = FALSE]
}

summarise_adjustment <- function(graph, spec) {
  .check_causalgraph_provenance()
  if (!inherits(graph, "CausalGraph")) {
    .abort("'graph' must be a CausalGraph object.")
  }
  if (!is.list(spec) ||
      !all(c("nodes", "edges", "simulator_spec", "spec_sha256") %in% names(spec))) {
    .abort("'spec' must be the list returned by read_graph_spec().")
  }
  validate_graph_spec(
    nodes = spec$nodes,
    edges = spec$edges,
    simulator_spec = spec$simulator_spec
  )

  actual_nodes <- graph$constructs()$name
  if (!identical(actual_nodes, spec$nodes$node)) {
    .abort(
      "The graph must be the full graph built from 'spec'; node keys differ or are out of order."
    )
  }
  actual_edges <- .adjacency_table(graph)
  expected_edges <- spec$edges[, c("cause", "effect"), drop = FALSE]
  if (!identical(actual_edges, expected_edges)) {
    .abort(
      "The graph must be the full graph built from 'spec'; edge topology differs."
    )
  }
  roles <- graph$roles()
  exposures <- roles$node[roles$role == "exposure"]
  outcomes <- roles$node[roles$role == "outcome"]
  if (!identical(exposures, .nsaid_exposure) ||
      !identical(outcomes, .gi_outcome)) {
    .abort(
      "The graph must carry exactly the shared exposure '%s' and outcome '%s'.",
      .nsaid_exposure, .gi_outcome
    )
  }

  query_graph <- graph$clone(deep = TRUE)
  endpoints <- c(.nsaid_exposure, .gi_outcome)
  mask <- setdiff(
    spec$nodes$node[!spec$nodes$baseline_candidate],
    endpoints
  )
  already_unobserved <- query_graph$roles()
  already_unobserved <- already_unobserved$node[
    already_unobserved$role == "unobserved"
  ]
  for (node in setdiff(mask, already_unobserved)) {
    query_graph <- CausalGraph::setUnobserved(query_graph, node)
  }

  .summarise_adjustment(
    graph = graph,
    spec = spec,
    query_graph = query_graph,
    exposure = .nsaid_exposure,
    outcome = .gi_outcome
  )
}
