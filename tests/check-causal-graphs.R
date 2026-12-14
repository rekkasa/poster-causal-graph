#!/usr/bin/env Rscript
#
# Independent acceptance checks for the causal-graph definition.
# Run from the restored project root with:
#   Rscript tests/check-causal-graphs.R

source("R/define_causal_graphs.R")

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
      sprintf(
        "%s Observed error: %s",
        message, conditionMessage(error)
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

edge_exists <- function(edges, cause, effect) {
  any(edges$cause == cause & edges$effect == effect)
}

parents_of <- function(edges, node) {
  edges$cause[edges$effect == node]
}

has_directed_path <- function(edges, from, to) {
  visited <- character(0)
  frontier <- from
  while (length(frontier)) {
    node <- frontier[[1L]]
    frontier <- frontier[-1L]
    if (node == to) {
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

toy_node <- function(node, timing, role = "none", cdm_field = NA_character_,
                     oracle_access = "internal", oracle_source = "toy",
                     baseline_candidate = FALSE) {
  data.frame(
    node = node,
    layer = "structural",
    timing = timing,
    definition = "Synthetic test construct.",
    role = role,
    cdm_field = cdm_field,
    oracle_access = oracle_access,
    oracle_source = oracle_source,
    baseline_candidate = baseline_candidate,
    show_compact = TRUE,
    concept_id = NA_integer_,
    domain = NA_character_,
    source_ref = "rust/src/toy",
    stringsAsFactors = FALSE
  )
}

toy_edge <- function(cause, effect) {
  data.frame(
    cause = cause,
    effect = effect,
    basis = "dgp",
    source_ref = "rust/src/toy",
    rationale = "Synthetic test edge.",
    stringsAsFactors = FALSE
  )
}

toy_spec <- function(nodes, edges, simulator_spec) {
  list(
    nodes = do.call(rbind, nodes),
    edges = do.call(rbind, edges),
    simulator_spec = simulator_spec,
    spec_sha256 = strrep("0", 64L)
  )
}

spec <- read_graph_spec("graph")
oracle_graph <- build_causal_graph(spec, "oracle")
omop_graph <- build_causal_graph(spec, "omop")

# ---------------------------------------------------------------------------
# Provenance, exact graph keys, evidence and acyclicity
# ---------------------------------------------------------------------------
.check_causalgraph_provenance()

assert_true(
  identical(oracle_graph$constructs()$name, spec$nodes$node),
  "The oracle graph nodes are not the exact CSV keys in construction order."
)
assert_true(
  identical(omop_graph$constructs()$name, spec$nodes$node),
  "The OMOP graph nodes are not the exact CSV keys in construction order."
)
assert_true(
  identical(oracle_graph$edges(), omop_graph$edges()),
  "The full views must share edges and evidence."
)
expected_evidence <- sprintf(
  "%s | %s | %s",
  spec$edges$basis, spec$edges$source_ref, spec$edges$rationale
)
assert_true(
  identical(oracle_graph$edges()$evidence, expected_evidence),
  "The graph evidence is not the basis/source/rationale tuple from edges.csv."
)
assert_true(
  caugi::is_dag(oracle_graph$caugiGraph(), force_check = TRUE),
  "The oracle graph is not acyclic."
)
assert_true(
  caugi::is_dag(omop_graph$caugiGraph(), force_check = TRUE),
  "The OMOP graph is not acyclic."
)
assert_true(
  identical(
    oracle_graph$roles()$node[oracle_graph$roles()$role == "exposure"],
    "NSAID choice"
  ) &&
    identical(
      oracle_graph$roles()$node[oracle_graph$roles()$role == "outcome"],
      "True GI bleed within 365 days"
    ),
  "The oracle graph does not carry exactly the shared exposure and outcome."
)
assert_true(
  identical(
    omop_graph$roles()$node[omop_graph$roles()$role == "exposure"],
    "NSAID choice"
  ) &&
    identical(
      omop_graph$roles()$node[omop_graph$roles()$role == "outcome"],
      "True GI bleed within 365 days"
    ),
  "The OMOP graph does not carry exactly the shared exposure and outcome."
)

# ---------------------------------------------------------------------------
# Availability roles
# ---------------------------------------------------------------------------
omop_roles <- omop_graph$roles()
omop_unobserved <- omop_roles$node[omop_roles$role == "unobserved"]
expected_omop_unobserved <- spec$nodes$node[is.na(spec$nodes$cdm_field)]
assert_true(
  setequal(omop_unobserved, expected_omop_unobserved),
  "The OMOP unobserved roles do not match cdm_field availability."
)
assert_true(
  all(
    c(
      "Unmeasured frailty and severity (u_unobs)",
      "Unmeasured GI and pain propensity (u_unobs_3)"
    ) %in% omop_unobserved
  ),
  "The OMOP view must mark both explicit latent confounders unobserved."
)

oracle_roles <- oracle_graph$roles()
oracle_unobserved <- oracle_roles$node[oracle_roles$role == "unobserved"]
expected_oracle_unobserved <- spec$nodes$node[
  spec$nodes$oracle_access == "unavailable"
]
assert_true(
  setequal(oracle_unobserved, expected_oracle_unobserved),
  "The oracle unobserved roles do not match oracle_access availability."
)

# ---------------------------------------------------------------------------
# Adjustment diagnostic: roles stay untouched and the hidden path stays open
# ---------------------------------------------------------------------------
oracle_roles_before <- oracle_graph$roles()
oracle_edges_before <- oracle_graph$edges()
omop_roles_before <- omop_graph$roles()
omop_edges_before <- omop_graph$edges()

oracle_adjustment <- summarise_adjustment(oracle_graph, spec)
omop_adjustment <- summarise_adjustment(omop_graph, spec)

assert_true(
  identical(oracle_graph$roles(), oracle_roles_before) &&
    identical(oracle_graph$edges(), oracle_edges_before) &&
    identical(omop_graph$roles(), omop_roles_before) &&
    identical(omop_graph$edges(), omop_edges_before),
  "The adjustment diagnostic mutated a source graph."
)
oracle_backdoor <- oracle_adjustment[
  oracle_adjustment$strategy == "backdoor", ,
  drop = FALSE
]
assert_true(
  nrow(oracle_backdoor) == 1L && oracle_backdoor$status == "available",
  "The oracle view must have an allowable backdoor separator."
)
assert_true(
  length(oracle_backdoor$nodes[[1L]]) > 0L &&
    all(
      oracle_backdoor$nodes[[1L]] %in%
        spec$nodes$node[spec$nodes$baseline_candidate]
    ),
  "The oracle backdoor separator must be a nonempty baseline candidate set."
)
omop_backdoor <- omop_adjustment[
  omop_adjustment$strategy == "backdoor", ,
  drop = FALSE
]
assert_true(
  nrow(omop_backdoor) == 1L && omop_backdoor$status == "unavailable",
  "The OMOP baseline mask must make the backdoor strategy unavailable."
)
assert_true(
  is.null(omop_backdoor$nodes[[1L]]) &&
    is.character(omop_backdoor$reason) &&
    nzchar(omop_backdoor$reason),
  "An unavailable strategy must be NULL with a retained reason."
)

# ---------------------------------------------------------------------------
# Required mechanism checks
# ---------------------------------------------------------------------------
choice_parents <- parents_of(spec$edges, "NSAID choice")
assert_true(
  length(choice_parents) == 7L &&
    setequal(
      choice_parents,
      c(
        "Age at scheduled start",
        "Peptic ulcer before choice",
        "Hypertension before choice",
        "CAD before choice",
        "Provider NSAID preference",
        "Unmeasured frailty and severity (u_unobs)",
        "Unmeasured GI and pain propensity (u_unobs_3)"
      )
    ),
  "The seven celecoxib-choice parents are not exactly as specified."
)

assert_true(
  !edge_exists(spec$edges, "NSAID choice", "PPI co-start draw") &&
    !edge_exists(spec$edges, "NSAID choice", "Active PPI"),
  "The PPI draw must not be a child of NSAID choice."
)
assert_true(
  setequal(
    parents_of(spec$edges, "Loss of observation"),
    c("Multimorbidity factor 5", "Socioeconomic deprivation")
  ),
  "The default loss process must depend on frailty and deprivation."
)
assert_true(
  setequal(
    parents_of(spec$edges, "PPI co-start draw"),
    c("Age at scheduled start", "Peptic ulcer before choice")
  ),
  "The PPI co-start draw must depend only on age and prior ulcer."
)
assert_true(
  setequal(
    parents_of(spec$edges, "Active PPI"),
    c("PPI co-start draw", "Scheduled NSAID window (start and stop)")
  ),
  "Active PPI must use the sibling draw and the shared stop window."
)
assert_true(
  any(
    parents_of(spec$edges, "Scheduled NSAID window (start and stop)") ==
      "Baseline adherence (PDC)"
  ) &&
    any(
      parents_of(spec$edges, "Active NSAID class") ==
        "Scheduled NSAID window (start and stop)"
    ),
  "The shared NSAID/PPI stop must be driven by adherence and feed the active class."
)

true_outcome <- "True GI bleed within 365 days"
recorded_outcome <- "Recorded GI bleed within 365 days"
true_index <- "Retained structural index"
recorded_index <- "Recorded index and arm"
assert_true(
  true_outcome != recorded_outcome && true_index != recorded_index,
  "The true and recorded outcome/index constructs must remain separate nodes."
)
assert_true(
  setequal(
    parents_of(spec$edges, true_outcome),
    c(true_index, "Retained GI bleeds")
  ),
  "The true outcome must use the retained structural index and retained bleeds."
)
assert_true(
  setequal(
    parents_of(spec$edges, recorded_outcome),
    c(recorded_index, "Recorded GI bleed dates")
  ),
  "The recorded outcome must use the recorded index and recorded bleed dates."
)
assert_true(
  all(
    c(
      "Recorded drug exposures",
      "Recorded OA history",
      "Recorded observation spells",
      "Birth date"
    ) %in% parents_of(spec$edges, recorded_index)
  ),
  "The recorded index must derive from recorded drugs, OA, observation and age."
)
assert_true(
  setequal(
    parents_of(spec$edges, "Retained NSAID treatment history"),
    c(
      "NSAID choice",
      "Scheduled NSAID window (start and stop)",
      "True death"
    )
  ) &&
    edge_exists(
      spec$edges,
      "Retained NSAID treatment history",
      "Recorded drug exposures"
    ),
  "The retained treatment history must be death-truncated and feed recorded drug fills."
)
assert_true(
  edge_exists(spec$edges, "Scheduled GI bleeds", "True death") &&
    edge_exists(spec$edges, "True death", "Retained GI bleeds") &&
    edge_exists(spec$edges, "Scheduled GI bleeds", "Retained GI bleeds") &&
    edge_exists(spec$edges, "True death", true_index) &&
    edge_exists(spec$edges, "Scheduled NSAID start", true_index),
  "The death-truncation path is incomplete."
)
assert_true(
  !edge_exists(spec$edges, "Retained GI bleeds", "True death"),
  "The retained endpoint must not feed back into the death node."
)

# ---------------------------------------------------------------------------
# Compact display graphs
# ---------------------------------------------------------------------------
compact_oracle <- build_causal_graph(spec, "oracle", compact = TRUE)
compact_omop <- build_causal_graph(spec, "omop", compact = TRUE)
compact_pairs <- paste(
  compact_oracle$edges()$cause,
  compact_oracle$edges()$effect,
  sep = "__"
)
full_pairs <- paste(spec$edges$cause, spec$edges$effect, sep = "__")
assert_true(
  all(c("NSAID choice", true_outcome) %in% compact_oracle$constructs()$name),
  "The compact graph must retain both endpoints."
)
assert_true(
  setequal(
    compact_oracle$constructs()$name,
    spec$nodes$node[spec$nodes$show_compact]
  ) &&
    setequal(
      compact_omop$constructs()$name,
      spec$nodes$node[spec$nodes$show_compact]
    ),
  "The compact graphs must use the exact show_compact node set."
)
assert_true(
  nrow(compact_oracle$constructs()) < nrow(spec$nodes) &&
    nrow(compact_oracle$edges()) < nrow(spec$edges),
  "The compact graph must be a strict subset in both nodes and edges."
)
assert_true(
  all(compact_pairs %in% full_pairs),
  "The compact graph contains an edge that is not in the full graph."
)
assert_true(
  has_directed_path(compact_oracle$edges(), "NSAID choice", true_outcome),
  "The compact graph must preserve a directed path from choice to true outcome."
)
assert_true(
  caugi::is_dag(compact_oracle$caugiGraph(), force_check = TRUE) &&
    caugi::is_dag(compact_omop$caugiGraph(), force_check = TRUE),
  "The compact graphs must be acyclic."
)

# ---------------------------------------------------------------------------
# Hand-checkable adjustment cases and hard failures
# ---------------------------------------------------------------------------
x_node <- toy_node(
  "NSAID choice", "index", role = "exposure"
)
y_node <- toy_node(
  true_outcome, "derived", role = "outcome"
)
c_node <- toy_node(
  "Common cause", "fixed",
  oracle_access = "export", oracle_source = "test.common_cause",
  baseline_candidate = TRUE
)
common_edges <- list(
  toy_edge("Common cause", "NSAID choice"),
  toy_edge("Common cause", true_outcome),
  toy_edge("NSAID choice", true_outcome)
)
common_spec <- toy_spec(
  list(x_node, y_node, c_node),
  common_edges,
  spec$simulator_spec
)
common_graph <- build_causal_graph(common_spec, "oracle")
common_result <- summarise_adjustment(common_graph, common_spec)
common_backdoor <- common_result[common_result$strategy == "backdoor", , drop = FALSE]
assert_true(
  common_backdoor$status == "available" &&
    setequal(common_backdoor$nodes[[1L]], "Common cause"),
  "An available common cause must produce a nonempty backdoor set."
)

hidden_node <- toy_node(
  "Common cause", "fixed",
  oracle_access = "unavailable", oracle_source = NA_character_,
  baseline_candidate = TRUE
)
hidden_spec <- toy_spec(
  list(x_node, y_node, hidden_node),
  common_edges,
  spec$simulator_spec
)
hidden_graph <- build_causal_graph(hidden_spec, "oracle")
hidden_result <- summarise_adjustment(hidden_graph, hidden_spec)
hidden_backdoor <- hidden_result[hidden_result$strategy == "backdoor", , drop = FALSE]
assert_true(
  hidden_backdoor$status == "unavailable" &&
    is.null(hidden_backdoor$nodes[[1L]]) &&
    nzchar(hidden_backdoor$reason),
  "A hidden common cause must be unavailable and retain its reason."
)

direct_spec <- toy_spec(
  list(x_node, y_node),
  list(toy_edge("NSAID choice", true_outcome)),
  spec$simulator_spec
)
direct_graph <- build_causal_graph(direct_spec, "oracle")
direct_result <- summarise_adjustment(direct_graph, direct_spec)
direct_backdoor <- direct_result[direct_result$strategy == "backdoor", , drop = FALSE]
assert_true(
  direct_backdoor$status == "empty" &&
    length(direct_backdoor$nodes[[1L]]) == 0L &&
    is.na(direct_backdoor$reason),
  "A treatment-to-outcome-only graph must return a valid empty set."
)

bad_edges <- rbind(
  common_spec$edges,
  toy_edge("Unknown cause", true_outcome)
)
expect_error(
  validate_graph_spec(
    nodes = common_spec$nodes,
    edges = bad_edges,
    simulator_spec = common_spec$simulator_spec
  ),
  "Unknown cause",
  "An unknown edge endpoint must fail validation."
)

a_node <- toy_node("A", "fixed")
cyclic_spec <- toy_spec(
  list(x_node, y_node, a_node),
  list(
    toy_edge("NSAID choice", true_outcome),
    toy_edge(true_outcome, "A"),
    toy_edge("A", "NSAID choice")
  ),
  spec$simulator_spec
)
expect_error(
  build_causal_graph(cyclic_spec, "oracle"),
  "cycle",
  "A cyclic edge table must fail rather than yield a partial graph."
)

# ---------------------------------------------------------------------------
# Spec SHA-256
# ---------------------------------------------------------------------------
assert_true(
  grepl("^[0-9a-f]{64}$", spec$spec_sha256),
  "spec_sha256 must be lowercase hexadecimal."
)
assert_true(
  identical(spec$spec_sha256, .sha256_file("graph/omopsim-spec.json")),
  "spec_sha256 does not match the committed JSON bytes."
)

cat("All causal-graph checks passed.\n")
