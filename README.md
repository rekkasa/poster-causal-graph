# Simulator-informed causal graphs for NSAIDs and GI bleeding

This standalone R project uses [CausalGraph](https://github.com/rekkasa/CausalGraph)
and the data-generating process of [omopsim](https://github.com/egillax/omopsim)
to examine a causal graph for celecoxib versus non-selective NSAIDs and
gastrointestinal (GI) bleeding. The comparator pools diclofenac, naproxen,
and ibuprofen; the outcome is the first true GI bleed on days 1–365 after
the structural index, with death treated as a competing event.

[`report.qmd`](report.qmd) presents a simplified clinical DAG and a separate
sketch of how dated clinical events become recorded measurements. The
illustrative clinical graph treats prior histories and active exposures as
observed and assumes the measured baseline variables capture the relevant
confounding. The simulator-informed graph in
[`causal-graphs.qmd`](causal-graphs.qmd) makes different assumptions and builds
two availability views:

- **Oracle-informed:** exact simulator constructs are treated as available
  under the documented access assumptions.
- **OMOP-observed:** constructs without an exact CDM field are marked
  unobserved, while recorded diagnoses and outcomes remain separate proxies.

The baseline adjustment diagnostic finds an allowable backdoor separator in
the oracle view but not in the OMOP view. This is a result for the specified
graph and availability assumptions—not proof of identification in the
recorded eligible cohort. The project does not generate cohorts, validate
phenotypes, fit models, or estimate effects.

## Get started

The lockfile was created with R 4.6.1. Install R, Quarto, and `renv`; a
source build of `caugi` requires Cargo, Rust 1.80 or later, and `xz`.
From the project root:

```sh
Rscript -e 'renv::restore()'
Rscript tests/check-causal-graphs.R
quarto render report.qmd
quarto render causal-graphs.qmd
```

The graph workflow does not require a CDM, Python, or `omopsimR`. Open
[`causal-graphs.html`](causal-graphs.html) for the rendered report, including
the study definition, evidence tables, figures, and diagnostic results.
Open `report.html` for the simplified clinical and measurement views; its
Graphviz figure requires `dot` on `PATH`.

## Project files

| Path | Purpose |
|---|---|
| [`causal-graphs.qmd`](causal-graphs.qmd) | Reproducible scientific report |
| [`report.qmd`](report.qmd) | Simplified clinical DAG and measurement sketch |
| [`graph/omopsim-spec.json`](graph/omopsim-spec.json) | Frozen simulator configuration |
| [`graph/nodes.csv`](graph/nodes.csv), [`graph/edges.csv`](graph/edges.csv) | Construct inventory and evidence-backed arrows |
| [`R/define_causal_graphs.R`](R/define_causal_graphs.R) | Spec reader, graph builder, and adjustment diagnostic |
| [`tests/check-causal-graphs.R`](tests/check-causal-graphs.R) | Graph and diagnostic checks |
| [`renv.lock`](renv.lock) | Reproducible R dependencies |
| [`.project/overview.qmd`](.project/overview.qmd) | Maintainer overview and runnable examples |

This is not an R package; source `R/define_causal_graphs.R` to use its
functions. The simulator configuration pins omopsim at
[`6705c783`](https://github.com/egillax/omopsim/tree/6705c783f294bec274325bd7cc76474c6d104ab4),
and the R environment pins CausalGraph at
[`a478b92e`](https://github.com/rekkasa/CausalGraph/tree/a478b92e06af0ebaca03e4f1c4754281b8fb54a4)
on the `experiment/caugi-engine` branch. The report documents the full
configuration, provenance, and limitations.
