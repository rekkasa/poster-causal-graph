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
recorded eligible cohort. The project generates the recorded synthetic cohorts
from the frozen simulator configuration, but does not validate phenotypes, fit
models, or estimate effects.

## Get started

The lockfile was created with R 4.6.1. Install R, Quarto, and `renv`; building
`caugi` and `omopsimR` from source requires Cargo, Rust 1.85 or later, and `xz`.
From the project root, restore the locked CRAN dependencies and run the graph
checks:

```sh
Rscript -e 'renv::restore()'
Rscript tests/check-causal-graphs.R
quarto render report.qmd
quarto render causal-graphs.qmd
```

The graph workflow does not require a CDM, Python, or `omopsimR`; it reads the
committed graph and simulator specification. Open
[`causal-graphs.html`](causal-graphs.html) for the rendered report, including
the study definition, evidence tables, figures, and diagnostic results. Open
`report.html` for the simplified clinical and measurement views; its Graphviz
figure requires `dot` on `PATH`.

### Install pinned `omopsimR`

`omopsimR` is not recorded in `renv.lock` as a portable source because its
required revision lives in a local full checkout of the upstream monorepo.
After `renv::restore()`, install it into the active project library. Resolve
that library in the target project:

```sh
Rscript -e 'cat(renv::paths$library(), "\n")'
```

Then, from the full `egillax/omopsim` checkout, confirm the pinned revision and
install its R package with the project library path substituted for
`<project-renv-library>`:

```sh
git rev-parse HEAD
# must print 6705c783f294bec274325bd7cc76474c6d104ab4
NOT_CRAN=true R CMD INSTALL --library=<project-renv-library> r/omopsimR
```

Run the install command from the checkout root, or at least from the checkout
containing the repository-level `rust/` directory: the R package's Cargo
manifest references that sibling crate, so the isolated `r/omopsimR`
subdirectory is insufficient and a current release is not a substitute for this
pin. This manual install supplements `renv::restore()`; do not add a local
checkout path to `renv.lock`. Verify the embedded native engine with:

```sh
Rscript -e 'omopsimR::omopsimInfo()'
```

The `backend` field should report `"extendr"`.

## Generate the pilot

Configure the number of simulated people in
[`config/simulation.yaml`](config/simulation.yaml), which supplies the default
10,000-person pilot:

```yaml
population_size: 10000
```

The value must be a positive whole number and controls the number of rows in
`main.person`. Every other simulation setting, including the seed and calendar
bounds, still comes from `graph/omopsim-spec.json`.

Run the simulation from the project root:

```sh
Rscript tests/check-simulated-cohorts.R
Rscript scripts/generate_simulated_cohorts.R
Rscript scripts/generate_simulated_cohorts.R simulation-output/my-run
Rscript scripts/generate_simulated_cohorts.R \
  simulation-output/larger-run config/larger-simulation.yaml
```

The first command runs standalone fixture checks against in-memory DuckDB
databases without generating patients. When the pinned `omopsimR` is installed,
it also runs a small end-to-end simulation in a temporary directory. The
default output directory for the configured pilot is
`simulation-output/gp-pilot/`; the optional first script argument selects a
new output directory, relative to the project root or absolute. An optional
second argument selects an alternate YAML configuration file. Invalid,
missing, duplicate, or unknown configuration fields are rejected before any
output is created.

Each run derives a per-run simulator specification from the frozen JSON that
changes only `population.n`. The derived file and the effective hash are
recorded in the output so the run can be reproduced.

Generation requires a fresh output path. The script rejects an existing final
path (including a dangling symlink), reserves the name with an exclusive
sibling lock directory, and builds in a unique staging directory in the same
parent. On success it publishes the staged directory with a same-parent rename.
A failed run before publication removes its staging directory and lock and does
not leave the final directory. The lock directory is named `.gp-pilot.lock`
for the default output, or `.<output-name>.lock` for a custom name. If a lock
exists, another run may be active; if the operator confirms that run is no
longer active, the stale lock directory may be removed manually before retrying.
Existing completed output directories are never overwritten.

### Output layout

```text
simulation-output/gp-pilot/
├── effective-omopsim-spec.json
├── omopsim.duckdb
├── cohort_summary.csv
└── parquet/
    ├── cdm/
    └── oracle/
```

- `effective-omopsim-spec.json` is the exact simulator specification used for
  this run: the frozen JSON with `population.n` set from the YAML. Its byte
  hash is recorded in `spec_sha256` in `cohort_summary.csv`. For the default
  10,000-person configuration, it is byte-identical to the frozen JSON.
- `parquet/cdm/` and `parquet/oracle/` are the raw simulator exports, including
  the paired oracle Parquet sidecar retained for future validation.
- `omopsim.duckdb` materializes the OMOP CDM in schema `main` and the derived
  study tables in schema `results`. No oracle tables are loaded into this
  database.
- `results.cohort_definition` contains the two named definitions
  (`Celecoxib initiators` and `Non-selective NSAID initiators`), even when an
  arm has no eligible people.
- `results.cohort` contains the recorded cohort rows, using the recorded index
  as `cohort_start_date` and the available follow-up end (horizon, observation
  spell end, or death, whichever is earliest) as `cohort_end_date`.
- `results.nsaid_follow_up` contains one row per selected person with index
  date, age in elapsed days divided by 365.25, baseline history flags,
  observation/death/available follow-up dates, recorded GI-bleed date, and the
  mutually exclusive follow-up status.
- `cohort_summary.csv` summarizes `celecoxib`, `non_selective_nsaid`, and
  `overall` in that order. `source_persons` is the number of generated people,
  `n_eligible` is the number of selected people, and each event percentage uses
  `n_eligible` as its denominator; `pct_female` uses `n_known_sex`. These are
  descriptive statistics of recorded outcomes among eligible people, not
  365-day cumulative-incidence estimates: a missing code after loss of
  observation does not establish that no true event occurred. The available
  follow-up median includes time after an earlier bleed. Counts are zero for
  empty groups, while undefined statistics (such as sample SD with fewer than
  two people or a percentage with a zero denominator) are blank in the CSV.

## Project files

| Path | Purpose |
|---|---|
| [`causal-graphs.qmd`](causal-graphs.qmd) | Reproducible scientific report |
| [`report.qmd`](report.qmd) | Simplified clinical DAG and measurement sketch |
| [`graph/omopsim-spec.json`](graph/omopsim-spec.json) | Frozen simulator configuration |
| [`config/simulation.yaml`](config/simulation.yaml) | Per-run population-size configuration |
| [`graph/nodes.csv`](graph/nodes.csv), [`graph/edges.csv`](graph/edges.csv) | Construct inventory and evidence-backed arrows |
| [`R/define_causal_graphs.R`](R/define_causal_graphs.R) | Spec reader, graph builder, and adjustment diagnostic |
| [`scripts/generate_simulated_cohorts.R`](scripts/generate_simulated_cohorts.R) | Pilot generation, recorded cohorts, and CSV summary |
| [`tests/check-causal-graphs.R`](tests/check-causal-graphs.R) | Graph and diagnostic checks |
| [`tests/check-simulated-cohorts.R`](tests/check-simulated-cohorts.R) | Recorded-cohort and summary fixture checks |
| [`renv.lock`](renv.lock) | Reproducible R dependencies |
| [`.project/overview.qmd`](.project/overview.qmd) | Maintainer overview and runnable examples |

This is not an R package; source `R/define_causal_graphs.R` to use its graph
functions. The simulator configuration pins omopsim at
[`6705c783`](https://github.com/egillax/omopsim/tree/6705c783f294bec274325bd7cc76474c6d104ab4),
and the R environment pins CausalGraph at
[`a478b92e`](https://github.com/rekkasa/CausalGraph/tree/a478b92e06af0ebaca03e4f1c4754281b8fb54a4)
on the `experiment/caugi-engine` branch. The report documents the full
configuration, provenance, and limitations.
