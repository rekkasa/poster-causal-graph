# Simulator-informed causal graphs for NSAIDs and GI bleeding

This standalone R project uses [CausalGraph](https://github.com/rekkasa/CausalGraph)
and the data-generating process of [omopsim](https://github.com/egillax/omopsim)
to examine a causal graph for celecoxib versus non-selective NSAIDs and
gastrointestinal (GI) bleeding. The comparator pools diclofenac, naproxen,
and ibuprofen. The analysis targets first recorded GI bleeding with death
without a bleed treated as a competing event. The primary estimand is
uncapped on-treatment follow-up—the initial continuous treatment episode
allowing a 60-day refill persistence gap, days 1+, not capped at 365 days—with
a day-46 landmark sensitivity for general-practice discharge coding lag and a
separate 365-day intention-to-treat (ITT) reference (days 1–365).

The historical [`report.qmd`](report.qmd) presents a simplified clinical DAG
and a separate sketch of how dated clinical events become recorded
measurements. The illustrative clinical graph treats prior histories and
active exposures as observed and assumes the measured baseline variables
capture the relevant confounding. The simulator-informed graph in
[`causal-graphs.qmd`](causal-graphs.qmd) makes different assumptions and builds
two availability views:

- **Oracle-informed:** exact simulator constructs are treated as available
  under the documented access assumptions.
- **OMOP-observed:** constructs without an exact CDM field are marked
  unobserved, while recorded diagnoses and outcomes remain separate proxies.

The baseline adjustment diagnostic finds an allowable backdoor separator in
the oracle view but not in the OMOP view. This is a result for the specified
graph and availability assumptions—not proof of identification in the
recorded eligible cohort.

The workflow generates recorded synthetic cohorts from the frozen simulator
configuration, retaining eligible 2024 initiators up to `calendar_end - 1`
and widening recorded baseline condition flags in `results.*` to all strictly
pre-index records (`condition_start_date <= index_date - 1`). It materializes
both on-treatment follow-up (the initial continuous treatment episode with a
60-day refill persistence gap, uncapped at 365 days; days 1+ primary and
days 46+ general-practice discharge coding-lag landmark sensitivity) and
365-day ITT follow-up (days 1–365 reference), with identical eligible subject,
arm, and index sets. The expanded 9-node clinical DAG has a saved 5-variable
baseline backdoor adjustment set—age at initiation, recorded prior peptic
ulcer disease, recorded prior hypertension, recorded prior CAD, and recorded
prior GI bleeding—linked to `year_of_birth` and four dated `Capr` condition
phenotypes with a `FeatureExtraction` baseline-condition lookback of
`-99999L` through `-1L` (approximating all available pre-index history for
this study). These measurements feed unpenalized cause-specific Cox models in
`CohortMethod`, alongside a treatment-only crude model.

A separate observable proxy propensity-score workflow fits an L1-regularized
propensity score in `CohortMethod` from strictly pre-index (`endDays = -1L`)
clinical, medication, laboratory, and healthcare-utilization proxies while
excluding provider/care-site instruments (to avoid Z-bias/bias amplification),
study NSAIDs and descendants, and post-index records. It reports the primary
5-stratum stratified Cox estimate and a secondary variable-ratio matched Cox
estimate (up to 1:4, with a 0.2 standardized-logit caliper), with
covariate-balance diagnostics. For both primary estimators in
the primary on-treatment analysis, negative-control outcome empirical
calibration (`EmpiricalCalibration::fitNull()`) uses 25 embedded synthetic
negative-control conditions (`Synthetic control:*`) and requires at least 5
estimable controls; 11 of 25 controls were skipped in
the DAG-adjusted calibration because of `zero_events_in_covariate_level` in
rare binary baseline covariates. Candidate `Capr` phenotypes use
simulator-specific concept sets and are not clinically validated. Recorded
proxies target latent baseline comorbidities/frailty (`u1`, `u2`, `u5`)
through imperfectly measured OMOP records but cannot directly measure
`u_unobs` or `u_unobs_3`, and good covariate balance does not prove absence of
unmeasured confounding. Negative-control empirical calibration reflects
residual systematic error captured by the selected synthetic controls under
`EmpiricalCalibration` assumptions; it does not directly measure the
contribution of an individual unmeasured confounder (`u_unobs` or
`u_unobs_3`) and does not prove causal identification. Because the
simulator-informed OMOP DAG leaves backdoor paths open through unmeasured
common causes (`u_unobs`, `u_unobs_3`), the fitted models demonstrate the
workflow rather than proving causal identification of true GI bleeding.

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

## Run a simulation

### 1. Prepare the environment

From the project root, restore the R dependencies and install the pinned
`omopsimR` revision as described in [Install pinned `omopsimR`](#install-pinned-omopsimr).
The graph-only setup is not sufficient for simulation: the generator needs the
`omopsimR` native engine as well as the packages in `renv.lock`.

Optionally, check the simulation workflow before generating your dataset:

```sh
Rscript tests/check-simulated-cohorts.R
```

These checks use in-memory DuckDB fixtures and, when `omopsimR` is installed,
also generate a small temporary dataset.

### 2. Choose the population size

Edit [`config/simulation.yaml`](config/simulation.yaml) to set the number of
people in the source OMOP database. The committed default is:

```yaml
population_size: 10000
```

The value must be a positive whole number no larger than 2,147,483,647. It
controls the number of rows in `main.person`, not the number of people who
qualify for the study cohorts. Larger populations require more time, memory,
and disk space. Every other simulation setting, including the seed and calendar
bounds, comes from `graph/omopsim-spec.json`.

### 3. Generate the data

From the project root, run:

```sh
Rscript scripts/generate_simulated_cohorts.R
```

This uses `config/simulation.yaml` and writes the generated database, summary,
and Parquet files to `simulation-output/gp-pilot/`. The command prints the
number of generated people and eligible cohort members and the output paths.

To select a different output directory while using the default configuration:

```sh
Rscript scripts/generate_simulated_cohorts.R simulation-output/my-run
```

To keep multiple population-size configurations, create another YAML file and
pass it as the second argument. For example:

```sh
printf 'population_size: 50000\n' > config/larger-simulation.yaml
Rscript scripts/generate_simulated_cohorts.R \
  simulation-output/larger-run config/larger-simulation.yaml
```

The general command is:

```text
Rscript scripts/generate_simulated_cohorts.R [out_dir] [config_path]
```

Both paths may be absolute or relative to the project root. If omitted,
`out_dir` defaults to `simulation-output/gp-pilot` and `config_path` defaults
to `config/simulation.yaml`. To provide a custom configuration, also supply an
output directory as the first argument. Invalid, missing, duplicate, or
unknown configuration fields are rejected before any output is created.

### 4. Review the output

Open `cohort_summary.csv` in the selected output directory, for example:

```sh
cat simulation-output/my-run/cohort_summary.csv
```

The summary reports source population size, eligible cohort counts, and
recorded outcomes for both the 365-day ITT and on-treatment follow-up
definitions. The database and the exact simulator specification used for the
run are in the same directory; see [Output layout](#output-layout) below.

Each run derives a per-run simulator specification from the frozen JSON that
changes only `population.n`. The derived file and the effective hash are
recorded in the output so the run can be reproduced.

### Output safety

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
- `results.cohort` and `results.nsaid_follow_up` contain the 365-day ITT
  reference cohort rows and follow-up records: recorded index as
  `cohort_start_date`, `cohort_end_date` at the earliest of the 365-day
  horizon, observation-spell end, or recorded death, and one
  `results.nsaid_follow_up` row per selected person with index date, age in
  elapsed days divided by 365.25, all strictly pre-index baseline history flags
  (SQL `baseline_flags` use `condition_start_date <= index_date - 1`),
  observation/death/available follow-up dates, recorded GI-bleed date, and the
  mutually exclusive follow-up status. Eligible 2024 initiators are included
  up to `calendar_end - 1`.
- `results.cohort_on_treatment` and `results.nsaid_on_treatment` contain the
  corresponding initial continuous on-treatment episode with a 60-day refill
  persistence gap, not capped at 365 days, truncated at treatment end,
  observation-spell end, or recorded death. They share the identical eligible
  subject, arm, and index sets with `results.cohort` and
  `results.nsaid_follow_up`.
- `cohort_summary.csv` summarizes `celecoxib`, `non_selective_nsaid`, and
  `overall` in that order. `source_persons` is the number of generated people,
  `n_eligible` is the number of selected people, and each event percentage uses
  `n_eligible` as its denominator; `pct_female` uses `n_known_sex`. The summary
  includes the 365-day ITT columns (`n_recorded_gi_bleed`,
  `pct_recorded_gi_bleed`, `median_available_follow_up_days`) and the appended
  on-treatment columns (`n_on_treatment_gi_bleed`,
  `pct_on_treatment_gi_bleed`, `median_on_treatment_follow_up_days`). These are
  descriptive statistics of recorded outcomes among eligible people, not
  cumulative-incidence estimates for either follow-up definition: a missing
  code after loss of observation does not establish that no true event
  occurred. The available and on-treatment follow-up medians include time
  after an earlier bleed. Counts are zero for empty groups, while undefined
  statistics (such as sample SD with fewer than two people or a percentage with
  a zero denominator) are blank in the CSV.

## Reproduce the 50,000-person reference analysis

[`config/simulation.yaml`](config/simulation.yaml) (10,000 people, written to
`simulation-output/gp-pilot`) is the default pilot configuration.
[`report.qmd`](report.qmd) and [`causal-graphs.qmd`](causal-graphs.qmd) remain
the historical phenotype and simulator-informed graph-diagnostic reports. The
50,000-person reference analysis reported in [`abstract.qmd`](abstract.qmd)
uses [`config/simulation-50k.yaml`](config/simulation-50k.yaml) and writes to
`simulation-output/gp-50000-20261217-v2`, preserving any older
`simulation-output/gp-50000-20261217` directory untouched.

From the project root, generate the reference database and run the full
analysis with:

```sh
Rscript scripts/generate_simulated_cohorts.R \
  simulation-output/gp-50000-20261217-v2 config/simulation-50k.yaml
Rscript scripts/fit-nsaid-outcome-models.R \
  simulation-output/gp-50000-20261217-v2/omopsim.duckdb \
  --out-csv simulation-output/gp-50000-20261217-v2/nsaid_outcome_models_estimates.csv \
  --out-nco-csv simulation-output/gp-50000-20261217-v2/nsaid_outcome_models_nco_audit.csv \
  --out-summary-json simulation-output/gp-50000-20261217-v2/nsaid_outcome_models_summary.json \
  --out-coefficients-csv simulation-output/gp-50000-20261217-v2/nsaid_model_coefficients.csv
```

These example commands target the retained reference paths. Generation requires
a fresh output path and fails if `simulation-output/gp-50000-20261217-v2`
already exists, so substitute a fresh output directory (and update the analysis
database and export paths accordingly) before rerunning. The CLI export flags
can replace existing files at the paths given; choose fresh export paths if you
want to preserve the retained reference artifacts.

The positional-only form runs the same analysis, prints the report, and writes
`omopsim-nsaid-model-coefficients.csv` beside the database:

```sh
Rscript scripts/fit-nsaid-outcome-models.R \
  simulation-output/gp-50000-20261217-v2/omopsim.duckdb
```

`scripts/fit-nsaid-outcome-models.R` runs three passes: primary uncapped
on-treatment follow-up (days 1+, 60-day refill persistence gap, not capped at
365 days) with DAG-adjusted and crude Cox models, PS-stratified and
variable-ratio PS-matched models (up to 1:4, 0.2 standardized-logit caliper),
and both primary negative-control empirical calibrations;
day-46 landmark sensitivity (days 46+, excluding zero-risk entries, recorded
days-1–45 bleeds, and `< 46`-day follow-up); and the 365-day ITT reference
(days 1–365). Every analysis runs against private temporary copies of the
database without modifying the source file. Optional `--out-csv`,
`--out-nco-csv`, and `--out-summary-json`
flags atomically export estimates, the NCO audit, and the provenance summary
JSON. The coefficient CSV is always written atomically, defaulting to the
database filename without its final extension followed by
`-nsaid-model-coefficients.csv`; use `--out-coefficients-csv` to override it.
Its columns are `analysis`, `model`, `outcome`, `term`, and `coefficient`.
Outcomes are blank for propensity scores and pooled calibrations; negative
controls use `nco:<concept_id>` to join to the audit. Coefficients are on
the fitted PS log-odds or Cox log-hazard scale (with original covariate
scaling), or are empirical-null mean and standard deviation on the
log-effect scale. Older pre-Stage-1 databases lacking
`results.cohort_on_treatment` and
`results.nsaid_on_treatment` fail closed with an actionable error requesting
regeneration with the updated generator or an explicit
`follow_up_mode = "itt_365"`.

`simulation-output/` is gitignored, and generation requires a fresh output path
and the pinned `omopsimR` installation described above.

In the verified reference run, `6,106` eligible initiators (`3,094` celecoxib;
`3,012` pooled comparator) yielded `6,103` at risk after excluding `3` entries
with zero days at risk, with `74` first recorded GI bleeds under primary
on-treatment follow-up (`39 / 3,092` celecoxib; `35 / 3,011` comparator), `67`
under the day-46 landmark sensitivity (`34 / 2,902` vs `33 / 2,841`), and `44`
under the 365-day ITT reference (`27 / 3,092` vs `17 / 3,011`).

| Analysis | Model | HR (95% CI) | Events (Cel / Comp) |
|---|---|---|---:|
| Primary on-treatment (days 1+) | DAG-adjusted (5-variable) | 0.88 (0.54–1.42) | 39 / 35 |
| Primary on-treatment (days 1+) | DAG-adjusted, calibrated | 0.92 (0.52–1.64) | 39 / 35 |
| Primary on-treatment (days 1+) | PS-stratified | 0.91 (0.56–1.47) | 39 / 35 |
| Primary on-treatment (days 1+) | PS-stratified, calibrated | 0.90 (0.52–1.58) | 39 / 35 |
| Day-46 landmark (days 46+) | DAG-adjusted | 0.85 (0.51–1.41) | 34 / 33 |
| Day-46 landmark (days 46+) | PS-stratified | 0.86 (0.52–1.42) | 34 / 33 |
| 365-day ITT (days 1–365) | DAG-adjusted | 1.08 (0.58–2.08) | 27 / 17 |
| 365-day ITT (days 1–365) | PS-stratified | 1.14 (0.61–2.17) | 27 / 17 |

Confidence intervals are profile-likelihood intervals for uncalibrated Cox
models and empirically calibrated intervals for calibrated rows. The crude HRs
were 1.17 (0.74–1.86) for primary on-treatment, 1.09 (0.68–1.77) for the
day-46 landmark, and 1.56 (0.86–2.92) for 365-day ITT; secondary variable-ratio
PS-matched HRs (up to 1:4, 0.2 standardized-logit caliper) were 1.18
(0.56–2.48), 0.73 (0.29–1.78), and 1.20 (0.60–2.42), respectively. For primary
empirical calibration, all `25/25` synthetic
negative controls were estimable for `PS-stratified` (null mean `0.0049`, SD
`0.1460`), whereas `14/25` were estimable for DAG-adjusted: `11/25` controls
were skipped because of `zero_events_in_covariate_level` in rare binary
baseline covariates (null mean `-0.0473`, SD `0.1625`).

The recorded proxy covariates are imperfect measurements of latent baseline
comorbidities/frailty (`u1`, `u2`, `u5`) and cannot directly observe `u_unobs`
or `u_unobs_3`; covariate balance does not prove absence of unmeasured
confounding. Negative-control empirical calibration reflects residual
systematic error captured by the selected synthetic controls under
`EmpiricalCalibration` assumptions; it does not directly measure the
contribution of an individual unmeasured confounder or prove causal
identification. Candidate `Capr` phenotypes use simulator-specific concept
sets and are not clinically validated, and the simulator-informed OMOP DAG
leaves backdoor paths open through `u_unobs` and `u_unobs_3`.

### Run the check suite

Run all nine standalone check scripts from the project root:

```sh
Rscript tests/check-causal-graphs.R
Rscript tests/check-simulated-cohorts.R
Rscript tests/check-causal-graph-generation.R
Rscript tests/check-dag-baseline-covariates.R
Rscript tests/check-nsaid-study-population.R
Rscript tests/check-nsaid-outcome-models.R
Rscript tests/check-nsaid-ps-proxies.R
Rscript tests/check-nsaid-negative-controls.R
Rscript tests/check-fit-nsaid-outcome-models.R
```

`tests/check-causal-graphs.R` checks the GitHub `DESCRIPTION` provenance
metadata of the installed `CausalGraph` package, which is pinned in `renv.lock`
at `a478b92e06af0ebaca03e4f1c4754281b8fb54a4`. A locally built installation
lacking the required GitHub `Remote*` metadata (`RemoteType`, `RemoteHost`,
`RemoteUsername`, `RemoteRepo`, and `RemoteSha`) can fail this environment
provenance check even when the recorded lock pin is unchanged. The same check
can also block the executable `build_causal_graph()` chunks when rendering
`.project/overview.qmd` or `causal-graphs.qmd`, not just the check script.

### Render documentation

Render the updated abstract to HTML and Typst PDF, and the maintainer overview
to HTML:

```sh
quarto render abstract.qmd --to html --execute --no-cache
quarto render abstract.qmd --to typst --execute --no-cache
quarto render .project/overview.qmd --to html --execute --no-cache
```

The `abstract.qmd` renders execute only database-free graph illustration chunks
and do not require any file under `simulation-output/`; Graphviz `dot` must be
on `PATH` for the figure. In environments where the local `CausalGraph`
installation lacks required GitHub `Remote*` metadata, the executable
`build_causal_graph()` chunks in `.project/overview.qmd` and `causal-graphs.qmd`
can fail at the package provenance check even when the `renv.lock` pin is
correct, not just `tests/check-causal-graphs.R`.

## Project files

| Path | Purpose |
|---|---|
| [`causal-graphs.qmd`](causal-graphs.qmd) | Historical simulator-informed graph-diagnostic report |
| [`report.qmd`](report.qmd) | Historical simplified clinical DAG, phenotype search, and measurement sketch |
| [`abstract.qmd`](abstract.qmd) | Conference abstract with DAG illustration and 50,000-person analysis |
| [`graph/omopsim-spec.json`](graph/omopsim-spec.json) | Frozen simulator configuration |
| [`config/simulation.yaml`](config/simulation.yaml) | Default 10,000-person population-size configuration |
| [`config/simulation-50k.yaml`](config/simulation-50k.yaml) | 50,000-person reference population-size configuration |
| [`graph/nodes.csv`](graph/nodes.csv), [`graph/edges.csv`](graph/edges.csv) | Construct inventory and evidence-backed arrows |
| [`R/define_causal_graphs.R`](R/define_causal_graphs.R) | Spec reader, graph builder, and adjustment diagnostic |
| [`scripts/generate_simulated_cohorts.R`](scripts/generate_simulated_cohorts.R) | Synthetic simulation, 365-day ITT and 60-day-gap on-treatment cohorts, and CSV summary |
| [`scripts/review-causal-graph-generation.R`](scripts/review-causal-graph-generation.R) | 9-node clinical DAG (`GI bleed during follow-up`), 5-variable saved backdoor set, `Capr` bindings, and cohort-generation diagnostics |
| [`R/dag_baseline_covariates.R`](R/dag_baseline_covariates.R) | 5-variable baseline resolution (`-99999L` to `-1L`), 4-phenotype staging (`results.dag_baseline_events`), and private DuckDB copy lifecycle |
| [`R/nsaid_study_population.R`](R/nsaid_study_population.R) | On-treatment / 365-day ITT staging, day-1 / day-46 landmark windows, read-only CDM views, optional proxy covariates, and parity audits |
| [`R/nsaid_outcome_models.R`](R/nsaid_outcome_models.R) | 5-covariate DAG-adjusted and crude unpenalized Breslow Cox models with identifiability and profile-CI verification |
| [`R/nsaid_ps_proxies.R`](R/nsaid_ps_proxies.R) | Pre-index observable proxy covariates, Z-bias instrument/NSAID guards, L1 PS, balance, 5-stratum and variable-ratio (up to 1:4) matched Cox models with a 0.2 standardized-logit caliper |
| [`R/nsaid_negative_controls.R`](R/nsaid_negative_controls.R) | Synthetic negative-control discovery, collision-safe ephemeral staging, `ps_stratified`/`dag_adjusted` NCO estimation, and `EmpiricalCalibration` null/CI/p-value calibration |
| [`scripts/fit-nsaid-outcome-models.R`](scripts/fit-nsaid-outcome-models.R) | Integrated 3-pass CLI with coefficient CSV and optional estimates, audit, and JSON exports |
| [`tests/check-causal-graphs.R`](tests/check-causal-graphs.R) | Graph and diagnostic checks |
| [`tests/check-causal-graph-generation.R`](tests/check-causal-graph-generation.R) | Graph-review cohort-generation checks |
| [`tests/check-simulated-cohorts.R`](tests/check-simulated-cohorts.R) | Recorded-cohort and summary fixture checks |
| [`tests/check-dag-baseline-covariates.R`](tests/check-dag-baseline-covariates.R) | Baseline-covariate and private-copy checks |
| [`tests/check-nsaid-study-population.R`](tests/check-nsaid-study-population.R) | Study-population handoff checks |
| [`tests/check-nsaid-outcome-models.R`](tests/check-nsaid-outcome-models.R) | Direct Cox-model, profile-CI, and identifiability checks |
| [`tests/check-nsaid-ps-proxies.R`](tests/check-nsaid-ps-proxies.R) | Proxy exclusion/Z-bias, PS balance, and stratified/matched Cox reference checks |
| [`tests/check-nsaid-negative-controls.R`](tests/check-nsaid-negative-controls.R) | NCO discovery, ephemeral staging, subject/stratum alignment, insufficient-control, and `EmpiricalCalibration` parity checks |
| [`tests/check-fit-nsaid-outcome-models.R`](tests/check-fit-nsaid-outcome-models.R) | Integrated 3-pass CLI, export parity, unestimable/insufficient diagnostics, older-DB rejection, and immutability checks |
| [`renv.lock`](renv.lock) | Reproducible R dependencies |
| [`.project/overview.qmd`](.project/overview.qmd) | Maintainer overview and runnable examples |

This is not an R package; source `R/define_causal_graphs.R` to use its graph
functions. The simulator configuration pins omopsim at
[`6705c783`](https://github.com/egillax/omopsim/tree/6705c783f294bec274325bd7cc76474c6d104ab4),
and the R environment pins CausalGraph at
[`a478b92e`](https://github.com/rekkasa/CausalGraph/tree/a478b92e06af0ebaca03e4f1c4754281b8fb54a4)
on the `experiment/caugi-engine` branch. The documentation and reports
summarize the full configuration, provenance, and limitations.
