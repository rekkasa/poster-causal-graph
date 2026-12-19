# Implementation review: DAG-adjusted NSAID study

## Summary

The workflow connects the saved adjustment set to measured baseline
covariates, preserves the prepared study population, and fits adjusted and
crude cause-specific Cox models for **first recorded GI bleeding**. The
published 50,000-person example is reproducible in the current environment.
One high-priority issue remains: the adjusted fitter can accept a model with
no finite maximum and report an invalid interval on an otherwise valid
prepared dataset.

The review covers Tasks 005–008 and their dependencies on the graph,
simulation, and phenotype-generation work in Tasks 001–004. It includes an
independent GPT-6.2 Sol review, fresh regression runs, and targeted
reproduction checks. This is a review of the workflow and its interpretation,
not clinical validation of the phenotypes.

## Findings

### High — An unestimable Cox model can pass validation

**Locations:** [`R/nsaid_outcome_models.R:166–195`](R/nsaid_outcome_models.R#L166-L195),
[`R/nsaid_outcome_models.R:220–259`](R/nsaid_outcome_models.R#L220-L259),
[`R/nsaid_outcome_models.R:307–341`](R/nsaid_outcome_models.R#L307-L341).

The pre-fit checks verify age and ulcer variation, events across arms and
ulcer levels, and full rank in the overall design matrix. A Cox model also
needs information in the **event risk sets**. The post-fit checks accept
Cyclops status `OK`, finite named coefficients, and an ordered treatment
interval. Cyclops can return `OK` even when the joint partial likelihood has
no finite maximum.

**Reproduced end to end:** Take eight people in each of the eight
arm × prior-ulcer × age cells. Use ages 48 and 70, with every older subject
leaving observation on day 10 and every younger subject on day 30. In each
cell, record `2 + prior_ulcer + (arm == celecoxib)` bleeds on its last observed
day; censor the remaining people on that day. Both arms and ulcer levels
have events, and the overall design is full rank. All day-10 cases are older
while younger people are still at risk; at day 30 only younger people remain.
Increasing the age coefficient always improves the likelihood.

The production workflow printed ill-conditioning diagnostics but accepted
the fit and reported adjusted HR **1.40 (95% CI 0.610–564,017)**.
`survival::coxph()` flagged the age coefficient as potentially infinite.
The limiting treatment profile has bounds of approximately **0.626–3.247**,
showing that the reported upper bound is not a valid interval for this
fit. The limiting profile is a diagnostic here, not a substitute estimate.
This fixture does not invalidate the verified 50,000-person results.

**Recommended fix:** Require evidence of a finite, identifiable fit for the
full adjustment model before returning any estimates. Add a regression for
this risk-set separation case that requires an actionable error. On an
estimable tied-event fixture, also check that the treatment CI endpoints
satisfy the independent Breslow profile-likelihood cutoff within a stated
tolerance. The [current model tests](tests/check-nsaid-outcome-models.R#L350-L379)
check point-estimate parity and interval ordering; neither catches this
failure.

### Low — Entry documentation still describes the pre-analysis project

**Locations:** [`README.md:23–28`](README.md#L23-L28),
[`.project/overview.qmd:21–25`](.project/overview.qmd#L21-L25), and
[`abstract.qmd:333–342`](abstract.qmd#L333-L342).

The README and project overview still say the project does not fit models
or estimate effects. The abstract correctly shows the fit command, but
assumes a prepared database under the gitignored `simulation-output/`
directory. A reader starting with a fresh checkout can follow the README's
default 10,000-person simulation and still lack the specific database used
for the abstract.

**Recommended fix:** Update the project scope and give one short two-command
recipe for generating the reference database with
`config/simulation-50k.yaml` and fitting it with
`scripts/fit-nsaid-outcome-models.R`. Keep the 10,000-person default and
historical phenotype reports distinct from the 50,000-person analysis.

## Workflow assessment

| Area | Assessment |
|---|---|
| DAG and baseline covariates (005) | The study graph's saved set contains age at initiation and prior peptic ulcer. The workflow resolves the active bindings and stages point ulcer events, making the cohort-based overlap rule equivalent to an event on days −365 through −1. The age and ulcer covariates retain their study-row alignment. |
| CohortMethod handoff (006) | The shared observation-spell merge preserves contiguous and overlapping observation time. The wrapper audits exact subject IDs, arm, index, available end, and event offsets. It ingests all prepared rows, then excludes only entries with no post-index risk time. Prior GI bleeding is allowed. |
| Direct outcome models (007) | The adjusted and crude fits share the same positive-risk population. Only treatment, age, and ulcer enter the adjusted fit, with an explicit unpenalized prior and no propensity-score step. The reference fit and interval reproduce; the separation issue above concerns the failure path. |
| Abstract and reproduction (008) | The abstract distinguishes recorded bleeding from true bleeding, states the cause-specific interpretation, and preserves the open backdoor finding. Its counts use the fitted population, not the larger intake denominators in the cohort summary CSV. The displayed workflow runs independently of Quarto rendering. |

### Reference analysis

Of **5,731** ingested eligible initiators, **5,728** had post-index time at
risk. Two celecoxib entries and one comparator entry had zero risk days.
The analysis retained all **43** recorded bleeds: **26 / 2,912** among
celecoxib initiators and **17 / 2,816** among pooled diclofenac, naproxen,
and ibuprofen initiators.

| Model | Cause-specific HR | 95% profile-likelihood CI |
|---|---:|---:|
| DAG-adjusted | 1.1624 | 0.6237–2.2193 |
| Crude | 1.5010 | 0.8213–2.8171 |

The independent Breslow Cox reference agreed with both treatment
coefficients; an independent offset-profile calculation agreed with the
reported bounds to numerical tolerance. The CLI and the R example in
`abstract.qmd` reproduced the findings without changing the source database.
The open backdoor path in the simulator-informed OMOP graph means this
comparison does not establish identification of the true causal effect.

## Verification and environment

- **Passed on rerun:** `tests/check-simulated-cohorts.R`,
  `tests/check-causal-graph-generation.R`,
  `tests/check-dag-baseline-covariates.R`,
  `tests/check-nsaid-study-population.R`, and
  `tests/check-nsaid-outcome-models.R`.
- **Local provenance check failed:** `tests/check-causal-graphs.R` rejects
  the active project's CausalGraph 0.1.0 because its installed metadata lacks
  the GitHub provenance required by
  [`R/define_causal_graphs.R:499–545`](R/define_causal_graphs.R#L499-L545).
  The lock still pins `a478b92e06af0ebaca03e4f1c4754281b8fb54a4`;
  that record was not changed by the CohortMethod update. This failure in
  the active library does not establish that the graph code or recorded
  pin is wrong.
- **Dependency review:** The lockfile adds CohortMethod and eight package
  records without removing or changing any earlier package record.
  Installed CohortMethod 6.0.3 matches the locked `main` commit
  `dd1a2a856ef608547a99d3db2d60d5c872f80dc6`. `renv::status()` also reports
  the intentionally manual installation of `omopsimR`, which is documented
  in the README. An isolated CausalGraph reinstall was stopped when it began
  rebuilding its dependency tree, so the provenance check was not rerun
  against a freshly restored library.
- **Presentation:** Final HTML and Typst/PDF rendered in a scratch directory
  without the simulation database or analysis scripts. The original
  Background, DAG illustration, and Capr examples were preserved.
