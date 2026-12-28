# Evidence-budget supervision for sparsely monitored HIV-1 dynamics

Public reproducibility package accompanying manuscript V8 (software release 1.0.0).

Software citation creators: Shima Samadzadeh and Ali Akbarzadeh Kalat. The corresponding manuscript is titled *Evidence-budget supervision for sparsely monitored HIV-1 dynamics: output certificates and patient-calibrated comparisons*. Cite the version-specific DOI on the Zenodo record. This is research software, not a medical device or clinical treatment recommendation.

## What is included

- All nine original V8 Python scripts, copied without alteration. These implement the model equations, supervisory policies, comparators, simulations, reports, audit, ablation, independent solver checks and retrospective clinical replay.
- Two supplementary scripts for local data preparation and verification of public simulation cases.
- `data/luo_table2.csv`: published fitted parameter summary values (not original clinical records), transcribed from Luo et al. (2012), Table 2, with attribution under the source Creative Commons Attribution license. See `data/README.md`.
- `reference_results/`: 11 filtered CSV files containing the original V8 outputs for the Luo/AutoVac model parameter scenarios and synthetic models only. These include 4,720 simulated runs, 320 model vectors (20 AutoVac ideal/capped scenarios derived from 10 fits, plus 300 synthetic vectors), 80 step-halving checks, 38 independent solver checks, and 250 ablation runs. The rows are simulations or published fitted-parameter-derived quantities, not participant clinical measurements. The original textual CSV cells were preserved when filtering.
- Requirements, Makefile, checksums, source attributions and citation metadata.

No original clinical records, Stafford table values, Stafford-derived records, mixed-cohort plots, unpublished manuscript, thesis, or internal review correspondence are included. Full V8 counts differ from the public subset. The private manuscript archive is retained separately by the research team.

## Installation and verification without external data

Python 3.13.5 was used with the package versions in `requirements.txt`. From the extracted archive root on Linux/macOS:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
make smoke
```

On Windows, activate the environment using `.venv\Scripts\activate` and run `python code/test_policy.py` and `python code/public_check.py` directly. `make smoke` runs the 1,005 original policy tests and reruns 10 representative V8 simulation cases, comparing all 18 metrics against archived reference values. It uses no restricted input files. To rerun all 4,720 public simulation cases from the exported model parameter vectors, execute `make public` (or `python code/public_check.py --all`). This can take substantial computation time. The public verification pathway uses the unchanged V8 simulation functions; it does not recreate the full paper's tables or clinical figure. Generated outputs go to `results/`, distinct from the reference files. The full public suite was not rerun when assembling this release; see `VALIDATION.md`.

## Reproducing the complete V8 computational study

Obtain the two omitted inputs directly from their original sources as described in `data/README.md`. After obtaining lawful access and preparing the local files, run:

```bash
make full
```

This invokes the original V8 simulation, report, audit, feasibility, ablation, independent solver and clinical-replay scripts and regenerates the full computational outputs (5,580 principal simulations, 120 step-halving checks, 500 ablation runs, 48 selected independent checks, and the retrospective clinical replay). On a system without Make, execute the corresponding commands in `Makefile` in order after creating `results/` and `figures/`. To reproduce the clinical replay only, execute `make clinical` after preparing ACTG 315 data. The manuscript PDF and LaTeX source are intentionally not distributed here, so `make full` does not compile the manuscript. Input files and locally derived outputs must not be re-uploaded unless their redistribution rights and privacy obligations are satisfied.

## Numerical definitions and limitations

`patient_runs.csv`: each row is a simulated policy/scenario/seed, not an independent clinical patient. `mean_action` is the time-average dimensionless command; `mean_efficacy` equals that command times the modeled efficacy ceiling. `sustained_day` is the first reporting grid point after the final above-threshold point, or missing if no sustained suppression through day 365. The restricted mean uses day 365 for missing sustained times. `log_burden` integrates positive excess log10 RNA above the assay threshold. Model codes 0, 1, 2 and 3 indicate the basic, reservoir, macrophage and resistance models respectively. `V4 monthly` is the internal policy label for the Monthly comparator. Noise seeds are repeated scenarios, not additional people. In AutoVac, the model uses exponentiated published log means rather than posterior draws; the efficacy ceiling is a hypothetical model choice. No actual therapeutic dose, toxicity or clinical safety claim follows from these calculations. Clinical replay is observational, not causal validation.

For full cohort definitions, equations and interpretations, consult the accompanying manuscript when available. The archive is a public subset; it does not establish clinical validity or certify rights in omitted material.

## Rights and citation

See `LICENSE`, `RIGHTS.md`, `THIRD_PARTY_NOTICES.md`, `data/README.md`, and `CITATION.cff`. Original software contributions are licensed under MIT with the copyright notice naming Shima Samadzadeh; original numerical outputs are offered under CC BY 4.0 where rights permit. The original Luo data license is preserved separately. Cite the archive version DOI and the original data sources. Research and implementation were developed with generative-AI assistance; the research team is responsible for review, accuracy, authorship, rights and any required journal disclosure.
