# Extended referee validation: historical campaigns and q=0 surfaces

These are **new, read-only audit programs**. They never alter original physical source scripts, historical CSV.gz or paper PNGs; reports are saved separately.

## Quick public checks (Python 3.11)

```bash
python -m pip install -r requirements-lock.txt
python validation/audit_historical_campaigns.py
python validation/audit_q0_surfaces.py
```

Historical: validates the archived 1,169 first-round and 4,012 alpha-sensitivity rows, SHA256/CRC, status counts and identities for 20 winners. **This is not a replay of 5,181 historical stochastic integrations.** The 5,181 historical records are NOT the same sample as the 244/239 independent viable-region surveys reported in the earlier manuscript.

Surface: validates indexed triangulations, q=epsilon1-1 residual and physical admissibility on sampled vertices of the archived recalculated high-resolution meshes. It does NOT recompute full surfaces in quick mode.

## Optional intensive re-computation

```bash
python validation/audit_historical_campaigns.py --replay-matched-32
python validation/audit_q0_surfaces.py --full --sensitivity
```

The paired-LHS command recomputes 32 matched pairs = 64 homogeneous integrations, seeds 20261117/20261118, and checks F1 0/32 vs F2 32/32 COMPLETE_60 and identical initial radiation. It does **not** rerun the 5,181 historic adaptive proposals or the separate 244 F1 / 239 F2 survey samples. Full stochastic replay requires proof of exact proposal streams, seeds, saved RNG states, stopping rules and scripts.

The surface command recomputes unchanged original F1/F2 q=0 surface generators at grids 132x160x220 and 128x170x230, tests physical mesh residuals, and compares with lower-resolution 66x80x110 and 64x85x115 runs. JSON reports provide sampled bidirectional nearest-neighbor distances and 95th-percentile errors. These numerical distances are not a proof of global level-set topology. The validator uses original computational functions and does not invoke their data-overwriting main() functions.

## Run from GitHub Actions

Go to Actions > Extended historical and q0 surface audit > Run workflow, on main. Choose recompute_full_meshes, resolution_sensitivity, and/or replay_matched_32. Quick audits also run on changes to the validation scripts. Reports are stored as GitHub Actions run artifacts.

## What success does and does not establish

- Historical quick PASS: archive provenance and counts, not re-execution of all historical solvers.
- Mesh quick PASS: consistency of archived physical sampled mesh vertices, not full recomputation.
- Full surface and resolution PASS must be checked in a distinct intensive run before claiming validated convergence.
- Matched 32-pair PASS checks a local 6D comparison, not global 7D viability volume.
- None of these steps predicts primordial coupled-CGQTG perturbation spectra.

## Independently audited published survey data

The four original survey CSVs supporting the manuscript's F1 114/244 and F2 105/239 counts are now independently checked by the historical audit, including unchanged Git blob SHA-1 fingerprints. In the **public** repository they are at `validation/surveys/`; the **private** original copies remain in `GI_SF_search_cascade/Model_F1/Sol4/tables/` and `GI_SF_search_cascade/Model_F2/04_Viable_Region/results/`. The public tables are byte-identical copies, not reconstructed or rounded data. Read `INTENSIVE_VALIDATION_RESULTS_2026-12-01.md` (in this directory) for completed full-mesh and local-LHS test results. The historical 5,181 stochastic integrations remain archived rather than individually reexecuted.
