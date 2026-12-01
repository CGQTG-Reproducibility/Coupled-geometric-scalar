# Verified extended numerical audit — 2026-12-01

GitHub Actions intensive workflow: https://github.com/CGQTG-Reproducibility/Coupled-geometric-scalar/actions/runs/46683341774

Status: **SUCCESS** for the intensive independent full mesh reconstruction and paired 32-sample run (CI head eda2f30b49813a0035dcfb643da45b882696dc5a). These reports are archived as `intensive-extended-F1-F2-validation` Actions artifacts.

## Historical source archive

- 57 source ZIP members, SHA256 `8c1bba7dba7c560607e17615e5eb779e42ef5029bf83be463dc7d7346f682591` verified.
- First-round historical records 1,169 (315 COMPLETE_60).
- Alpha-sensitivity historical records 4,012 (1,177 COMPLETE_60).
- 20 archived alpha candidates passed energy identity tests.
- **No full stochastic/adaptive reintegration of 5,181 historical attempts is claimed.**

## Local paired six-dimensional comparison

- 32 matched pairs = **64 newly integrated F1/F2 cases**; deterministic LHS seeds 20261117 and 20261118.
- Strict criterion COMPLETE_60: **F1 0/32, F2 32/32**, as in the original comparison.
- Largest relative mismatch in paired initial radiation: **4.44 × 10^-16**.
- This local 6D experiment is not a global viability-volume measurement.

## Independently recalculated high-resolution acceleration boundaries

| Quantity | F1 | F2 |
|---|---:|---:|
| Original full grid | 132×160×220 | 128×170×230 |
| Full recomputation vertices | 68,347 | 71,836 |
| Full recomputation retained faces | 79,548 | 92,077 |
| Sampled symmetric P95 full-versus-archived point distance | 0 | 0 |
| Sampled P95 absolute q residual, full-resolution | 0.002625 | 0.017367 |
| Coarse grid | 66×80×110 | 64×85×115 |
| Symmetric P95 distance coarse-versus-archived | 0.022452 | 0.032622 |
| Sampled max distance coarse-versus-archived | 0.056107 | 0.141115 |
| Sampled P95 absolute q residual, coarse | 0.009968 | 0.027602 |

All sampled retained vertices satisfied finite q, nonnegative radiation within the implemented tolerance and positive D,C_H. Coarse-resolution differences demonstrate resolution dependence, not rigorous convergence or topological equivalence. The especially larger F2 extreme-point difference (0.141) should not be mischaracterized as zero or as a discontinuity of the continuous physical flow.

## Separate manuscript viability campaign records

Public `validation/surveys/` contains the exact original per-trial tables (unchanged Git blob identity) for:

- F1: 212 exploratory rows (82 complete) and 32 local robustness rows (32 complete), total **114/244**.
- F2: 143 exploratory rows (39 complete) and 96 near-reference rows (66 complete), total **105/239**.

These numbers refer to distinct survey designs; they are not unbiased success probabilities or globally comparable viable volumes. The 32 F1 local robustness rows are also not to be conflated with the separate 32 *paired* six-dimensional F1/F2 runs.

An updated automated audit verifies the integrity and counts of those four survey files against the unchanged source Git blob hashes. This update was added after the above intensive run, and its own subsequent Actions result must be checked separately.

## Reuse and scope

Original plotting, geometry and ODE programs and paper numerical datasets were not modified to obtain these checks. No extra primordial perturbative predictions, reheating model or full global viable-region proof is claimed.
