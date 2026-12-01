# Validation stages

1. **Archive integrity** — `python reproduce.py --check` compares the historical trial counts (1,169 and 4,012), COMPLETE_60 counts (315 and 1,177), and 20 saved candidate energy identities. Fails if the original CSVs have not yet been committed.
2. **Candidate re-integration** — PENDING. Must use the original F1/F2 background integrator with declared solver tolerances and report differences from archived orbital outputs.
3. **Figure regeneration** — PENDING. Exact figure source files and data must be cross-matched to the final manuscript.
4. **Full stochastic campaign replay** — NOT EXECUTED. Separate from reproducing a figure or reintegrating published trajectories.

A successful stage (1) is **not** a successful stage (2), (3) or (4). Do not advertise journal-ready reproducibility until the corresponding stages are independently verified.
