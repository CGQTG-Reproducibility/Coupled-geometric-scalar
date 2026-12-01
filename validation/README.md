# Referee numerical validation — executed stages

From the repository root, install the constrained original numerical runtime and execute `python reproduce_all.py`.

| Scientific or provenance check | Script | Observed public CI status |
|---|---|---|
| Historical source ZIP, trials and 20 saved candidate energies | `reproduce.py --check` | PASS |
| 38 original figure source assets vs Git blob identities | `validation/verify_source_manifest.py` | PASS |
| Figure 2 complete, exact original F1/F2 orbit gzip input, signed energy fractions, ten sample-by-sample reintegrations | `manuscript_figures/scripts/check_fig2_private_originals.py` | PASS |
| Five F1 and five F2 exits and intermediate acceleration-event metadata | `validation/reintegrate_manuscript_orbits.py --all` | PASS |
| Second pre-existing, separately coded homogeneous solver | `validation/compare_independent_solver.py` | PASS |
| Regenerated q(N), epsilon, energy fractions, 3D surface/trajectories and homogeneous conditional ns/r proxies | `validation/regenerate_manuscript_figures.py` | PASS |
| All preceding checks in one clean-checkout workflow | `reproduce_all.py` | PASS |

All reports and regenerated images are attached as GitHub Actions artifacts. Reference images in `manuscript_figures/figures/` are preserved as byte-identical originals. A regenerated image is **not** necessarily pixel-identical due to plotting backend, font differences, DPI and output-format version.

The numeric differences between two separately coded FLRW solvers for the dormant-reference final exit are about `2.44e-8` e-folds for F1 and `9.49e-9` for F2.

**Not claimed**: replay of 5181 original adaptive/randomized search integrations, perturbative consistency, full primordial spectra, a proof of global viability, or a full independent derivation of the CGQTG field equations.

**Final release gates**: review each final manuscript figure and numerical table against source; assign a fixed DOI/commit/tag; decide license; pin exact Python environment; assess public commit name/email metadata. Do not equate public PR draft validation with publication of the final `main` release.
