# Coupled geometric–scalar inflation — referee reproducibility package

**Public GitHub repository for the numerical homogeneous F1/F2 analysis of coupled cosmological generalized quasi-topological gravity (CGQTG).** Scientific source data and original solver scripts are supplied without any new parameter search.

> **Status: reproducible numerical package.** The F1/F2 scientific datasets, programs and reference figures are frozen for the manuscript's Section VI. The material is pinned by the Git commit used in any particular analysis; the final journal manuscript and DOI, if any, are separate versioned objects. The source-to-manuscript crosswalk is documented in `RELEASE_AUDIT_2026-12-01.md`.

## How a referee reproduces the numerical analysis

On a machine with Python 3.11 and internet access, clone the repository. From the repository root:

```bash
python -m pip install -r requirements-lock.txt
python reproduce_all.py
```

All outputs are written under `validation/output/`. The command runs, **in order**:

1. `python reproduce.py --check` — verify the original privacy-reviewed historical archive SHA256/CRC, all 57 archived entries, 1,169 first-round trials / 315 `COMPLETE_60`, 4,012 alpha-sensitivity trials / 1,177 `COMPLETE_60`, and the energy identities of 20 retained candidates.
2. `python validation/verify_source_manifest.py` — verify Git blob hashes and exact original bytes of **38** manuscript-figure programs, compressed source datasets, tables, metadata and figure PNGs.
3. `python manuscript_figures/scripts/check_fig2_private_originals.py --source-root manuscript_figures --output validation/output/fig2-original-data` — verify *both exact original orbital CSV.gz inputs*, reconstruct original signed scalar/geometric/radiation Friedmann fractions, and reintegrate five F1 plus five F2 orbits. Checks the original sampled trajectories at matched e-folds; produces `fig2_source_audit.json` and two reconstructed energy-fraction figures.
4. `python validation/reintegrate_manuscript_orbits.py --all` — regenerate all ten reference F1/F2 trajectories, confirm regularity, and compare exit and intermediate acceleration-event times to the original metadata.
5. `python validation/compare_independent_solver.py` — independently coded homogeneous background implementation checks the central F1/F2 exit times.
6. `python validation/regenerate_manuscript_figures.py` — regenerate F1/F2 q(N), epsilon diagnostics, signed 3F-normalized energy fractions, phase portraits using the *stored original mesh*, and conditional Hubble-flow ns-r proxy plots. Outputs newly rendered numerical plots; **not pixel-identical historical PNGs**.

Each command raises an error on numerical inconsistencies. The automatically executed `One-command referee reproduction` GitHub Actions workflow runs the same sequence on a clean checkout, installs dependencies and publishes the resulting figures, reports, and `pip freeze` environment list as a downloadable run artifact.

**Reviewers need not repeat all 5,181 historical randomized search trials** to reproduce the saved trajectories and displayed figures. The raw per-trial tables and original generator scripts are provided for examination and optional extended replay.

## Data, programs, and figure provenance

- `historical_source_public.zip` — 57 original-history source/data artifacts (with four documented privacy-only text replacements); full CSV records and original search and optimization programs.
- `manuscript_figures/scripts/` — pre-existing Python source equations and plotting/validation drivers for F1/F2, including `phase3d_revised.py`, `GI_SF_S02_source_system.py`, `check_fig2_private_originals.py`, `rebuild_F2_surface_and_q.py`, `recalc_F1_surface_and_plot.py`, and `refresh_conditional_nsr_2026.py`.
- `manuscript_figures/data/` — both *exact original* `F1_phase3D_orbits_visual_v2.csv.gz` and `F2_phase3D_orbits_visual_v2.csv.gz`, the F1/F2 original high-resolution `*_surface_vertices_recalc.csv.gz`, original surface faces/visual meshes and q(N) five-orbit CSV.gz datasets.
- `manuscript_figures/metadata/phase3D_visual_v2.json` — parameters, initial data and exit/crossing times for five trajectories per model.
- `manuscript_figures/figures/` — 11 original, byte-identical scientific reference PNGs.
- `comparison/compare_F1_F2_background.py` — second, separately implemented homogeneous numerical solver.
- `validation/SOURCE_MANIFEST.json` — 38 files individually identified with their *unchanged* Git blob hashes and sizes; used by `verify_source_manifest.py`.
- `validation/output/` — generated only during execution and intentionally not treated as original source data.

The scientific checks preserve original source bytes and do not require access to any private GitHub repository. The audit’s Figure 2 check confirms original source identity, actual sampled background tracks, and dynamical reintegration rather than only visual agreement.

## Verified GitHub Actions numerical results

The following have completed with **PASS** in the public PR:

- Original historical source/data integrity and counts.
- Original manuscript-source Git blob integrity.
- Original Figure 2 full-data provenance, signed energy fractions and all ten orbit reintegrations.
- All ten F1/F2 homogeneous orbit exits and acceleration-event comparisons.
- Independent second background implementation, central-exit absolute differences of approximately `2.44e-8` (F1) and `9.49e-9` (F2) e-folds.
- Regeneration of the six main background figure families and the full `python reproduce_all.py` sequence.

Reference central orbit exits: F1 `N_exit ≈ 181.495735717`; F2 `N_exit ≈ 119.255634132`.

At `N_end-60`, the *conditional GR-based homogeneous Hubble-flow proxies* are F1 `(ns,r) ≈ (0.966418,0.005307)`; F2 `(ns,r) ≈ (0.966247,0.000806)`. **These are not computed primordial scalar/tensor spectra of the coupled CGQTG theory.**

## Scope and limits

A successful reproduction establishes the consistency and reproducibility of the **homogeneous FLRW numerical evidence and the listed figures**, not stability of inhomogeneous perturbations, absence of ghosts/gradient instabilities, past-geodesic completeness, reheating, or exact primordial-spectrum predictions. The original randomized proposal sequence for all historical experiments has *not* been re-executed, although raw trials and algorithms are archived.

`requirements-lock.txt` pins the exact installed Python package versions captured from the successful 2026-12-01 GitHub Actions run 46640139961 (artifact 15485816176). `requirements.txt` remains the permissive compatibility range file. The primary one-command GitHub Actions workflow installs the pinned package set. Python 3.11 is used; Python patch release, platform image, operating-system libraries and wheel hashes remain unpinned. A clean successful run after introducing the lock should be confirmed before treating it as validated.

Before claiming an archived paper release, verify mapping between *final manuscript* figures/tables and public outputs, pin a final release commit/tag, review software/data reuse rights and licensing, review commit author metadata and optionally deposit a DOI-citable Zenodo snapshot.

## Privacy and preservation

The public historical ZIP substitutes account-identifying text in four documented files without changing physical formulae or numerical data. **A GitHub organization does not anonymize Git commit authors**. On 2026-12-01 the repository owner expressly chose to preserve the existing public commit author metadata, accepting the previously exposed personal email. This does not change older commits. To protect future commits, configure GitHub's email privacy and local Git `user.email` to an account-specific GitHub `noreply` address; these account settings cannot be configured by this repository.

Contact the paper's corresponding author through the published paper, not via a private development repository.

## Extended independent historical and q=0 surface validation

The optional intensive checks, separate from the one-command referee quick reproduction, are documented in [`validation/EXTENDED_README.md`](validation/EXTENDED_README.md). They audit the archived 5,181 historical trial records **without claiming 5,181 stochastic reruns**; optionally reintegrate the distinct 32-pair local F1/F2 LHS comparison; and recalculate both original high-resolution q=0 meshes with a lower-resolution sensitivity test. All scientific sources, original compressed datasets and paper graphics are preserved. See GitHub Actions `Extended historical and q0 surface audit` and `Intensive 32-pair and full q0 mesh reconstruction` for independently downloadable reports.
