# Coupled geometric–scalar inflation: F1/F2 numerical reproducibility

Public **referee draft** for the *homogeneous background* analysis of coupled cosmological generalized quasi-topological gravity (CGQTG).

> **Release status: VALIDATED CORE; INCOMPLETE ORIGINAL-DATA ARCHIVE.**
> The original source integrators re-integrate all 10 reference F1/F2 trajectories, and GitHub Actions regenerates the principal background-figure families. The original, large per-sample figure-2 orbital CSV.gz files and some high-resolution recalculated 3D surfaces are **not yet in the public archive**. Do not treat this draft as a final full-provenance research release.

## Quick start — no new stochastic searches

Requires Python 3.11 or compatible runtime:

```bash
python -m pip install -r requirements.txt
python reproduce_all.py
```

The program, in order, (i) verifies `historical_source_public.zip` and saved trial counts, (ii) checks **34** originally-sourced reference scripts, tables, compressed datasets and PNGs by their exact Git blob hashes, (iii) numerically re-integrates **all 10 original F1/F2 FLRW trajectories**, validating numerical exits and event crossings against `manuscript_figures/metadata/phase3D_visual_v2.json`, and (iv) renders q(N), epsilon diagnostics, signed 3F-normalized energy fractions, 3D visual-mesh portraits and conditional homogeneous ns-r proxy plots. Outputs are placed in `validation/output/`.

No script changes the physical equations or launches the original 5,181-point historical search.

## Existing source files and data

- `historical_source_public.zip`: 57 privacy-reviewed historical archive entries, including original search scripts and CSV results.
- `reproduce.py --check`: validates 1,169 first-round trials / 315 `COMPLETE_60`, and 4,012 alpha-sensitivity trials / 1,177 `COMPLETE_60`; also checks 20 archived candidate-energy identities.
- `manuscript_figures/scripts/`: original F1/F2 homogeneous model and manuscript-figure programs, including exact-orbit, surface, Fig. 2 original-source checker and conditional observational proxy code.
- `manuscript_figures/data/`: original stored q(N) five-orbit CSV.gz files and original reduced and recalculated surface *faces* meshes plus reduced (visual) vertex meshes. Not every high-resolution binary input is present.
- `manuscript_figures/metadata/phase3D_visual_v2.json`: the original five orbits per model, parameters and integration-event reference values.
- `manuscript_figures/figures/`: **11 byte-identical** reference PNG plots (F1/F2 phase portraits, q(N), epsilon, energy fractions, conditional ns-r and combined fraction figure).
- `validation/SOURCE_MANIFEST.json` + `validation/verify_source_manifest.py`: full byte-level Git object identity audit for **34** original transferred source/data/image files.
- `comparison/compare_F1_F2_background.py`: original independent comparative background code.

## Numerical verification already run by GitHub Actions

**FLRW homogeneous orbits:** 5/5 F1 and 5/5 F2 exit times agree with the archived values, within specified tolerances. The archived central orbit exit times are approximately 181.495735717 (F1) and 119.255634132 (F2) e-folds.

**Conditional homogeneous Hubble-flow diagnostics, at N_end - 60:** F1 `(ns,r) ≈ (0.966418,0.005307)`; F2 `(ns,r) ≈ (0.966247,0.000806)`. These use *canonical first-order GR-based background proxies*, **not** predictions for the coupled theory's primordial perturbation spectra.

GitHub Actions generates the curves from the source equations and parameter data; its regenerated images are **not claimed to be pixel-identical** with historical plotting output. Review CI artifacts `flrw-f1-f2-orbit-regression` and `regenerated-F1-F2-manuscript-figure-families`.

## Important remaining limits (not concealed)

1. The original private-repository figure-2 files `F1_phase3D_orbits_visual_v2.csv.gz` (2,844,922 bytes) and `F2_phase3D_orbits_visual_v2.csv.gz` (2,865,813 bytes) are **not** in the public branch. The existing `check_fig2_private_originals.py` cannot establish byte-for-byte data provenance until they are added.
2. The recalculated higher-resolution phase-space surface *vertex* CSV.gz files, approximately 1 MB each, are not in the public archive; the supplied `visual_v2` meshes permit regeneration of comparable, lower-resolution 3D visualizations.
3. Full independent *theory-level implementation*, full historical random/adaptive generator replay, and perturbative stability / primordial-spectrum predictions are not part of this package.
4. The exact final manuscript figure/table-to-source-file mapping and complete environment lock still require referee-release sign-off.

## Privacy and reproducibility conventions

The public historical archive contains documented **privacy-only** substitutions in four text artifacts. Numerical arrays and formula-bearing source code are unchanged. Author name/email fields within future Git commits and final DOI deposit must be inspected separately.

The manuscript's conclusions about regular *homogeneous* exit and conditional diagnostics must not be extended to full quantum or cosmological-perturbation viability without a separate calculation.
