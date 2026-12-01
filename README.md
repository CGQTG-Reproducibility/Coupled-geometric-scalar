# Coupled geometric–scalar inflation: reproducibility package

**Public reproducibility repository for homogeneous F1/F2 geometric–scalar inflation analyses.**

> **DRAFT — NOT YET READY FOR REFEREE RELEASE.** The current PR publishes only the initial reproducibility structure. Historical CSV files, the existing solver scripts for the main figures, and a clean-room reproduction remain to be incorporated and verified. Do not claim that the published manuscript has already been reproduced.

## Intended source layout

- `historical/first_round/`: original historical F1 and F2 search/extension scripts, archived CSV trial logs, winner data.
- `historical/alpha_sweep/`: original alpha-sensitivity search scripts, 20 per-alpha CSV logs, validated candidates.
- `src/`: original numerical integration and plot-production scripts for homogeneous F1/F2 physics (not yet uploaded).
- `data/`: original archived trajectory and figure CSV datasets (not yet uploaded).
- `figures/`: reference figures supporting the manuscript (not yet uploaded).
- `validation/`: audit boundaries, status, and numerical checks.

## Stage 1: historical count check

Once the historical datasets have been committed, run:

```bash
python reproduce.py --check
```

This checks **1,169** first-round trials / **315** `COMPLETE_60`, **4,012** alpha-study trials / **1,177** `COMPLETE_60`, and the relation `E=3 Xi (1+Bi)` for the **20** saved validated alpha candidates. A pass **does not** certify a new solver execution or full replay of stochastic searches.

## Subsequent reproduction

```bash
python -m pip install -r requirements.txt
```

A validated one-command reproduction of all published figures is still pending. The final package must demonstrate independent F1/F2 integrations and regenerated orbits, q(N), epsilon diagnostics, energy fractions, and conditional GR-based proxy diagnostics. Do not invent figure data or treat the conditional proxies as primordial predictions of the coupled theory.

## Privacy and provenance

The original historical ZIPs include private upstream account/repository names. The prepared public source copy redacts only identifying text in four documented files, not numerical values or algorithms. See `PRIVACY_REVIEW.md`. Commit metadata and full upstream references require separate review. Do **not** upload the unredacted private archive ZIPs to this public repository.

## Current release status

- Initial README, checker, dependency list, scope statement, privacy summary and strict CI: **committed to draft PR**.
- Original historical source/data import: **pending**.
- Primary manuscript plot source/data import and reproducibility test: **pending**.
- Independent numeric comparison with the accepted manuscript: **pending**.

The release must remain flagged as incomplete until all relevant checks pass.

## Single-file upload for the complete *historical* source/data archive

The public release archive has been checked locally: 57 members, CRC valid, two
original search campaigns (1,169 and 4,012 trial CSV records), 20 saved
candidate-energy checks. Source scripts are preserved in the same archive.

**To publish the archive (one browser upload, no GitHub Desktop):**
1. Download `Coupled-geometric-scalar_PUBLIC_DRAFT.zip` supplied in ChatGPT.
2. Rename the downloaded file **without extracting/recompressing** to
   `historical_source_public.zip`.
3. Navigate on GitHub to branch `referee/initial-reproducibility-package-20261201`
   (not `main`), choose *Add file → Upload files*, drag this ZIP, then
   *Commit changes* directly to that branch.
4. The open PR #1 will update automatically. Its GitHub Actions check will run
   `python reproduce.py --check` directly against the ZIP.

**Original reviewed ZIP SHA256:**
`8c1bba7dba7c560607e17615e5eb779e42ef5029bf83be463dc7d7346f682591`

This archive covers the historical campaigns only. It is not a substitute for
the separate pre-existing main-manuscript trajectory and plot-generation
scripts; these still require a cross-check against the submitted manuscript.
No independent clean-room FLRW numerical rerun is claimed at this stage.
