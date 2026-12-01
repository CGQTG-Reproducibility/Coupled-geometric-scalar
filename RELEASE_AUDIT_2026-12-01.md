# Release audit — 2026-12-01

## Scope and evidence
- Source branch: `referee/initial-reproducibility-package-20261201`; PR #1 remains a draft.
- Most recent manuscript located in available research files: `DS_GI_SF_coupled_Geo_to_scalar_v3_6.2.pdf`, dated **2026-11-22**, 79 pages. A manuscript revised after this date has not been supplied for a definitive line-by-line comparison.
- Original reference PNGs, tables, compressed datasets, source scripts and programmatic figure-family map are listed in `MANUSCRIPT_FIGURE_MAP.md`. This is not yet a certified 1:1 mapping to the manuscript's final figure numbers and captions.

## Document discrepancies requiring editorial resolution
- In the available v3.6.2, Abstract is placeholder text, Introduction is empty, and Conclusions has not been completed.
- The available text has unresolved cross-references near the discussion following background Eqs. (25)–(28) (shown as `??III`), and in Sec. III.A near the reference to Friedmann (shown as `Eq. (??)`).
- Version dated Nov 22 cannot certify edits to the manuscript made later in November. Check final figures, captions, initial condition tables, figure numbers and all reported F1/F2 parameter values before release.
- The numerical figure automation validates homogeneous F1/F2 orbit diagnostics and visual plots; it does not calculate original full-resolution q=0 surface meshes from scratch, rerun all historical stochastic trials, or compute primordial perturbation spectra.

## Privacy: blocking release
The first 51 commits inspected in PR #1 include the connected account's **personal email address in Git author metadata**. The private email is intentionally not repeated here. This remains exposed in the public PR history. Do not merge this history without the author's affirmative decision to publish that identity, or a properly executed, independently verified history replacement. Merely changing the current GitHub profile settings will not remove email from old commit objects; squash merging does not by itself make the public PR history disappear.

## Python environment
- Source: successful GitHub Actions run 46640139961 on 2026-12-01, artifact 15485816176 (captured `referee-installed-versions.txt`).
- `requirements-lock.txt` records the exact 19 Python package versions seen in that run, using Python 3.11. The one-command CI was modified to install that file.
- Recheck CI on new head after lock modification. No wheel hashes, OS image digest, or exact Python 3.11 patch version have yet been pinned.

## License and archival
Before a public license grant, determine that the depositor has permission to license every code and data asset, including archived contributor scripts and third-party material. Suggested code: MIT; original numerical datasets: CC BY 4.0; note images and third-party content may need separate permission. Do not publish a blanket license prematurely.

## Release gate (NOT PASSED)
- [ ] Author-approved correspondence with final manuscript version: every figure/table/caption/parameter
- [ ] Public commit identity review and either accepted disclosure or clean-history replacement
- [ ] Rights-cleared license grant
- [ ] New exact-lock CI pass at latest head
- [ ] Tag immutable release SHA and then merge PR #1 safely

**The existence of a successful historical CI run is not evidence that these final gates are passed.**
