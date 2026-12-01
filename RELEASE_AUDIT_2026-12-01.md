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

## Provisional manuscript-to-repository comparison (v3.6.2 ONLY)
- Manuscript Fig. 1 (p. 32): two F1/F2 3D portraits and q(N) panels. Repository has `F1_phase3D_paper_square_recalc.png`, `F2_phase3D_paper_square_recalc.png`, `q_F1_N.png` and `q_F2_N.png`. Caption notes potentially fragmented q=0 zero-set and continuous trajectories; this is conceptually consistent with the asset map. Exact visual or byte correspondence to the PDF panels is not yet certified.
- Manuscript Fig. 2 (p. 33): two energy-fraction panels. Repository has `Omega_phi_geo_r_F1_N_paper_square.png` and `Omega_phi_geo_r_F2_N_paper_square.png` and the original compressed orbit data. Caption correctly calls the geometric correction signed and fractions normalized to 3F. CI performs exact original-data checks.
- Manuscript Fig. 3 (p. 34): two conditional n_s/r panels. Repository has `F1_conditional_ns_vs_r_Planck_BK_paper_square.png` and `F2_conditional_ns_vs_r_Planck_BK_paper_square.png`; conditional proxy limitation and BK18 bound 0.036 are consistent with the validation documentation. The manuscript's Planck 2018 marginal band should be compared with the exact archived PNGs.
- Manuscript Table I (p. 27): homogeneous critical points. No table of paper-to-CSV cell-level equality has been certified.
- Manuscript Table II (p. 29): analytic F1/F2 tower properties; requires symbolic/manual source equation audit rather than image-file matching.
- Manuscript Table III (pp. 29–30): viability requirements; requires checking criteria against the exact search/validation implementations.
- Manuscript Table IV (p. 31): numerical survey frequencies: F1 114/244; F2 105/239; matched LHS pairs 0/32 vs 32/32. Historical archive quick test checks 1,169 + 4,012 historical rows, not necessarily these manuscript-specific summarized survey subsets; reconcile campaign provenance before asserting equality.
- Main-text reference F1 (p. 30): gamma1=0.10, f0=0.2658, nu=0.09749, alpha=1.616, Xi=9.933, N_exit~181.50. Reference F2: gamma2=44.14, f0=0.4081, nu=0.009628, alpha=0.2347, Xi=1.808, N_exit~119.26. The CI documented exit times 181.495735717 (F1) and 119.255634132 (F2), numerically consistent at the displayed precision. Exact initial-condition matching to machine precision still requires comparison with original per-orbit metadata.
- Original manuscript v3.6.2 contains unresolved cross-reference `Appendix ??` on p. 29 and additional unresolved reference in Appendix A (p. 38). Fix these before submission.
- Important: the v3.6.2 Introduction/Abstract and conclusion are unfinished. No claim is made that this PDF is the final submitted version.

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
