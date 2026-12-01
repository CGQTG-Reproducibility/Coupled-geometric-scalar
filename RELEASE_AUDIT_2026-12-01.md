# Release audit — 2026-12-01

## Scope and evidence
- Source branch: `referee/initial-reproducibility-package-20261201`; PR #1 is the reviewed integration vehicle.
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

## Privacy: author-approved historical disclosure
The first 51 commits inspected in PR #1 include an identifiable personal email in Git author metadata. The address is intentionally not repeated in this audit. **On 2026-12-01 the repository owner expressly chose Option A: retain the existing history and accept its public exposure.** This clears the disclosure decision for integration, not the technical fact of public visibility. Future email settings must be changed in GitHub Settings > Emails and in the local Git configuration; the repository connector cannot change account-level email settings.

## Python environment
- Source: successful GitHub Actions run 46640139961 on 2026-12-01, artifact 15485816176 (captured `referee-installed-versions.txt`).
- `requirements-lock.txt` records the exact 19 Python package versions seen in that run, using Python 3.11. The one-command CI was modified to install that file.
- Recheck CI on new head after lock modification. No wheel hashes, OS image digest, or exact Python 3.11 patch version have yet been pinned.

## License and archival
A blanket license should not be inferred. The owner has authorized publication of the research reproducibility package, but contributor rights for all archived scientific programs/data have not been independently established. This repository intentionally does not apply MIT/CC BY 4.0 to every historical asset without that verification. MIT for rights-cleared original code and CC BY 4.0 for rights-cleared original data remain suggested future choices. Absence of a LICENSE grant must not be presented as open-source licensing.

## Publication and editorial follow-up
- [x] Author has frozen numerical programs, figures, reference parameters and original compressed data for Section VI; no scientific modification intended.
- [x] Historical email exposure expressly accepted for current public Git history.
- [x] Exact package versions captured from Actions; seven checks succeeded on commit `caba315a839249f300128a134cf61675d34e487b`.
- [ ] Verify automated checks at any later integration head; record the full resulting commit SHA.
- [ ] Confirm precise caption/table correspondence against any later manuscript revision; this is editorial, not a reason to alter frozen numerical assets.
- [ ] Clarify contributor rights before making a broad MIT or CC BY 4.0 licensing grant.
- [ ] Optional tag and DOI archive when journal submission metadata and rights are settled.

**Scientific numerical reproduction and rights to reuse third-party material are distinct questions.**
