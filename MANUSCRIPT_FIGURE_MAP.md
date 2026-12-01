# Manuscript background-figure/source correspondence — final manuscript check required

This map is organized by physical content, **not by manuscript figure number**, since the authoritative final manuscript numbering must be checked before release.

| Figure family | Original reference assets | Programs / source data | Validation |
|---|---|---|---|
| F1/F2 3D phase portraits and q=0 boundary | `manuscript_figures/figures/F1_phase3D_paper_square_recalc.png`, `F2_phase3D_paper_square_recalc.png` | `phase3d_revised.py`, `recalc_F1_surface_and_plot.py`, `rebuild_F2_surface_and_q.py`; exact original *recalc* high-resolution vertex/face CSV.gz files and reduced visual meshes | Git byte identity, 10-orbit model integration, regenerated 3D visual meshes; **high-resolution surfaces not recomputed from scratch in default one-command run** |
| F1/F2 energy fractions, signed geometric term (Fig. 2 original-data provenance) | `Omega_phi_geo_r_F1_N_paper_square.png`, `Omega_phi_geo_r_F2_N_paper_square.png` | `check_fig2_private_originals.py`; original `F1_phase3D_orbits_visual_v2.csv.gz` and `F2_phase3D_orbits_visual_v2.csv.gz`, original metadata | **PASS** exact original ZIP-byte-compatible Git blob IDs, Friedmann fraction reconstruction and ten orbit-by-orbit ODE comparisons |
| F1/F2 q(N) | `q_F1_N.png`, `q_F2_N.png` | `rebuild_F2_surface_and_q.py`; `q1_N_five_orbits.csv.gz`, `q2_N_five_orbits.csv.gz`; orbit integrator | Regenerated new curves and saved original compressed CSVs; original reference PNGs preserved |
| Hubble-flow epsilon diagnostics | `epsilon1_F1_N_paper_square.png`, `epsilon1_F2_N_paper_square.png` | exact homogeneous `phase3d_revised.py` / `GI_SF_S02_source_system.py`, archived orbit inputs | Numerically regenerated epsilon1 and epsilon2 from source integrations; not a claim of pixel-identical historical PNG |
| Homogeneous conditional ns-r proxy plots | `F1_conditional_ns_vs_r_Planck_BK_paper_square.png`, `F2_conditional_ns_vs_r_Planck_BK_paper_square.png` | `refresh_conditional_nsr_2026.py`; recorded reference initial conditions | Regeneration PASS, reference at N_end-60: F1 (0.966418,0.005307); F2 (0.966247,0.000806). **Not primordial theory spectra** |
| Initial-condition / homogeneous numerical exploration | Historical 1169 and 4012 archived attempts and 20 selected alpha candidates | `historical_source_public.zip`, `reproduce.py` | Exact archive integrity, count and energy-identity checks PASS; full historical stochastic-stream replay not part of quick reproduction |

## Exact original compressed source files now publicly present

- `data/F1_phase3D_orbits_visual_v2.csv.gz` — 2,844,922 bytes, Git blob SHA1 `bd112a081dbf864c20e7e285f29daf2ffe1c774e`
- `data/F2_phase3D_orbits_visual_v2.csv.gz` — 2,865,813 bytes, SHA1 `928d77d7377f15cb146deb833d77575b3eb82e5d`
- `data/F1_phase3D_surface_vertices_recalc.csv.gz` — 1,030,783 bytes, SHA1 `33bcfe65ae5174c09bd508aa7feb2c7db4266304`
- `data/F2_phase3D_surface_vertices_recalc.csv.gz` — 1,082,630 bytes, SHA1 `dc318c638511745806597166421a26783f0239dd`

Paths above are relative to `manuscript_figures/`. Exact source byte checks are driven by `validation/SOURCE_MANIFEST.json`.

## Still to review before final release

- Compare **all** figure panels/tables and captions of the exact manuscript submitted to the journal against the current map and reference assets; identify any paper-only images not already tracked.
- Check every saved parameter/initial-data table against the final manuscript.
- Tag a fixed release, record the execution environment, decide license and review public commit identity before permanent archival deposit.
