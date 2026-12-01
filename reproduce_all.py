#!/usr/bin/env python3
"""Run the public referee checks and regenerate F1/F2 homogeneous figures.

Usage:
    python -m pip install -r requirements.txt
    python reproduce_all.py

All numerical outputs are written to validation/output. The 5181 historical
stochastic trials are NOT rerun; original archived CSVs are audited instead.
"""
import subprocess
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
steps=[
    ["reproduce.py","--check"],
    ["validation/verify_source_manifest.py"],
    ["manuscript_figures/scripts/check_fig2_private_originals.py",
     "--source-root","manuscript_figures","--output","validation/output/fig2-original-data"],
    ["validation/reintegrate_manuscript_orbits.py","--all"],
    ["validation/compare_independent_solver.py"],
    ["validation/regenerate_manuscript_figures.py"]
]
for parts in steps:
    cmd=[sys.executable,*parts]
    print("\n=== RUNNING", " ".join(parts),"===",flush=True)
    subprocess.run(cmd,cwd=ROOT,check=True)
print("\nPASS referee initial reproduction stages: historical integrity, 38 source blob IDs, 10 original FLRW orbits, second numerical implementation, regenerated plot families.")
print("Figure 2 exact original gzip source, signed fraction algebra, and ten-orbit sample-by-sample comparison included.")
