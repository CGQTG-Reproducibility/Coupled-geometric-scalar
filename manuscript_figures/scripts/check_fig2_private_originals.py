#!/usr/bin/env python3
"""Verify the exact committed Fig. 2 sources, re-integrate and replot.

Run from repository root:
python GI_SF_search_cascade/Graphic_F1_F_2/scripts/check_fig2_private_originals.py

Inputs are pinned, authenticated original CSV.gz blobs. This script never
modifies existing figure or source files.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import numpy as np

PINNED = {
    "F1": ("bd112a081dbf864c20e7e285f29daf2ffe1c774e", 2844922),
    "F2": ("928d77d7377f15cb146deb833d77575b3eb82e5d", 2865813),
}
REQUIRED = ("N", "x", "z", "U", "Omega_phi", "Omega_r")


def load_archive(path: Path, model: str) -> dict:
    raw = path.read_bytes()
    blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
    expected_sha, expected_bytes = PINNED[model]
    if len(raw) != expected_bytes or blob != expected_sha:
        raise ValueError(f"{model}: expected original Git blob {expected_sha}, got {blob} ({len(raw)} bytes)")
    rows = {f"{model}_orbit_{i}": {k: [] for k in REQUIRED} for i in range(1, 6)}
    with gzip.open(path, "rt", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not set(REQUIRED + ("case",)).issubset(reader.fieldnames):
            raise ValueError(f"Incorrect source columns in {path}")
        for rec in reader:
            name = rec["case"]
            if name not in rows:
                raise ValueError(f"Unexpected orbit {name!r} in {path}")
            for k in REQUIRED:
                rows[name][k].append(float(rec[k]))
    for case, values in rows.items():
        for key in REQUIRED:
            values[key] = np.asarray(values[key], dtype=float)
        ns = values["N"]
        if len(ns) < 100 or not np.all(np.isfinite(ns)) or abs(ns[0]) > 1e-12 or not np.all(np.diff(ns) > 0):
            raise ValueError(f"Invalid e-fold sampling: {case}")
        if any(not np.all(np.isfinite(values[k])) for k in REQUIRED):
            raise ValueError(f"Nonfinite samples: {case}")
    return {"sha256": hashlib.sha256(raw).hexdigest(), "blob_sha1": blob,
            "bytes": len(raw), "orbits": rows}


def fractions(model: str, values: dict, params: dict):
    """Independently recover the signed, 3F-normalized Friedmann fractions."""
    x, z, U = (values[key] for key in ("x", "z", "U"))
    if np.any(np.abs(x) >= 1) or np.any(U <= 0) or np.any(U >= 1):
        raise ValueError(f"{model}: outside regular compact chart")
    X = U / (1 - U)
    gamma, f0, nu, alpha = (float(params[k]) for k in ("gamma", "f0", "nu", "alpha"))
    s = x / np.sqrt(1 - x*x)
    f = f0*z
    fp = f0*(1-z*z)/np.sqrt(6*alpha)
    if model == "F1":
        e = np.exp(X)
        B = gamma*X**2*e
        w = gamma*X*((X+2)*e-2)
    else:
        e = np.exp(X*X)
        B = gamma*X**3*e
        w = gamma*X*((1+X*X)*e-1)
    op = (s*s + nu*z*z/(3*X))/(1+B)
    og = (f*B - np.sqrt(6)*w*fp*s)/(1+B)
    rr = 1-op-og
    return op, og, rr


def plot_one(model: str, data: dict, output: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = data["N"]
    curves = (
        (data["Omega_phi"], r"$\Omega_\phi$", "#233b59"),
        (1-data["Omega_phi"]-data["Omega_r"], r"$\Omega_{\mathrm{geo}}$", "#cb4335"),
        (data["Omega_r"], r"$\Omega_r$", "#218776"),
    )
    fig, ax = plt.subplots(figsize=(7.1, 5.6))
    for y, label, color in curves:
        ax.plot(n, y, label=label, color=color, lw=1.8)
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$\Omega_i(N)$")
    ax.grid(alpha=.15)
    ax.legend(frameon=False)
    ax.set_xlim(0, max(200, float(n[-1])+3))
    inset = ax.inset_axes((.48,.43,.47,.40))
    for y, _, color in curves:
        inset.plot(n, y, color=color, lw=1.45)
    inset.set_xlim(0,7)
    inset.set_xlabel(r"$N$", fontsize=9)
    inset.grid(alpha=.2)
    output.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(output/f"Omega_phi_geo_r_{model}_verified_from_original.{extension}",
                    dpi=250, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, default=Path("fig2_audit_output"))
    parser.add_argument("--tolerance", type=float, default=5e-4)
    parser.add_argument("--skip-reintegration", action="store_true",
                        help="Check pinned source and algebra only; no ODE reruns")
    args = parser.parse_args()
    source = args.source_root.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    report = {"source_root":str(source), "status":"FAIL", "tolerance":args.tolerance,
              "reintegration":not args.skip_reintegration, "models":{}}
    try:
        metadata = json.loads((source/"metadata/phase3D_visual_v2.json").read_text())
        if not args.skip_reintegration:
            from phase3d_revised import integrate_orbit
        for model in ("F1","F2"):
            archive = load_archive(source/"data"/f"{model}_phase3D_orbits_visual_v2.csv.gz", model)
            cases = metadata["models"][model]["orbits"]
            if len(cases) != 5:
                raise ValueError(f"{model}: expected five original trajectories in metadata")
            params = metadata["models"][model]["parameters"]
            by_case = {}
            for case_info in cases:
                name = case_info["case"]
                data = archive["orbits"][name]
                phi, geo, rad = fractions(model,data,params)
                errors = {"Omega_phi":float(np.max(np.abs(phi-data["Omega_phi"]))),
                          "Omega_r":float(np.max(np.abs(rad-data["Omega_r"])))}
                if max(errors.values()) > 1e-6:
                    raise ValueError(f"{name}: inconsistent Friedmann fractions {errors}")
                metadata_exit_diff = abs(float(data["N"][-1])-float(case_info["N_exit"]))
                if metadata_exit_diff > 5e-4:
                    raise ValueError(f"{name}: inconsistent metadata exit time")
                # Four perturbed orbits per tower are intentionally NON-dormant.
                if abs(float(case_info["xi"])) < 1e-14 and abs(float(case_info["zi"])) < 1e-14:
                    if abs(data["Omega_phi"][0]) > 1e-8 or abs(data["Omega_r"][0]-1) > 1e-8:
                        raise ValueError(f"{name}: dormant initial fractions changed")
                detail = {"rows":len(data["N"]), "exit_N":float(data["N"][-1]),
                          "metadata_exit_abs_diff":metadata_exit_diff,
                          "fraction_max_abs_errors":errors}
                if not args.skip_reintegration:
                    reproduced, _ = integrate_orbit(model, params,
                                                      float(case_info["xi"]),float(case_info["zi"]))
                    new = {k:np.asarray([row[k] for row in reproduced]) for k in REQUIRED}
                    N = np.linspace(0,min(data["N"][-1],new["N"][-1]),3501)
                    delta = {k:float(np.max(np.abs(np.interp(N,data["N"],data[k])-
                                                   np.interp(N,new["N"],new[k]))))
                             for k in ("x","z","U","Omega_phi","Omega_r")}
                    end_diff = abs(float(data["N"][-1])-float(new["N"][-1]))
                    if max(delta.values()) > args.tolerance or end_diff > .01:
                        raise ValueError(f"{name}: numerical mismatch {delta}; exit difference {end_diff}")
                    detail.update({"rerun_exit_N":float(new["N"][-1]),
                                   "rerun_exit_abs_diff":end_diff,
                                   "rerun_max_abs_errors":delta})
                by_case[name] = detail
            plot_one(model,archive["orbits"][f"{model}_orbit_1"],output/"figures")
            report["models"][model] = {"source_git_blob_sha1":archive["blob_sha1"],
                                        "source_sha256":archive["sha256"],
                                        "bytes":archive["bytes"], "cases":by_case}
        report["status"] = "PASS"
    except (OSError,ValueError,RuntimeError,KeyError) as error:
        report["error"] = str(error)
    report_path = output/"fig2_source_audit.json"
    report_path.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"status":report["status"],"report":str(report_path),
                      "error":report.get("error")},indent=2))
    return 0 if report["status"]=="PASS" else 1


if __name__=="__main__":
    raise SystemExit(main())
