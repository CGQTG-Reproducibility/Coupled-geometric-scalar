#!/usr/bin/env python3
"""Independent re-integration of archived F1/F2 phase-space reference initial conditions.

Uses the author's EXISTING phase3d_revised.py and exact homogeneous equations;
compares the new solver output to committed manuscript metadata. Does not
compare original per-sample trajectory CSV bytes (those remain to be imported).
"""
from __future__ import annotations
import argparse
import json
import math
import os
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
SCRIPT=ROOT/"manuscript_figures"/"scripts"
sys.path.insert(0,str(SCRIPT))
from phase3d_revised import integrate_orbit

META=ROOT/"manuscript_figures"/"metadata"/"phase3D_visual_v2.json"
REPORT=ROOT/"validation"/"output"/"numerical_reintegration.json"

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all",action="store_true",help="Reintegrate all ten original orbits, not just central F1/F2")
    parser.add_argument("--exit-atol",type=float,default=0.02)
    parser.add_argument("--event-atol",type=float,default=0.02)
    args=parser.parse_args()
    meta=json.loads(META.read_text(encoding="utf-8"))
    report={"scope":"background FLRW exact re-integration; not independent theoretical implementation",
            "source":"phase3d_revised.py from original research repository",
            "reference":"phase3D_visual_v2.json",
            "all_orbits":args.all,"exit_atol":args.exit_atol,"event_atol":args.event_atol,
            "models":{},"status":"RUNNING"}
    fail=[]
    for model in ("F1","F2"):
        base=meta["models"][model]["parameters"]
        orbits=meta["models"][model]["orbits"] if args.all else meta["models"][model]["orbits"][:1]
        cases=[]
        for expected in orbits:
            tic=time.monotonic()
            case=expected["case"]
            try:
                output,actual=integrate_orbit(model,base,expected["xi"],expected["zi"])
                exit_delta=abs(actual["N_exit"]-expected["N_exit"])
                events_delta=[abs(a-b) for a,b in zip(actual["events"],expected["events"])]
                ok=(len(actual["events"])==len(expected["events"])
                    and exit_delta<=args.exit_atol
                    and all(v<=args.event_atol for v in events_delta)
                    and actual["strict_sr"]>=60
                    and all(math.isfinite(float(row[k])) for row in output for k in ("N","x","z","U","epsilon1","Omega_phi","Omega_r")))
                details={"case":case,"N_exit_actual":actual["N_exit"],
                         "N_exit_expected":expected["N_exit"],"N_exit_abs_error":exit_delta,
                         "event_abs_errors":events_delta,"strict_sr_actual":actual["strict_sr"],
                         "sample_count":len(output),"pass":bool(ok),
                         "elapsed_seconds":round(time.monotonic()-tic,2)}
                if not ok:fail.append(case)
                print(f"{model}: {case}: N_exit={actual['N_exit']:.10f}, abs_error={exit_delta:.4g}, PASS={ok}",flush=True)
            except Exception as exc:
                details={"case":case,"pass":False,"error":str(exc)}
                fail.append(case)
                print(f"{model}: {case}: ERROR: {exc}",flush=True)
            cases.append(details)
        report["models"][model]=cases
    report["failed_cases"]=fail
    report["status"]="PASS" if not fail else "FAIL"
    REPORT.parent.mkdir(parents=True,exist_ok=True)
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("REPORT:",REPORT,report["status"])
    return 0 if not fail else 1

if __name__=="__main__":
    raise SystemExit(main())
