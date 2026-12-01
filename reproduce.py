#!/usr/bin/env python3
"""Check historical numerical archive data in the reviewed public ZIP. Does not replay solvers."""
import argparse,csv,hashlib,io,math,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
ZIP=ROOT/"historical_source_public.zip"
EXPECTED="8c1bba7dba7c560607e17615e5eb779e42ef5029bf83be463dc7d7346f682591"
def check():
    if not ZIP.is_file(): raise FileNotFoundError("Upload historical_source_public.zip to PR #1 branch")
    data=ZIP.read_bytes()
    if hashlib.sha256(data).hexdigest()!=EXPECTED: raise ValueError("ZIP differs from privacy-reviewed release (SHA256)")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        if z.testzip() is not None: raise ValueError("ZIP CRC failed")
        names=z.namelist()
        if len(names)!=57 or len(set(names))!=57: raise ValueError("Wrong number of historical source members")
        def rows(path): return list(csv.DictReader(io.StringIO(z.read(path).decode("utf-8-sig"))))
        alpha=sorted(n for n in names if n.startswith("historical/alpha_sweep/F") and "_alpha_" in n and n.endswith("_search.csv"))
        if len(alpha)!=20: raise ValueError(f"Expected 20 alpha CSVs: found {len(alpha)}")
        for label,files,total,completed in [
            ("first_round",["historical/first_round/"+n for n in ("F1_search.csv","F2_search.csv","F1_extended.csv","F2_extended.csv")],1169,315),
            ("alpha_sweep",alpha,4012,1177)]:
            rr=[r for name in files for r in rows(name)]
            cc=sum(r.get("status")=="COMPLETE_60" for r in rr)
            if (len(rr),cc)!=(total,completed): raise AssertionError(f"{label}: {(len(rr),cc)} != {(total,completed)}")
            print(f"PASS {label}: {total} rows, {completed} COMPLETE_60")
        winners=rows("historical/alpha_sweep/alpha_conditional_best_validated.csv")
        if len(winners)!=20: raise AssertionError("Expected 20 saved winners")
        for w in winners:
            E=3.0*float(w["Xi"])*(1.0+float(w["Bi"]))
            if not math.isclose(E,float(w["E"]),rel_tol=1e-8,abs_tol=1e-7): raise AssertionError("Saved energy mismatch")
    print("PASS ZIP checksum, CRC, 57 members and 20 candidate energy identities")
    print("PASS_ARCHIVED_PROVENANCE_COUNTS; no numerical integrator replay performed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true",required=True)
    p.parse_args()
    check()
