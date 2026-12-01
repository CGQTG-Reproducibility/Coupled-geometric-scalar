#!/usr/bin/env python3
"""Read-only archival audit and optional reproducible 32-pair LHS *new integration*.

The 5,181 historical records are checked, NEVER silently claimed to be replayed.
Matched local 6D LHS is a different manuscript experiment (32 paired inputs).
Writes JSON/CSV ONLY to --out, never modifies scientific sources.
"""
import argparse, csv, hashlib, io, json, math, sys, zipfile
from pathlib import Path
from collections import Counter

EXPECTED_ZIP_SHA256="8c1bba7dba7c560607e17615e5eb779e42ef5029bf83be463dc7d7346f682591"
EXPECTED={"first_round":(1169,315),"alpha_sweep":(4012,1177)}

def archive_audit(path):
    data=path.read_bytes()
    digest=hashlib.sha256(data).hexdigest()
    if digest!=EXPECTED_ZIP_SHA256: raise AssertionError("Unexpected historical ZIP SHA256")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        if z.testzip() is not None: raise AssertionError("ZIP CRC invalid")
        names=z.namelist()
        if len(names)!=57 or len(names)!=len(set(names)): raise AssertionError("Archive entry count invalid")
        def rows(name): return list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8-sig"))))
        groups={
          "first_round":["historical/first_round/"+s for s in ("F1_search.csv","F2_search.csv","F1_extended.csv","F2_extended.csv")],
          "alpha_sweep":sorted(n for n in names if n.startswith("historical/alpha_sweep/F") and "_alpha_" in n and n.endswith("_search.csv"))
        }
        if len(groups["alpha_sweep"])!=20: raise AssertionError("Expected 20 sensitivity CSV records")
        out={"zip_sha256":digest,"archive_entries":len(names),"campaigns":{}}
        for name,files in groups.items():
            individual=[{"file":f,"rows":len(rows(f)),"statuses":dict(Counter(r.get("status","") for r in rows(f)))} for f in files]
            total=sum(x["rows"] for x in individual)
            completed=sum(x["statuses"].get("COMPLETE_60",0) for x in individual)
            if (total,completed)!=EXPECTED[name]: raise AssertionError(f"{name}: {(total,completed)} != {EXPECTED[name]}")
            out["campaigns"][name]={"records":total,"complete_60":completed,"files":individual}
        winners=rows("historical/alpha_sweep/alpha_conditional_best_validated.csv")
        if len(winners)!=20:raise AssertionError("Expected 20 retained alpha candidates")
        for w in winners:
            expected=3*float(w["Xi"])*(1+float(w["Bi"]))
            if not math.isclose(expected,float(w["E"]),rel_tol=1e-8,abs_tol=1e-7):
                raise AssertionError("Retained energy identity failed")
        out["validated_winners"]=20
        out["historical_solver_reexecutions"]=0
        out["interpretation"]="Archive provenance and numerical identities verified; historic randomized integration sequence NOT replayed"
        return out


def manuscript_survey_audit(root):
    """Check all four ORIGINAL per-trial tables underlying 114/244 and 105/239."""
    choices=[
      [("validation/surveys/F1_exploratory_212.csv"),("GI_SF_search_cascade/Model_F1/Sol4/tables/GI_SF_S04_clasificacion_individual_todas_muestras.csv"),212,82,"F1"],
      [("validation/surveys/F1_local_32.csv"),("GI_SF_search_cascade/Model_F1/Sol4/tables/GI_SF_S04_robustez_local_conjunta_32.csv"),32,32,"F1"],
      [("validation/surveys/F2_exploratory_143.csv"),("GI_SF_search_cascade/Model_F2/04_Viable_Region/results/sampled_parameters.csv"),143,39,"F2"],
      [("validation/surveys/F2_near_96.csv"),("GI_SF_search_cascade/Model_F2/04_Viable_Region/results/near96.csv"),96,66,"F2"]
    ]
    expected_shas=["0f4e8e99eef8838e49a5d6bc6895f9c88710bce8",
                   "a58b84c7541e115b8c9a0f853e76031761373ce0",
                   "b0640476fa5a5ed6031a678405ab4c64ebe629cb",
                   "57b47986bbb87aa684a1e9c2eea845b7fda0dc49"]
    reports=[]
    for i,(public,private,n_expected,complete_expected,model) in enumerate(choices):
        path=next((root/p for p in (public,private) if (root/p).is_file()),None)
        if path is None:
            raise FileNotFoundError("Missing original manuscript survey: "+public+" OR "+private)
        data=path.read_bytes()
        blob=b"blob "+str(len(data)).encode()+b"\0"+data
        sha=hashlib.sha1(blob).hexdigest()
        if sha!=expected_shas[i]:raise AssertionError(f"Original blob identity mismatch: {path}")
        with path.open(newline="",encoding="utf-8-sig") as fp: rows=list(csv.DictReader(fp))
        count=len(rows)
        if model=="F1":
            comp=sum(str(x["complete_cascade_60"]).strip().lower()=="true" for x in rows)
        else:
            comp=sum(x["classification"]=="COMPLETE_60" for x in rows)
        if (count,comp)!=(n_expected,complete_expected):
            raise AssertionError(f"Manuscript campaign mismatch {path}: {(count,comp)} != {(n_expected,complete_expected)}")
        reports.append({"source":str(path.relative_to(root)),"sha1_git_blob":sha,"trials":count,"complete":comp,"model":model})
    totals={m:{"trials":sum(x["trials"] for x in reports if x["model"]==m),
               "complete":sum(x["complete"] for x in reports if x["model"]==m)}
            for m in ("F1","F2")}
    if totals!={"F1":{"trials":244,"complete":114},"F2":{"trials":239,"complete":105}}:
        raise AssertionError("Published Table IV independent campaign counts inconsistent")
    return {"tables":reports,"totals":totals,
            "note":"F1 212+32 and F2 143+96 independent survey summaries; separate from 32 PAIRED six-dimensional LHS samples"}

def find_sources(base):
    options=[base/"comparison"/"compare_F1_F2_background.py",
             base/"GI_SF_search_cascade"/"Model_F2"/"05_Final_F1_F2_Comparison"/"code"/"compare_F1_F2_background.py"]
    existing=[p for p in options if p.exists()]
    if not existing: raise FileNotFoundError("Cannot locate existing F1/F2 comparison solver")
    return existing[0]

def replay_32(root,out):
    import numpy as np
    from scipy.stats import qmc
    source=find_sources(root)
    sys.path.insert(0,str(source.parent))
    from compare_F1_F2_background import F2,Param,run_case,evaluate
    B0=evaluate(F2.y0(),F2)["B"]
    records=[]
    for j,radius in enumerate((0.01,0.03)):
        samples=2*qmc.LatinHypercube(d=6,seed=20261117+j).random(16)-1
        for i,v in enumerate(samples):
            Xi=F2.Xi*math.exp(radius*v[0]);Bi=B0*math.exp(radius*v[1])
            f0=F2.f0*math.exp(radius*v[2]);alpha=F2.alpha*math.exp(radius*v[3])
            nu=F2.nu*math.exp(radius*v[4]);zi=0.2*radius*v[5]
            row={"id":f"R{radius:g}_{i:02d}","radius":radius,"Xi":Xi,"Bi":Bi,"f0":f0,"alpha":alpha,"nu":nu,"zi":zi,"xi":0.0}
            rho=[]
            for model in ("F1","F2"):
                gamma=Bi/(Xi**2*math.exp(Xi) if model=="F1" else Xi**3*math.exp(Xi*Xi))
                p=Param(gamma=gamma,f0=f0,nu=nu,alpha=alpha,Xi=Xi,xi=0,zi=zi,tower=model,source=row["id"]+"_"+model)
                rho.append(evaluate(p.y0(),p)["rho_constraint"])
                rec,_=run_case(p,125 if model=="F1" else 170,rtol=1e-10,atol=1e-12,budget=20000)
                row[model+"_status"]=rec.get("status")
                row[model+"_N_exit"]=rec.get("N_exit")
                row[model+"_strict_SR"]=rec.get("longest_SR")
                row[model+"_constraint_residual"]=rec.get("max_constraint_abs")
                print(row["id"],model,row[model+"_status"],flush=True)
            row["radiation_relative_mismatch"]=rho[0]/rho[1]-1
            records.append(row)
    summary={"pairs":len(records),"seeds":[20261117,20261118],"radii":[.01,.03],
             "complete_60":{m:sum(r[m+"_status"]=="COMPLETE_60" for r in records) for m in ("F1","F2")},
             "max_abs_initial_radiation_mismatch":max(abs(r["radiation_relative_mismatch"]) for r in records),
             "source_solver":str(source.relative_to(root))}
    out.mkdir(parents=True,exist_ok=True)
    with (out/"matched_32_pairs_recomputed.csv").open("w",newline="") as fp:
        wr=csv.DictWriter(fp,fieldnames=list(records[0]));wr.writeheader();wr.writerows(records)
    (out/"matched_32_pairs_report.json").write_text(json.dumps(summary,indent=2)+"\n")
    if summary["pairs"]!=32 or summary["complete_60"]!={"F1":0,"F2":32} or summary["max_abs_initial_radiation_mismatch"]>1e-10:
        raise AssertionError("Matched 32-pair classification differs from archived manuscript results; inspect report")
    return summary

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    ap.add_argument("--archive",type=Path,help="Exact public historical_source_public.zip (optional in personal repository)")
    ap.add_argument("--replay-matched-32",action="store_true",help="Reintegrate 32x2 deterministic matched LHS cases, not the 5181 historical adaptive cases")
    ap.add_argument("--out",type=Path,default=Path("validation/output/extended_historical_audit"))
    a=ap.parse_args();root=a.root.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    arc=a.archive if a.archive else root/"historical_source_public.zip"
    report={"schema":"historical-audit-v2","root_kind":"public" if (root/"historical_source_public.zip").exists() else "personal",
            "limits":["5,181 archived historical integrations are not reexecuted by this tool",
                      "32 matched pairs are a DIFFERENT campaign from the 5,181 records",
                      "No global success probability or connected viable volume follows from the samples"]}
    if arc.is_file():report["historical_archive"]=archive_audit(arc)
    else:report["historical_archive"]="NOT_AVAILABLE: pass --archive /path/to/historical_source_public.zip"
    report["manuscript_independent_surveys"]=manuscript_survey_audit(root)
    if a.replay_matched_32:report["matched_32_new_integrations"]=replay_32(root,out)
    (out/"audit_summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
