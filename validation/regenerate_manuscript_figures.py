#!/usr/bin/env python3
"""Regenerate manuscript *scientific curves* from actual F1/F2 FLRW integrations.

Original source equations and methods: manuscript_figures/scripts/phase3d_revised.py
Historical reference PNGs remain unmodified. Plots are newly rendered, not
promised to be pixel-identical historical artwork. No new parameter search.
"""
from pathlib import Path
import sys
import csv
import gzip
import json
import math
import hashlib
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
SCRIPT=ROOT/"manuscript_figures"/"scripts"
sys.path.insert(0,str(SCRIPT))
import phase3d_revised as phase
from phase3d_revised import integrate_orbit

OUT=ROOT/"validation"/"output"/"figures"
FIG=ROOT/"manuscript_figures"
M=json.loads((FIG/"metadata"/"phase3D_visual_v2.json").read_text())

def load_mesh(model):
    def rows(name):
        with gzip.open(FIG/"data"/name,"rt",encoding="utf-8",newline="") as fp:
            return list(csv.DictReader(fp))
    vert=rows(f"{model}_phase3D_surface_vertices_visual_v2.csv.gz")
    faces=rows(f"{model}_phase3D_surface_faces_visual_v2.csv.gz")
    v=np.asarray([[float(r[k]) for k in ("x","z","U")] for r in vert])
    f=np.asarray([[int(r[k]) for k in ("vertex_a","vertex_b","vertex_c")] for r in faces],dtype=int)
    with (FIG/"tables"/f"{model}_phase3D_critical_points_visual_v2.csv").open(newline="") as fp:
        pts=[dict(point=r["point"],x=float(r["x"]),z=float(r["z"]),U=float(r["U"])) for r in csv.DictReader(fp)]
    return (v,f),pts

def signed_geometry(model,row,p):
    x,z,U = (float(row[k]) for k in ("x","z","U"))
    X=U/(1-U)
    q=x/math.sqrt(1-x*x)
    f=p["f0"]*z
    fp=p["f0"]*(1-z*z)/math.sqrt(6*p["alpha"])
    if model=="F1":
        B=p["gamma"]*X**2*math.exp(X)
        w=p["gamma"]*X*((X+2)*math.exp(X)-2)
    else:
        B=p["gamma"]*X**3*math.exp(X*X)
        w=p["gamma"]*X*((1+X*X)*math.exp(X*X)-1)
    return (f*B-math.sqrt(6)*w*fp*q)/(1+B)

def plot_line(model,orbit):
    n=np.asarray([r["N"] for r in orbit])
    eps=np.asarray([r["epsilon1"] for r in orbit])
    eps2=np.asarray([r["epsilon2"] for r in orbit])
    op=np.asarray([r["Omega_phi"] for r in orbit])
    g=np.asarray([signed_geometry(model,r,M["models"][model]["parameters"]) for r in orbit])
    rad=1-op-g
    native_r=np.asarray([r["Omega_r"] for r in orbit])
    residual=float(np.max(np.abs(rad-native_r)))
    if residual>1e-8: raise ValueError(f"{model}: reconstruction of radiation fraction fails: {residual}")
    for title,curves,ylabel in [
        ("q_N",[("q",eps-1)],"q(N)"),
        ("epsilon_N",[("epsilon1",eps),("epsilon2",eps2)],"Hubble-flow diagnostics"),
        ("Omega_N",[("Omega_phi",op),("Omega_geo_signed",g),("Omega_r",rad)],"3F-normalized energy fractions"),
    ]:
        fig,ax=plt.subplots(figsize=(7,4.5))
        for label,y in curves:ax.plot(n,y,label=label,lw=1.5)
        ax.axhline(0,color="gray",lw=.7)
        ax.set_xlabel("N (e-folds)");ax.set_ylabel(ylabel);ax.grid(alpha=.18)
        ax.legend(loc="best",fontsize=8)
        fig.tight_layout()
        fig.savefig(OUT/f"{model}_{title}_regenerated.png",dpi=180)
        plt.close(fig)
    pivot=float(n[-1]-60)
    if pivot<=0:raise ValueError("Missing N_exit-60 window")
    ns60=float(np.interp(pivot,n,1-2*eps-eps2))
    r60=float(np.interp(pivot,n,16*eps))
    return {"N_exit":float(n[-1]),"ns60_background_proxy":ns60,"r60_background_proxy":r60,
            "radiation_fraction_reconstruction_abs_max":residual}

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    stats={}
    oldroot=phase.ROOT
    for model in ("F1","F2"):
        p=M["models"][model]["parameters"]
        paths=[]
        for o in M["models"][model]["orbits"]:
            rows,found=integrate_orbit(model,p,o["xi"],o["zi"])
            paths.append({"label":o["case"],"rows":rows})
        stats[model]=plot_line(model,paths[0]["rows"])
        mesh,pts=load_mesh(model)
        phase.ROOT=ROOT/"validation"/"output"
        phase.plot_single(model,p,paths,mesh,pts)
        phase.ROOT=oldroot
    proc=subprocess.run([sys.executable,str(SCRIPT/"refresh_conditional_nsr_2026.py")],
                        cwd=str(ROOT),capture_output=True,text=True,check=True)
    print("Conditional reference figure regeneration:")
    print(proc.stdout)
    for model in ("F1","F2"):
        name=f"{model}_conditional_ns_vs_r_Planck_BK_paper_square.png"
        candidate=FIG/"figures"/name
        if not candidate.is_file():raise RuntimeError("Missing "+name)
        (OUT/f"{model}_conditional_ns_vs_r_regenerated.png").write_bytes(candidate.read_bytes())
    for name in sorted(OUT.glob("*.png")):
        print("GENERATED:",name.name,name.stat().st_size,"bytes")
    (ROOT/"validation"/"output"/"figure_reproduction_summary.json").write_text(
        json.dumps({"method":"original homogeneous integrators; no optimizer rerun",
                    "note":"regenerated PNGs are scientific plots, not pixel-identical claims",
                    "models":stats},indent=2)+"\n")
    print("PASS regenerated q, epsilon, signed energy fractions, 3D visual meshes and conditional ns/r")
if __name__=="__main__":main()
