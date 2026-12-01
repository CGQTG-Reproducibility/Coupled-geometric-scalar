#!/usr/bin/env python3
"""Independent q=0 mesh audit: stored data, full recomputation, coarse-grid sensitivity.

Uses the ORIGINAL, UNCHANGED scientific surface solvers. Never writes back to
the data/, figures/, metadata/ or tables/ directories. Reports numerical mesh
agreement and domain quality, not bit-identical gzip/PNG files.
"""
import argparse,csv,gzip,importlib.util,json,sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

def source_dir(root):
    for p in (root/"manuscript_figures",root/"GI_SF_search_cascade"/"Graphic_F1_F_2"):
        if (p/"scripts"/"recalc_F1_surface_and_plot.py").exists():return p
    raise FileNotFoundError("Cannot locate original F1/F2 scientific surface programs")

def load_reference(base,model):
    def read(name):
        with gzip.open(base/"data"/name,"rt",newline="") as fp:return list(csv.DictReader(fp))
    v=np.asarray([[float(r[k]) for k in ("x","z","U")] for r in read(model+"_phase3D_surface_vertices_recalc.csv.gz")],float)
    f=np.asarray([[int(r[k]) for k in ("vertex_a","vertex_b","vertex_c")] for r in read(model+"_phase3D_surface_faces_recalc.csv.gz")],int)
    if not len(v) or not len(f) or f.min()<0 or f.max()>=len(v):raise ValueError("Malformed archived mesh indices")
    return v,f

def load_program(path,name):
    spec=importlib.util.spec_from_file_location(name,str(path))
    mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod)
    return mod

def used_vertices(v,f):
    return v[np.unique(f.reshape(-1))]

def sample(v,maximum=8000):
    return v[np.linspace(0,len(v)-1,min(len(v),maximum),dtype=int)]

def geometry(a,b):
    a=sample(a);b=sample(b)
    da=cKDTree(b).query(a,workers=1)[0]
    db=cKDTree(a).query(b,workers=1)[0]
    return {"a_to_b_p95":float(np.quantile(da,.95)),
            "b_to_a_p95":float(np.quantile(db,.95)),
            "symmetric_p95_max":float(max(np.quantile(da,.95),np.quantile(db,.95))),
            "symmetric_hausdorff_sample":float(max(da.max(),db.max()))}

def quality(v,f,model,f1,f2):
    vs=sample(used_vertices(v,f),5000)
    if model=="F1":
        G,eps,rad,D,CH=f1.bulk_quantities_F1(vs[:,0],vs[:,1],vs[:,2])
        q=eps-1
    else:
        G,q,rad,D,CH=f2.model_quantities("F2",vs[:,0],vs[:,1],vs[:,2])
    finite=np.isfinite(q)&np.isfinite(rad)&np.isfinite(D)&np.isfinite(CH)
    if not np.all(finite):raise AssertionError(f"{model}: non-finite physical values at referenced vertices")
    result={"vertices_total":int(len(v)),"faces":int(len(f)),
            "vertices_used":int(len(used_vertices(v,f))),
            "max_abs_q":float(np.max(np.abs(q))),
            "p95_abs_q":float(np.quantile(np.abs(q),.95)),
            "min_radiation_fraction":float(np.min(rad)),
            "min_D":float(np.min(D)),"min_CH":float(np.min(CH))}
    if result["p95_abs_q"]>0.08 or result["min_radiation_fraction"]<-1e-5 or result["min_D"]<=0 or result["min_CH"]<=0:
        raise AssertionError(f"Unacceptable stored mesh sampled physical quality for {model}: {result}")
    return result

def f1_coarse(f1,shape=(66,80,110)):
    from skimage.measure import marching_cubes
    xa=np.linspace(-.985,.985,shape[0]);za=np.linspace(-.997,.997,shape[1])
    sa=np.linspace(np.sqrt(5e-4),np.sqrt(.945),shape[2])
    x,z,s=np.meshgrid(xa,za,sa,indexing="ij",sparse=True)
    with np.errstate(all="ignore"):G,*_=f1.bulk_quantities_F1(x,z,s*s)
    vol=np.nan_to_num(np.asarray(G,dtype=np.float32),nan=1e6,posinf=1e6,neginf=1e6)
    v,f,_,_=marching_cubes(vol,level=0,spacing=(xa[1]-xa[0],za[1]-za[0],sa[1]-sa[0]),allow_degenerate=False,step_size=1)
    v+=np.array([xa[0],za[0],sa[0]]);v[:,2]**=2
    with np.errstate(all="ignore"):G,eps,rad,D,CH=f1.bulk_quantities_F1(v[:,0],v[:,1],v[:,2])
    good=np.isfinite(eps)&np.isfinite(rad)&np.isfinite(D)&np.isfinite(CH)
    good&=(rad>=-1e-7)&(D>1e-7)&(CH>1e-7)&(np.abs(eps-1)<.08)
    f=f[np.all(good[f],axis=1)]
    if not len(f):raise AssertionError("F1 coarse physical surface empty")
    return v,f

def audit(root,out,full=False,sensitivity=False):
    base=source_dir(root);sys.path.insert(0,str(base/"scripts"))
    f1=load_program(base/"scripts"/"recalc_F1_surface_and_plot.py","surface_f1_original")
    f2=load_program(base/"scripts"/"rebuild_F2_surface_and_q.py","surface_f2_original")
    result={"schema":"q0-recalculation-audit/v1","base":str(base),
            "coordinate_system":"(x,z,U), U=X/(1+X)",
            "algorithms":"unchanged source model functions + marching_cubes",
            "limits":"Mesh point-cloud comparison is resolution-dependent and does not prove global topology",
            "models":{}}
    for model in ("F1","F2"):
        archived_v,archived_f=load_reference(base,model)
        report={"stored_mesh_quality":quality(archived_v,archived_f,model,f1,f2)}
        if full:
            if model=="F1":new_v,new_f,_=f1.recalc_surface()
            else:new_v,new_f,_,_=f2.surface_mesh_F2()
            report["full_recalculated_mesh_quality"]=quality(new_v,new_f,model,f1,f2)
            report["full_vs_archived"]=geometry(used_vertices(new_v,new_f),used_vertices(archived_v,archived_f))
            report["full_grid"]=[132,160,220] if model=="F1" else [128,170,230]
        if sensitivity:
            if model=="F1":coarse_v,coarse_f=f1_coarse(f1)
            else:coarse_v,coarse_f,_,_=f2.surface_mesh_F2(nxyz=(64,85,115))
            report["coarse_mesh_quality"]=quality(coarse_v,coarse_f,model,f1,f2)
            report["coarse_vs_archived"]=geometry(used_vertices(coarse_v,coarse_f),used_vertices(archived_v,archived_f))
            report["coarse_grid"]=[66,80,110] if model=="F1" else [64,85,115]
        result["models"][model]=report
        print(model,json.dumps(report,indent=2),flush=True)
    out.mkdir(parents=True,exist_ok=True)
    (out/"q0_mesh_validation.json").write_text(json.dumps(result,indent=2)+"\n")
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument("--full",action="store_true",help="Recompute BOTH original full-resolution q=0 meshes; heavier computation")
    parser.add_argument("--sensitivity",action="store_true",help="Recalculate reduced-resolution physical meshes and report distances")
    parser.add_argument("--out",type=Path,default=Path("validation/output/extended_surface_audit"))
    args=parser.parse_args()
    audit(args.root.resolve(),args.out.resolve(),args.full,args.sensitivity)
if __name__=="__main__":main()
