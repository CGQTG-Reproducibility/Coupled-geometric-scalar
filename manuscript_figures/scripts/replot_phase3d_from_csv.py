#!/usr/bin/env python3
"""Replot both 3D figures using archived CSVs (no integration or mesh remeshing).

Usage: python scripts/replot_phase3d_from_csv.py
Edit plot_panel() and plot_single() in phase3d_revised.py to change camera
angle, markers and font sizes, then run this lightweight script.
"""
import csv, gzip
from pathlib import Path
import numpy as np
from phase3d_revised import ROOT,F1,F2,plot_single

def read(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt',encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

def make(model,base):
    data=read(ROOT/'data'/f'{model}_phase3D_orbits_visual_v2.csv.gz')
    ids=list(dict.fromkeys(r['case'] for r in data))
    paths=[]
    for cid in ids:
        rows=[]
        for r in data:
            if r['case']==cid:
                rows.append({k:float(v) for k,v in r.items() if k!='case'})
        paths.append({'label':cid,'rows':rows})
    vv=read(ROOT/'data'/f'{model}_phase3D_surface_vertices_visual_v2.csv.gz')
    ff=read(ROOT/'data'/f'{model}_phase3D_surface_faces_visual_v2.csv.gz')
    vertices=np.array([[float(q[k]) for k in ('x','z','U')] for q in vv])
    faces=np.array([[int(q[k]) for k in ('vertex_a','vertex_b','vertex_c')] for q in ff],dtype=int)
    pts=[]
    for p in read(ROOT/'tables'/f'{model}_phase3D_critical_points_visual_v2.csv'):
        pts.append({'point':p['point'],'x':float(p['x']),'z':float(p['z']),'U':float(p['U'])})
    plot_single(model,base,paths,(vertices,faces),pts)

if __name__=='__main__':
    make('F1',F1)
    make('F2',F2)
    print('Updated both figures from stored CSVs: no reintegration needed')
