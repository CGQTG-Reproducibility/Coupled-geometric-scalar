#!/usr/bin/env python3
"""Recalculate the physical F2 q=0 phase-space surface; render F2 3D and q1/q2(N).

Run from ANY directory: python scripts/rebuild_F2_surface_and_q.py
Or replot from existing mesh: python scripts/rebuild_F2_surface_and_q.py --plot-only

The orbit arrays are the five successful F1/F2 trajectories from PR #41.
The F1 surface was recalculated and is included unchanged from the preceding review.
F2 background model matches Model_F2/03_Numerical_Exploration/code/f2_model.py.
No new orbit integrations are performed; the five prevalidated orbits are used directly.
"""
from __future__ import annotations
import argparse, csv, gzip, hashlib, json
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from skimage.measure import marching_cubes
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patheffects
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

ROOT=Path(__file__).resolve().parents[1]
COLORS=['#1E3552','#E07B23','#168C70','#7B57B5','#BD3979']
STYLES=['solid',(0,(5,2)),(0,(4,1,1,1)),(0,(1.2,1.2)),(0,(7,2,2,2))]
F1=dict(gamma=0.1,f0=0.2658415,nu=0.0974924,alpha=1.6158544,Xi=9.9334485)
F2=dict(gamma=44.14338802881857,f0=0.40811810026457634,nu=0.009628080068262896,alpha=0.234656440444028,Xi=1.80821016343464)
FIGSIZE_3D=(7.4,6.8)
FIGSIZE_Q=(7.4,6.8)
CAMERA=(23,-57)
SURFACE_COLOR='#4FC3D7'
SURFACE_ALPHA=0.34
U_MIN=0.00015
U_MAX=0.800
MIN_PLOT_COMPONENT_FACES=100


def read_csv(path):
    path=Path(path)
    with (gzip.open(path,'rt',encoding='utf-8',newline='') if path.suffix=='.gz' else path.open('r',encoding='utf-8',newline='')) as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields=None):
    path=Path(path)
    rows=list(rows)
    fields=fields or list(rows[0])
    with (gzip.open(path,'wt',encoding='utf-8',newline='') if path.suffix=='.gz' else path.open('w',encoding='utf-8',newline='')) as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)


def orbits(model):
    data=read_csv(ROOT/'data'/f'{model}_phase3D_orbits_visual_v2.csv.gz')
    cases=list(dict.fromkeys(r['case'] for r in data))
    if len(cases)!=5: raise RuntimeError(f'Expected five {model} orbits, got {len(cases)}')
    out=[]
    for i,c in enumerate(cases):
        rr=[r for r in data if r['case']==c]
        out.append(dict(case=c,color=COLORS[i],style=STYLES[i],**{
          k:np.array([float(r[k]) for r in rr],dtype=float) for k in ['N','x','z','U','q','epsilon1']}))
    return out


def critical_points(model):
    data=read_csv(ROOT/'tables'/f'{model}_phase3D_critical_points_visual_v2.csv')
    return [dict(point=r['point'], x=float(r['x']),z=float(r['z']),U=float(r['U'])) for r in data]


def model_quantities(model, x,z,U):
    p=F2 if model=='F2' else F1
    with np.errstate(over='ignore',invalid='ignore',divide='ignore',under='ignore'):
        X=U/(1.-U)
        E=np.exp(X*X) if model=='F2' else np.exp(X)
        if model=='F2':
            B=p['gamma']*X**3*E
            w=p['gamma']*X*((1+X*X)*E-1.)
            BX=B*(4+2*X*X)
            wX=p['gamma']*((1+5*X*X+2*X**4)*E-1.)
        else:
            B=p['gamma']*X**2*E
            w=p['gamma']*X*((X+2)*E-2.)
            BX=B*(3+X)
            wX=p['gamma']*((X*X+4*X+2)*E-2.)
        beta=np.sqrt(6*p['alpha'])
        y=x/np.sqrt(1-x*x)
        f=p['f0']*z
        fp=p['f0']*(1-z*z)/beta
        fpp=-2*p['f0']*z*(1-z*z)/(beta*beta)
        V=p['nu']*z*z
        Vp=2*p['nu']*z*(1-z*z)/beta
        R=1+(1-f)*B+np.sqrt(6)*w*fp*y-y*y-V/(3*X)
        D=2*(1+(1-f)*BX)+2*np.sqrt(6)*y*fp*(w+BX)+3*w*w*fp*fp
        num=4*R+6*y*y+w*(6*y*y*fpp-4*np.sqrt(6)*y*fp-fp*Vp/X+3*fp*fp*(w-B))
        CH=3*np.sqrt(X)*(2*(1+(1-f)*BX)+np.sqrt(6)*y*fp*(w+2*X*wX))
        G=num-D
        q=num/D-1
        omr=R/(1+B)
    return G,q,omr,D,CH


def components(faces):
    """Edge-connected face components, exact for the stored triangular mesh."""
    parent=np.arange(len(faces),dtype=np.int32)
    sizes=np.ones(len(faces),dtype=np.int32)
    def root(i):
        i=int(i)
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=int(parent[i])
        return i
    def join(i,j):
        a,b=root(i),root(j)
        if a==b:return
        if sizes[a]<sizes[b]:a,b=b,a
        parent[b]=a;sizes[a]+=sizes[b]
    first={}
    for i,(a,b,c) in enumerate(faces):
        for u,v in ((a,b),(b,c),(c,a)):
            edge=(int(min(u,v)),int(max(u,v)))
            if edge in first:join(i,first[edge])
            else:first[edge]=i
    result=defaultdict(list)
    for i in range(len(faces)):result[root(i)].append(i)
    return [np.asarray(v,dtype=np.int32) for v in sorted(result.values(),key=len,reverse=True)]


def surface_mesh_F2(nxyz=(128,170,230)):
    nx,nz,ns=nxyz
    xs=np.linspace(-.985,.985,nx)
    # For the F2 cascade, transition states have z≈0.9984.
    # Cluster grid points near z=±1 via z=sin(pi*eta/2).
    eta=np.linspace(-0.9999,0.9999,nz)
    zs=np.sin(np.pi*eta/2)
    smin,smax=np.sqrt(U_MIN),np.sqrt(U_MAX)
    ss=np.linspace(smin,smax,ns)
    # Chunked exact evaluation: avoids creating many full 3D float64 copies.
    vol=np.empty((nx,nz,ns),dtype=np.float32)
    xx=xs[:,None,None];zz=zs[None,:,None]
    for i in range(0,ns,12):
        su=ss[None,None,i:i+12]
        G,*_=model_quantities('F2',xx,zz,su*su)
        plane=np.broadcast_to(G,(nx,nz,min(12,ns-i)))
        vol[:,:,i:i+len(ss[i:i+12])]=np.nan_to_num(plane,nan=1e20,posinf=1e20,neginf=-1e20).astype(np.float32)
    vs,fs,_,_=marching_cubes(vol,level=0,spacing=(xs[1]-xs[0],eta[1]-eta[0],ss[1]-ss[0]),step_size=1,allow_degenerate=False)
    vs+=np.array([xs[0],eta[0],ss[0]])
    # Transform two internal computational coordinates back to physical chart.
    vs[:,1]=np.sin(np.pi*vs[:,1]/2)
    vs[:,2]=vs[:,2]**2
    gv,qv,rad,d,ch=model_quantities('F2',vs[:,0],vs[:,1],vs[:,2])
    valid=np.isfinite(gv)&np.isfinite(qv)&np.isfinite(rad)&np.isfinite(d)&np.isfinite(ch)
    valid&=(rad>=-1e-7)&(d>1e-7)&(ch>1e-7)&(np.abs(qv)<.08)
    filtered=fs[np.all(valid[fs],axis=1)]
    raw_comp=components(filtered)
    stats=[]
    for ix,c in enumerate(raw_comp,1):
        ff=filtered[c]; ids=np.unique(ff.ravel());v=vs[ids]
        stats.append(dict(component=ix,faces=int(len(c)),vertices=int(len(ids)),plot=int(len(c)>=MIN_PLOT_COMPONENT_FACES),
            xmin=float(v[:,0].min()),xmax=float(v[:,0].max()),zmin=float(v[:,1].min()),zmax=float(v[:,1].max()),
            Umin=float(v[:,2].min()),Umax=float(v[:,2].max())))
    keep=[filtered[c] for c in raw_comp if len(c)>=MIN_PLOT_COMPONENT_FACES]
    visible=np.concatenate(keep,axis=0) if keep else np.empty((0,3),dtype=np.int32)
    return vs,visible,stats,dict(grid=nxyz,initial_faces=len(fs),physical_faces=len(filtered),visible_faces=len(visible),physical_components=len(raw_comp),visible_components=len(keep))


def boundary_edges(v,f):
    counts=Counter()
    for a,b,c in f:
        for e in ((a,b),(b,c),(c,a)):
            counts[tuple(sorted((int(e[0]),int(e[1]))))]+=1
    ed=[edge for edge,n in counts.items() if n==1]
    return np.array([[v[a],v[b]] for a,b in ed],float) if ed else np.empty((0,2,3))


def render_F2_3d(v,f):
    orb=orbits('F2'); pts=critical_points('F2')
    fig=plt.figure(figsize=FIGSIZE_3D,facecolor='white')
    small=fig.add_axes([.070,.35,.22,.31])
    ax=fig.add_axes([.30,.07,.65,.86],projection='3d',computed_zorder=False)
    for j,o in enumerate(orb):
        mask=o['N']<=.30
        small.plot(o['x'][mask],o['z'][mask],color=o['color'],ls=o['style'],lw=2.1)
        small.scatter([o['x'][0]],[o['z'][0]],s=45,color=o['color'],edgecolor='white',lw=.6,zorder=10)
        small.annotate(str(j+1),(o['x'][0],o['z'][0]),xytext=(3,4),textcoords='offset points',fontsize=9,color=o['color'],fontweight='bold')
    small.set_box_aspect(1)
    small.set_xlabel('$x$',fontsize=10,labelpad=2)
    small.set_ylabel('$z$',fontsize=10,labelpad=2)
    small.set_xlim(-.055,.35);small.set_ylim(-.12,.20)
    small.set_xticks([0,.1,.2,.3]);small.set_yticks([-.10,0,.10,.20])
    small.tick_params(labelsize=8);small.grid(True,alpha=.18)
    small.spines[['top','right']].set_visible(False)
    ax.set_box_aspect((1,1,1));ax.view_init(elev=CAMERA[0],azim=CAMERA[1])
    ax.set_xlim(-1,1);ax.set_ylim(-1,1);ax.set_zlim(0,1.02)
    ax.set_xticks([-1,-.5,0,.5,1]);ax.set_yticks([-1,-.5,0,.5,1]);ax.set_zticks([0,.25,.5,.75,1])
    ax.set_xlabel('$x$',labelpad=8,fontsize=12);ax.set_ylabel('$z$',labelpad=9,fontsize=12);ax.set_zlabel('$U$',labelpad=2,fontsize=11)
    ax.tick_params(labelsize=9,pad=1)
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.pane.set_facecolor((1,1,1,1));axis.pane.set_edgecolor((.75,.80,.82,1))
    ax.grid(True,alpha=.17)
    if len(f):
        poly=Poly3DCollection(v[f],facecolor=SURFACE_COLOR,edgecolors='none',linewidths=0,alpha=SURFACE_ALPHA,zorder=1)
        ax.add_collection3d(poly)
        edges=boundary_edges(v,f)
        if len(edges):ax.add_collection3d(Line3DCollection(edges,colors='#0B768D',linewidths=.9,alpha=.78,zorder=2))
        ptsurf=v[(v[:,2]>.15)&(v[:,2]<.65)&(v[:,1]>-.2)&(v[:,1]<.65)]
        if len(ptsurf):
            mid=ptsurf[len(ptsurf)//2]
            label=ax.text(*mid,r'$q=0$',fontsize=11,color='#005C70',fontweight='bold',zorder=9)
            label.set_path_effects([patheffects.withStroke(linewidth=2.8,foreground='white')])
    for o in orb:
        ax.plot(o['x'],o['z'],o['U'],color=o['color'],ls=o['style'],lw=2.35,alpha=.99,zorder=10)
        ax.scatter([o['x'][0]],[o['z'][0]],[o['U'][0]],s=35,c=[o['color']],edgecolor='white',lw=.5,depthshade=False,zorder=20)
        ax.scatter([o['x'][-1]],[o['z'][-1]],[o['U'][-1]],s=62,c=[o['color']],marker='X',edgecolor='white',lw=.8,depthshade=False,zorder=21)
    zline=np.linspace(-1,1,121)
    ax.plot(np.zeros_like(zline),zline,np.ones_like(zline),'--',lw=1.6,color='#BF2F3C',alpha=.9,zorder=23)
    for p in pts:
        if p['point'].startswith('P_SF'):
            ax.scatter([p['x']],[p['z']],[p['U']],s=92,c=['#D32B32'],edgecolor='white',lw=.85,depthshade=False,zorder=25)
    ax.text(.07,-.95,.035,r'$P_{\mathrm{SF}}^{-}$',fontsize=10,color='#9C172A')
    ax.text(.07,.93,.050,r'$P_{\mathrm{SF}}^{+}$',fontsize=10,color='#9C172A')
    ax.text(.04,.74,1.017,r'$P_G(z)$',fontsize=10,color='#9C172A')
    out=ROOT/'figures'/'F2_phase3D_paper_square_recalc'
    fig.savefig(out.with_suffix('.png'),dpi=300,facecolor='white')
    fig.savefig(out.with_suffix('.pdf'),facecolor='white')
    plt.close(fig)


def event_checks(model):
    orb=orbits(model)
    rows=read_csv(ROOT/'tables'/f'{model}_phase3D_selected_cases_visual_v2.csv')
    bycase={r['case']:r for r in rows}
    out=[]
    for o in orb:
        r=bycase[o['case']]
        interpolators={k:PchipInterpolator(o['N'],o[k]) for k in ['x','z','U','q']}
        for event_type,key in [('GI_end','GI_end'),('SF_restart','SF_restart'),('final_exit','final_exit')]:
            N=float(r[key]);x=float(interpolators['x'](N));z=float(interpolators['z'](N));U=float(interpolators['U'](N))
            G,q,re,den,ch=model_quantities(model,x,z,U)
            out.append(dict(model=model,case=o['case'],event=event_type,N=N,x=x,z=z,U=U,
              q_interpolated=float(interpolators['q'](N)),q_from_background=float(q),G=float(G),
              Omega_r=float(re),D=float(den),C_H=float(ch),regular=int(re>=-1e-6 and den>0 and ch>0)))
    return out


def render_q(model):
    orb=orbits(model); rows=read_csv(ROOT/'tables'/f'{model}_phase3D_selected_cases_visual_v2.csv')
    ref=rows[0]; GI=float(ref['GI_end']);SF=float(ref['SF_restart']);end=float(ref['final_exit'])
    fig=plt.figure(figsize=FIGSIZE_Q,facecolor='white')
    small=fig.add_axes([.085,.36,.235,.29])
    main=fig.add_axes([.40,.21,.55,.60])
    # same horizon and limits for direct comparison F1 and F2
    for i,o in enumerate(orb):
        main.plot(o['N'],o['q'],color=o['color'],ls=o['style'],lw=1.7,alpha=.97)
        small.plot(o['N'],o['q'],color=o['color'],ls=o['style'],lw=1.5,alpha=.97)
        main.plot([o['N'][-1]],[o['q'][-1]],marker='o',ms=5,color=o['color'],zorder=5)
    for ax in [small,main]:
        ax.axhline(0,color='#191919',lw=1.0,ls='--',alpha=.95)
        ax.grid(True,alpha=.19)
        ax.tick_params(labelsize=8)
        ax.spines[['top','right']].set_visible(False)
        ax.set_xlabel('$N$',fontsize=11)
        ax.set_ylabel(r'$q_{%d}(N)$' % (1 if model=='F1' else 2), fontsize=11)
    main.set_xlim(0,205);main.set_ylim(-1.08,1.02)
    small.set_xlim(0,7);small.set_ylim(-1.08,1.02)
    small.set_box_aspect(1)
    main.set_box_aspect(1)
    for xx,label in [(GI,'GI end'),(SF,'SF starts')]:
        small.axvline(xx,color='#55606b',lw=.7,ls=':',alpha=.7)
        small.annotate(label,xy=(xx,0),xytext=(4,8 if label=='GI end' else -17),textcoords='offset points',
                       fontsize=7,color='#45515c',rotation=80)
    main.annotate('Final exit\n(reference)',xy=(end,0),xytext=(end-43,.40),
                  arrowprops=dict(arrowstyle='->',lw=0.9,color='#263747'),fontsize=9,color='#263747')
    small.scatter([GI,SF],[0,0],s=34,c=['#1E3552','#1E3552'],zorder=10)
    figpath=ROOT/'figures'/f'q_{model}_N'
    fig.savefig(figpath.with_suffix('.png'),dpi=300,facecolor='white')
    fig.savefig(figpath.with_suffix('.pdf'),facecolor='white')
    plt.close(fig)


def render_q_joint():
    fig,axs=plt.subplots(1,2,figsize=(11.4,5.6),layout='constrained')
    for ax,model in zip(axs,['F1','F2']):
        for o in orbits(model):ax.plot(o['N'],o['q'],color=o['color'],ls=o['style'],lw=1.45,alpha=.95)
        ax.axhline(0,color='#222',ls='--',lw=1)
        ax.set_xlim(0,205);ax.set_ylim(-1.08,1.02)
        ax.set_xlabel(r'$N$',fontsize=11);ax.set_ylabel(fr'$q_{{{1 if model=="F1" else 2}}}(N)$',fontsize=12)
        ax.set_title(model,fontsize=12)
        ax.set_box_aspect(1);ax.grid(alpha=.2)
        ax.tick_params(labelsize=9)
    for ext in ['png','pdf']:
        fig.savefig(ROOT/'figures'/f'q_F1_F2_comparison.{ext}',dpi=300)
    plt.close(fig)


def save_mesh(v,f,stats,meta):
    write_csv(ROOT/'data'/'F2_phase3D_surface_vertices_recalc.csv.gz',
              (dict(id=i,x=float(vert[0]),z=float(vert[1]),U=float(vert[2])) for i,vert in enumerate(v)),
              ['id','x','z','U'])
    write_csv(ROOT/'data'/'F2_phase3D_surface_faces_recalc.csv.gz',
              (dict(id=i,vertex_a=int(face[0]),vertex_b=int(face[1]),vertex_c=int(face[2])) for i,face in enumerate(f)),
              ['id','vertex_a','vertex_b','vertex_c'])
    write_csv(ROOT/'tables'/'F2_phase3D_surface_components_recalc.csv',stats)
    (ROOT/'metadata'/'F2_surface_mesh_info.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')


def load_mesh():
    v=read_csv(ROOT/'data'/'F2_phase3D_surface_vertices_recalc.csv.gz')
    f=read_csv(ROOT/'data'/'F2_phase3D_surface_faces_recalc.csv.gz')
    return np.array([[float(row[k]) for k in ['x','z','U']] for row in v],float), np.array([[int(row[k]) for k in ['vertex_a','vertex_b','vertex_c']] for row in f],int)


def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--plot-only',action='store_true',help='Reuse calculated F2 mesh CSVs; no expensive reconstruction')
    args=pa.parse_args()
    if args.plot_only:
        v,f=load_mesh()
    else:
        v,f,stats,meta=surface_mesh_F2()
        save_mesh(v,f,stats,meta)
        print('F2 q=0 mesh',meta,flush=True)
        print('Components',stats[:8],flush=True)
    render_F2_3d(v,f)
    print('Saved F2 3D',flush=True)
    render_q('F1');render_q('F2');render_q_joint()
    checks=event_checks('F1')+event_checks('F2')
    write_csv(ROOT/'tables'/'q_transition_checks.csv',checks)
    print('q transition residuals: worst',max(abs(r['q_from_background']) for r in checks),'all physical?',all(r['regular'] for r in checks),flush=True)
    print('Complete',flush=True)

if __name__=='__main__': main()
