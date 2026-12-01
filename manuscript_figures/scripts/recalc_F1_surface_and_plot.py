#!/usr/bin/env python3
from __future__ import annotations
import csv, gzip, math
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
from skimage.measure import marching_cubes
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patheffects
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

ROOT=Path(__file__).resolve().parents[1]
F1=dict(gamma=0.1, f0=0.2658415, nu=0.0974924, alpha=1.6158544, Xi=9.9334485)
COLORS=['#1E3552','#E07B23','#168C70','#7B57B5','#BD3979']
STYLES=['solid',(0,(5,2)),(0,(4,1,1,1)),(0,(1.2,1.2)),(0,(7,2,2,2))]
FIGSIZE=(7.4,6.8)


def read_csv(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt',encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields=None, gz=False):
    path=Path(path)
    opener=gzip.open if gz or str(path).endswith('.gz') else open
    if rows and fields is None:
        fields=list(rows[0].keys())
    with opener(path,'wt',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def load_orbits_and_points():
    records=read_csv(ROOT/'data'/'F1_phase3D_orbits_visual_v2.csv.gz')
    cases=list(dict.fromkeys(r['case'] for r in records))
    orbits=[]
    for i,name in enumerate(cases):
        rr=[r for r in records if r['case']==name]
        arr={k:np.array([float(r[k]) for r in rr],dtype=float) for k in ['N','x','z','U','q']}
        orbits.append(dict(id=name,color=COLORS[i],style=STYLES[i],**arr))
    points=[dict(point=r['point'],x=float(r['x']),z=float(r['z']),U=float(r['U'])) for r in read_csv(ROOT/'tables'/'F1_phase3D_critical_points_visual_v2.csv')]
    return orbits, points


def bulk_quantities_F1(x,z,U,p=F1):
    X=U/(1-U)
    beta=np.sqrt(6*p['alpha'])
    B=p['gamma']*X**2*np.exp(X)
    w=p['gamma']*X*((X+2)*np.exp(X)-2)
    BX=B*(3+X)
    wX=p['gamma']*((X*X+4*X+2)*np.exp(X)-2)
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
    eps=num/D
    return G, eps, R/(1+B), D, CH


def connected_components_faces(faces: np.ndarray):
    edge2faces=defaultdict(list)
    for i,(a,b,c) in enumerate(faces):
        for e in (tuple(sorted((int(a),int(b)))),tuple(sorted((int(b),int(c)))),tuple(sorted((int(c),int(a))))):
            edge2faces[e].append(i)
    neigh=[set() for _ in range(len(faces))]
    for fs in edge2faces.values():
        if len(fs)>=2:
            for i in fs:
                neigh[i].update(j for j in fs if j!=i)
    comp=[]; seen=set()
    for i in range(len(faces)):
        if i in seen: continue
        stack=[i]; seen.add(i); cur=[]
        while stack:
            j=stack.pop(); cur.append(j)
            for k in neigh[j]:
                if k not in seen:
                    seen.add(k); stack.append(k)
        comp.append(np.array(cur,dtype=int))
    comp.sort(key=len, reverse=True)
    return comp


def recalc_surface():
    xa=np.linspace(-0.985,0.985,132)
    za=np.linspace(-0.997,0.997,160)
    smin=np.sqrt(5e-4)
    smax=np.sqrt(0.945)
    sa=np.linspace(smin,smax,220)
    x,z,s=np.meshgrid(xa,za,sa,indexing='ij',sparse=True)
    U=s*s
    with np.errstate(all='ignore'):
        G, eps, omr, D, CH=bulk_quantities_F1(x,z,U)
    vol=np.asarray(G,dtype=np.float32)
    invalid=~np.isfinite(vol)
    vol[invalid]=1e6
    verts, faces, _, _=marching_cubes(vol, level=0.0,
                                      spacing=(xa[1]-xa[0],za[1]-za[0],sa[1]-sa[0]),
                                      allow_degenerate=False, step_size=1)
    verts+=np.array([xa[0],za[0],sa[0]])
    # map s->U
    vertsU=verts.copy()
    vertsU[:,2]=verts[:,2]**2
    with np.errstate(all='ignore'):
        Gv, epsv, omrv, Dv, CHv=bulk_quantities_F1(vertsU[:,0],vertsU[:,1],vertsU[:,2])
    valid=np.isfinite(Gv)&np.isfinite(epsv)&np.isfinite(omrv)&np.isfinite(Dv)&np.isfinite(CHv)
    valid &= (omrv>=-1e-7)&(Dv>1e-7)&(CHv>1e-7)&(np.abs(epsv-1)<0.08)
    faces=faces[np.all(valid[faces],axis=1)]
    # remove tiny disconnected fragments
    comps=connected_components_faces(faces)
    keep=[c for c in comps if len(c)>=120]
    if keep:
        idx=np.concatenate(keep)
        faces=faces[np.sort(idx)]
    # stats
    comps2=connected_components_faces(faces)
    stats=[]
    for ic,c in enumerate(comps2,1):
        fs=faces[c]
        vids=np.unique(fs.ravel())
        vv=vertsU[vids]
        stats.append(dict(component=ic, n_faces=len(c), n_vertices=len(vids),
                          xmin=float(vv[:,0].min()), xmax=float(vv[:,0].max()),
                          zmin=float(vv[:,1].min()), zmax=float(vv[:,1].max()),
                          Umin=float(vv[:,2].min()), Umax=float(vv[:,2].max())))
    return vertsU, faces, stats


def boundary_segments(vertices,triangles):
    counts=Counter()
    for a,b,c in triangles:
        for e in ((a,b),(b,c),(c,a)):
            counts[tuple(sorted((int(e[0]),int(e[1]))))]+=1
    edges=[e for e,n in counts.items() if n==1]
    return np.array([[vertices[a],vertices[b]] for a,b in edges],float) if edges else np.empty((0,2,3))


def draw(orbits,vertices,triangles,points,outpath):
    fig=plt.figure(figsize=FIGSIZE,facecolor='white')
    ax_small=fig.add_axes([.085,.35,.24,.31])
    ax=fig.add_axes([.30,.07,.65,.86],projection='3d',computed_zorder=False)

    for i,o in enumerate(orbits):
        keep=o['N']<=.30
        ax_small.plot(o['x'][keep],o['z'][keep],color=o['color'],ls=o['style'],lw=2.1,alpha=.98)
        ax_small.scatter([o['x'][0]],[o['z'][0]],s=45,color=o['color'],edgecolor='white',lw=.6,zorder=10)
        ax_small.annotate(str(i+1),xy=(o['x'][0],o['z'][0]),xytext=(3,4),textcoords='offset points',
                          fontsize=9,color=o['color'],fontweight='bold')
    ax_small.set_xlabel(r'$x$',fontsize=10,labelpad=2)
    ax_small.set_ylabel(r'$z$',fontsize=10,labelpad=2)
    ax_small.set_box_aspect(1)
    ax_small.grid(True,alpha=.18)
    ax_small.tick_params(labelsize=8)
    ax_small.spines[['top','right']].set_visible(False)
    ax_small.set_xlim(-.055,.48); ax_small.set_ylim(-.03,.085)
    ax_small.set_xticks([0,.2,.4]); ax_small.set_yticks([-.02,0,.04,.08])

    ax.set_box_aspect((1.0,1.0,1.0))
    ax.view_init(elev=23, azim=-57)
    ax.set_xlim(-1,1); ax.set_ylim(-1,1); ax.set_zlim(0,1.02)
    ax.set_xticks([-1,-.5,0,.5,1]); ax.set_yticks([-1,-.5,0,.5,1]); ax.set_zticks([0,.25,.5,.75,1])
    ax.set_xlabel(r'$x$',labelpad=8,fontsize=12)
    ax.set_ylabel(r'$z$',labelpad=9,fontsize=12)
    ax.set_zlabel(r'$U$',labelpad=2,fontsize=11)
    ax.tick_params(labelsize=9,pad=1)
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.pane.set_facecolor((1,1,1,1)); axis.pane.set_edgecolor((.75,.80,.82,1))
    ax.grid(True,alpha=.17)

    patch=Poly3DCollection(vertices[triangles], facecolor='#4FC3D7', edgecolors='none', linewidths=0, alpha=.34, zorder=1)
    ax.add_collection3d(patch)
    edges=boundary_segments(vertices,triangles)
    if len(edges):
        ax.add_collection3d(Line3DCollection(edges,colors='#0B768D',linewidths=0.9,alpha=.78,zorder=2))
    eligible=vertices[(vertices[:,2]>.30)&(vertices[:,2]<.70)&(vertices[:,1]>.00)&(vertices[:,1]<.60)]
    if len(eligible):
        pt=eligible[len(eligible)//2]
        label=ax.text(*pt,r'$q=0$',fontsize=11,color='#005C70',fontweight='bold',zorder=9)
        label.set_path_effects([patheffects.withStroke(linewidth=2.8,foreground='white')])

    for i,o in enumerate(orbits):
        ax.plot(o['x'],o['z'],o['U'],color=o['color'],ls=o['style'],lw=2.35,alpha=.99,zorder=10+i,solid_capstyle='round')
        ax.scatter([o['x'][0]],[o['z'][0]],[o['U'][0]],s=35,c=[o['color']],marker='o',edgecolor='white',lw=.5,depthshade=False,zorder=20)
        ax.scatter([o['x'][-1]],[o['z'][-1]],[o['U'][-1]],s=62,c=[o['color']],marker='X',edgecolor='white',lw=.8,depthshade=False,zorder=21)

    zline=np.linspace(-1.0,1.0,121)
    ax.plot(np.zeros_like(zline),zline,np.ones_like(zline),'--',lw=1.6,color='#BF2F3C',alpha=.9,zorder=23)
    for p in points:
        if p['point'].startswith('P_SF'):
            ax.scatter([p['x']],[p['z']],[p['U']],s=92,c=['#D32B32'],marker='o',edgecolor='white',lw=.85,depthshade=False,zorder=25)
    ax.text(.07,-.95,.035,r'$P_{\mathrm{SF}}^{-}$',fontsize=10,color='#9C172A')
    ax.text(.07,.93,.050,r'$P_{\mathrm{SF}}^{+}$',fontsize=10,color='#9C172A')
    ax.text(.04,.74,1.017,r'$P_G(z)$',fontsize=10,color='#9C172A')

    fig.savefig(outpath.with_suffix('.png'),dpi=300,facecolor='white')
    fig.savefig(outpath.with_suffix('.pdf'),facecolor='white')
    plt.close(fig)


def main():
    orbits,points=load_orbits_and_points()
    vertices,faces,stats=recalc_surface()
    data_dir=ROOT/'data'; data_dir.mkdir(exist_ok=True)
    write_csv(data_dir/'F1_phase3D_surface_vertices_recalc.csv.gz', [dict(id=i,x=float(v[0]),z=float(v[1]),U=float(v[2])) for i,v in enumerate(vertices)], gz=True)
    write_csv(data_dir/'F1_phase3D_surface_faces_recalc.csv.gz', [dict(id=i,vertex_a=int(f[0]),vertex_b=int(f[1]),vertex_c=int(f[2])) for i,f in enumerate(faces)], gz=True)
    write_csv(ROOT/'tables'/'F1_phase3D_surface_components_recalc.csv', stats)
    outbase=ROOT/'figures'/'F1_phase3D_paper_square_recalc'
    draw(orbits,vertices,faces,points,outbase)
    print('Recalculated surface: ', len(vertices), 'vertices', len(faces), 'faces')
    print('Components:')
    for s in stats:
        print(s)
    print('Saved', outbase.with_suffix('.png'))

if __name__=='__main__':
    main()
