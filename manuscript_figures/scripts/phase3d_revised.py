#!/usr/bin/env python3
"""Reproduce final F1/F2 phase-space panels with five successful orbits each.

Same phase coordinates for both: x=phi_dot/sqrt(6H^2+phi_dot^2),
  z=tanh(phi/sqrt(6 alpha)), U=X/(1+X), X=(LH)^2.
F1 evolves exact compact autonomous equations from GI_SF_S02_source_system.py;
F2 evolves exact regularized compact autonomous equations of Model_F2 Stage 3.
No illustrative displacement of orbits is made. The small inset displays the
actual early-time (x,z) projection and marks different initial conditions.
"""
from __future__ import annotations
import csv, gzip, json, math, warnings, sys
from pathlib import Path
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from skimage.measure import marching_cubes
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from GI_SF_S02_source_system import Parameters, rhs as rhs_f1, terms as terms_f1

ROOT=Path(__file__).resolve().parents[1]
F1=dict(gamma=0.1, f0=0.2658415, nu=0.0974924, alpha=1.6158544, Xi=9.9334485)
F2=dict(gamma=44.14338802881857, f0=0.40811810026457634, nu=0.009628080068262896, alpha=0.234656440444028, Xi=1.80821016343464)
# Already confirmed successful in F1/Sol4, same parameters in all five orbits.
F1_INITIALS=[(0.0,0.0),(-0.015,0.0),(0.015,0.0),(0.0,-0.02),(0.0,0.02)]
# F2 candidate and nearby distinct initial conditions, validated below using >=60 SR criterion.
F2_INITIALS=[(0.0,0.0),(-0.012,0.08),(0.020,0.08),(-0.012,-0.08),(0.020,-0.08)]
COLORS=['#233b59','#d67517','#218776','#8650a9','#bb4675']
STYLES=['solid',(0,(6,2)),(0,(4,1,1,1)),(0,(1,1.4)),(0,(8,1.8,2,1.8))]

@dataclass(frozen=True)
class F2Parameters:
    gamma:float; f0:float; nu:float; alpha:float; Xi:float
    xi:float=0.0; zi:float=0.0
    def initial(self):
        return np.array([np.arctanh(self.xi),np.arctanh(self.zi),np.log(self.Xi)],dtype=float)


def evaluate_f2(Y,p,n=0.0):
    """Source: Model_F2 Stage3 f2_model.py: constraint formulation, regular chart."""
    s,y,h=map(float,Y)
    if not (np.isfinite(s) and np.isfinite(y) and np.isfinite(h) and -700<h<60 and abs(s)<300 and abs(y)<200):
        raise FloatingPointError('F2 outside regular chart')
    X=math.exp(h); E=math.exp(X*X)
    B=p.gamma*X**3*E
    w=p.gamma*X*((1+X*X)*E-1.)
    wX=p.gamma*((1+5*X*X+2*X**4)*E-1.)
    Rb=4.+2*X*X
    z=math.tanh(y); sech2=1/math.cosh(y)**2
    x=math.tanh(s); q=math.sinh(s); sq=1/math.cosh(s)
    beta=math.sqrt(6*p.alpha)
    f=p.f0*z; fp=p.f0*sech2/beta; fpp=-2*p.f0*z*sech2/beta**2
    V=p.nu*z*z; Vp=2*p.nu*z*sech2/beta
    rad=1+(1-f)*B+math.sqrt(6)*w*fp*q-q*q-V/(3*X)
    numer=4*rad+6*q*q+w*(6*q*q*fpp-4*math.sqrt(6)*q*fp-fp*Vp/X+3*fp*fp*(w-B))
    D=2*(1+(1-f)*B*Rb)+2*math.sqrt(6)*q*fp*(w+B*Rb)+3*w*w*fp*fp
    Q=-numer/D
    spr=-(3+Q)*x-(Vp/(math.sqrt(6)*X))*sq+math.sqrt(1.5)*fp*sq*(w*(1+Q)-B)
    ypr=q/math.sqrt(p.alpha);hpr=2*Q
    CH=3*math.sqrt(X)*(2*(1+(1-f)*B*Rb)+math.sqrt(6)*q*fp*(w+2*X*wX))
    # independently conserved radiation to disambiguate tiny constraint cancellation
    B0=p.gamma*p.Xi**3*math.exp(p.Xi**2)
    q0=p.xi/math.sqrt(1-p.xi*p.xi)
    fp0=p.f0*(1-p.zi*p.zi)/beta
    w0=p.gamma*p.Xi*((1+p.Xi*p.Xi)*math.exp(p.Xi*p.Xi)-1)
    rad0=1+(1-p.f0*p.zi)*B0+math.sqrt(6)*w0*fp0*q0-q0*q0-p.nu*p.zi*p.zi/(3*p.Xi)
    rho_cont=3*p.Xi*rad0*math.exp(-4*n) if n<185 else 0.0
    return dict(X=X,x=x,z=z,U=X/(1+X), eps1=-Q,Q=Q,D=D,CH=CH,rad=rad,
      Omphi=(q*q+V/(3*X))/(1+B),Omega_r=rho_cont/(3*X*(1+B)),
      K_over_V=3*X*q*q/V if V>0 else np.nan,rad_over_V=rho_cont/V if V>0 else np.nan,
      dg=(1-f)*B,dc=math.sqrt(6)*w*fp*q,
      rhs=np.array([spr,ypr,hpr],dtype=float))


def integrate_orbit(model,base,xi,zi,method='DOP853',Nmax=240.0):
    if model=='F1':
        p=Parameters(name='orbit', xi=xi,zi=zi, **base)
        y0=np.array([xi,zi,p.Xi],float)
        f=lambda n,y:rhs_f1(n,y,p)
        T=lambda n,y: terms_f1(y,p)
        max_step=.12
    else:
        p=F2Parameters(xi=xi,zi=zi,**base)
        y0=p.initial()
        f=lambda n,y:evaluate_f2(y,p,n)['rhs']
        T=lambda n,y:evaluate_f2(y,p,n)
        max_step=.10
    def exit_event(n,y):
        if n<12: return -1.0
        return T(n,y)['eps1']-1.0
    exit_event.direction=1;exit_event.terminal=True
    with warnings.catch_warnings(record=True) as caught:
        sol=solve_ivp(f,(0,Nmax),y0,method=method,rtol=3e-11,atol=4e-13,
                      max_step=max_step,events=exit_event,dense_output=True)
    if not sol.success or len(sol.t_events[0])!=1:
        raise RuntimeError(f'{model}, (xi,zi)={(xi,zi)} failed to reach exit: {sol.message}')
    Nend=float(sol.t_events[0][0])
    ns=np.unique(np.r_[np.linspace(0,Nend,3500),np.arange(0,min(7,Nend),.007),Nend])
    states=sol.sol(ns).T
    eps=[];o=[]
    for n,y in zip(ns,states):
        t=T(float(n),y)
        if model=='F1':
            X=float(t['X']); omphi=float(t['Omega_phi']); dv=float(t['D']);ch=float(t['C_H'])
            K=float(t['KoverV']);radV=float(t['rho_r_over_V']);dg=float(t['delta_g']);dc=float(t['delta_c'])
            eps1=float(t['eps1']);x=float(t['x']);z=float(t['z']);omr=float(t['Omega_r'])
        else:
            X=float(t['X']);omphi=float(t['Omphi']);dv=float(t['D']);ch=float(t['CH'])
            K=float(t['K_over_V']);radV=float(t['rad_over_V']);dg=float(t['dg']);dc=float(t['dc'])
            eps1=float(t['eps1']);x=float(t['x']);z=float(t['z']);omr=float(t['Omega_r'])
        eps.append(eps1)
        o.append(dict(N=float(n),x=x,z=z,U=float(X/(1+X)),epsilon1=eps1,q=eps1-1,Omega_phi=omphi,Omega_r=omr,
                      D=dv,C_H=ch,K_over_V=K,rad_over_V=radV,delta_g=dg,delta_c=dc))
    eps=np.array(eps)
    with np.errstate(all='ignore'):
        eps2=np.gradient(eps,ns,edge_order=2)/eps
    for j,val in enumerate(eps2):o[j]['epsilon2']=float(val)
    # Consistent sampled strict slow roll gates from Sol4; finite grid estimator, not proof of continuum.
    strict=(eps>0)&(eps<.05)&(np.abs(eps2)<.1)
    strict &= np.array([q['Omega_phi']>.9 and np.isfinite(q['K_over_V']) and q['K_over_V']<.1 and
                       np.isfinite(q['rad_over_V']) and q['rad_over_V']<.01 and abs(q['delta_g'])<.1 and abs(q['delta_c'])<.1 for q in o])
    starts=np.flatnonzero(np.diff(np.r_[0,strict,0].astype(int))==1)
    ends=np.flatnonzero(np.diff(np.r_[0,strict,0].astype(int))==-1)
    sr=max((ns[e-1]-ns[s] for s,e in zip(starts,ends)),default=0.)
    if sr<60:
        raise RuntimeError(f'{model} xi={xi},zi={zi}: strict sampled SR length={sr:.3f}<60')
    if any((v['D']<=0 or v['C_H']<=0) for v in o):
        raise RuntimeError(f'{model} lost regularity')
    # E-fold event roots without assuming a single continuous sampled segment.
    ev=[]
    vv=eps-1
    for j in range(1,len(ns)):
        if vv[j-1]*vv[j]<0:
            rr=brentq(lambda n:T(float(n),sol.sol(float(n)))['eps1']-1,float(ns[j-1]),float(ns[j]),xtol=3e-11)
            if not ev or abs(rr-ev[-1])>1e-5:ev.append(float(rr))
    if not ev or abs(ev[-1]-Nend)>1e-6:ev.append(Nend)
    if len(ev)!=3:
        raise RuntimeError(f'{model} expected 3 acceleration events, found {ev}')
    return o,dict(xi=xi,zi=zi,N_exit=Nend,strict_sr=float(sr),events=ev,solver=method,rtol=3e-11,atol=4e-13,max_step=max_step)


def bulk_eps(model,base,x,z,U):
    X=U/(1-U);p=base;beta=np.sqrt(6*p['alpha'])
    if model=='F1':
        E=np.exp(X); B=p['gamma']*X**2*E; w=p['gamma']*X*((X+2)*E-2)
        BX=B*(3+X); wX=p['gamma']*((X*X+4*X+2)*E-2)
    else:
        E=np.exp(X*X);B=p['gamma']*X**3*E;w=p['gamma']*X*((1+X*X)*E-1)
        BX=B*(4+2*X*X);wX=p['gamma']*((1+5*X*X+2*X**4)*E-1)
    y=x/np.sqrt(1-x*x)
    f=p['f0']*z;fp=p['f0']*(1-z*z)/beta;fpp=-2*p['f0']*z*(1-z*z)/(beta*beta)
    V=p['nu']*z*z; Vp=2*p['nu']*z*(1-z*z)/beta
    R=1+(1-f)*B+np.sqrt(6)*w*fp*y-y*y-V/(3*X)
    D=2*(1+(1-f)*BX)+2*np.sqrt(6)*y*fp*(w+BX)+3*w*w*fp*fp
    num=4*R+6*y*y+w*(6*y*y*fpp-4*np.sqrt(6)*y*fp-fp*Vp/X+3*fp*fp*(w-B))
    CH=3*np.sqrt(X)*(2*(1+(1-f)*BX)+np.sqrt(6)*y*fp*(w+2*X*wX))
    return num/D, R/(1+B),D,CH


def surface_mesh(model,base):
    xa=np.linspace(-.985,.985,110); za=np.linspace(-.997,.997,124)
    ua=np.linspace(.002,.945 if model=='F1' else .78,120)
    x,z,u=np.meshgrid(xa,za,ua,indexing='ij',sparse=True)
    with np.errstate(all='ignore'):
        eps,omr,D,ch=bulk_eps(model,base,x,z,u)
    vol=np.asarray(eps-1,dtype=np.float32)
    vol=np.nan_to_num(vol,nan=1e6,posinf=1e6,neginf=-1e6)
    verts,faces,_,_=marching_cubes(vol,0,spacing=(xa[1]-xa[0],za[1]-za[0],ua[1]-ua[0]),step_size=2,allow_degenerate=False)
    verts+=np.array([xa[0],za[0],ua[0]])
    with np.errstate(all='ignore'):
        ev,rad,d,ch=bulk_eps(model,base,verts[:,0],verts[:,1],verts[:,2])
    valid=np.isfinite(ev)&np.isfinite(rad)&np.isfinite(d)&np.isfinite(ch)&(rad>=-1e-7)&(d>1e-7)&(ch>1e-7)&(np.abs(ev-1)<.20)
    faces=faces[np.all(valid[faces],axis=1)]
    return verts,faces


def critical(model,base):
    pts=[]
    for z in (-1.,1.):
        def fn(X):
            B=base['gamma']*(X*X*math.exp(X) if model=='F1' else X**3*math.exp(X*X))
            return 3*X*(1+(1-base['f0']*z)*B)-base['nu']
        xx=brentq(fn,1e-9,1.)
        pts.append(dict(point='P_SF+' if z>0 else 'P_SF-',x=0.,z=z,U=xx/(1+xx),X=xx))
    pts.append(dict(point='P_G(0) representative',x=0.,z=0.,U=1.,X=float('inf')))
    return pts


def writecsv(path,rows,fields=None):
    if not rows:return
    fields=fields or list(rows[0].keys())
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'wt',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)


def plot_panel(model,base,paths,surface,pts,ax,show_inset=True):
    verts,faces=surface
    ax.set_box_aspect([1.35,1.25,1.0])
    if len(faces):
        step=max(1,math.ceil(len(faces)/9000))
        poly=Poly3DCollection(verts[faces[::step]],color='#6ab5cd',alpha=.22,linewidths=0)
        ax.add_collection3d(poly)
    for k,r in enumerate(paths):
        d=r['rows'];col=COLORS[k]
        xx=np.array([p['x'] for p in d]);zz=np.array([p['z'] for p in d]);uu=np.array([p['U'] for p in d])
        ax.plot(xx,zz,uu,color=col,lw=(2.7 if k==0 else 2.3),ls=STYLES[k],alpha=.93,solid_capstyle='round')
        ax.scatter([xx[0]],[zz[0]],[uu[0]],s=24,c=[col],marker='o',edgecolor='white',lw=.4,depthshade=False)
        ax.scatter([xx[-1]],[zz[-1]],[uu[-1]],s=55,c=[col],marker='X',edgecolor='white',lw=.5,depthshade=False)
    zline=np.linspace(-.98,.98,81)
    ax.plot(np.zeros_like(zline),zline,np.ones_like(zline),ls=':',color='#c3313d',lw=1.7,alpha=.78)
    for pt in pts:
        if pt['point'].startswith('P_SF'):
            ax.scatter([pt['x']],[pt['z']],[pt['U']],s=78,c=['#d52f32'],edgecolor='white',lw=1.0,depthshade=False)
    ax.text(.06,.76,1.015,r'$P_G(z)$',fontsize=10,color='#ae2632')
    ax.text(.07,-.95,.032,r'$P_{SF}^-$',fontsize=9.5,color='#ae2632')
    ax.text(.07,.98,.055,r'$P_{SF}^+$',fontsize=9.5,color='#ae2632')
    ax.set_xlim(-1,1);ax.set_ylim(-1,1);ax.set_zlim(0,1.02)
    ax.set_xticks([-1,-.5,0,.5,1]);ax.set_yticks([-1,-.5,0,.5,1]);ax.set_zticks([0,.25,.5,.75,1])
    ax.set_xlabel('$x$',labelpad=6);ax.set_ylabel('$z$',labelpad=9);ax.set_zlabel('$U$',labelpad=5)
    ax.tick_params(labelsize=9,pad=1)
    ax.view_init(elev=23,azim=-57)
    ax.set_title('$'+model+'$',fontsize=15,pad=18)


def plot_single(model,base,paths,surface,pts):
    fig=plt.figure(figsize=(12.5,8.5),facecolor='white')
    ax=fig.add_axes([.02,.10,.72,.83],projection='3d',computed_zorder=False)
    plot_panel(model,base,paths,surface,pts,ax)
    # Complementary real-data zoom, not offset/modified orbit curves.
    inset=fig.add_axes([.725,.31,.255,.385])
    for k,r in enumerate(paths):
        d=r['rows'];n=np.array([p['N'] for p in d]); xx=np.array([p['x'] for p in d]);zz=np.array([p['z'] for p in d])
        select=n<=.30
        inset.plot(xx[select],zz[select],lw=1.9,color=COLORS[k],ls=STYLES[k],alpha=.95)
        inset.scatter(xx[0],zz[0],s=28,color=COLORS[k],edgecolor='white',lw=.5,zorder=5)
        inset.annotate(str(k+1),(xx[0],zz[0]),xytext=(3,3),textcoords='offset points',fontsize=8,color=COLORS[k])
    inset.set_title(r'Early-time detail ($N\leq0.30$)',fontsize=9.5,pad=5)
    inset.set_xlabel('$x$',fontsize=9);inset.set_ylabel('$z$',fontsize=9)
    inset.tick_params(labelsize=8);inset.grid(alpha=.17)
    inset.spines['top'].set_visible(False);inset.spines['right'].set_visible(False)
    # Inset numbers identify the five initial conditions: no side legend.
    fig.text(.50,.035,'Five complete GI $\u2192$ SF cascades. $q=0$ surface (pale blue); scalar critical points (red); $P_G(z)$ (dotted red).',ha='center',fontsize=9.5)
    fig.savefig(ROOT/'figures'/f'Graphic_{model}_phase3D_q0_visual_v2.png',dpi=270,bbox_inches='tight')
    fig.savefig(ROOT/'figures'/f'Graphic_{model}_phase3D_q0_visual_v2.pdf',bbox_inches='tight')
    plt.close(fig)


def main():
    for sub in ('data','tables','figures','metadata','scripts'): (ROOT/sub).mkdir(parents=True,exist_ok=True)
    metadata={'coordinates':{'x':'phi_dot / sqrt(6H^2+phi_dot^2)','z':'tanh(phi/sqrt(6alpha))','U':'X/(1+X), X=(LH)^2'},
      'surface':'q=epsilon1-1=0; restricted to Omega_r>=0, D>0, C_H>0 (sampled mesh)',
      'models':{}}
    for model,base,initials in [('F1',F1,F1_INITIALS),('F2',F2,F2_INITIALS)]:
        print('MODEL',model,flush=True)
        paths=[];rows=[];summaries=[]
        for i,(xi,zi) in enumerate(initials):
            orbit,info=integrate_orbit(model,base,xi,zi)
            info['case']=f'{model}_orbit_{i+1}'
            paths.append(dict(label=info['case'],rows=orbit))
            for rr in orbit:
                rows.append(dict(case=info['case'],**rr))
            summaries.append(info)
            print(i+1,'xi,zi',xi,zi,'exit',round(info['N_exit'],5),'strict SR',round(info['strict_sr'],3),flush=True)
        writecsv(ROOT/'data'/f'{model}_phase3D_orbits_visual_v2.csv.gz',rows)
        writecsv(ROOT/'tables'/f'{model}_phase3D_selected_cases_visual_v2.csv',[
          dict(case=s['case'],xi=s['xi'],zi=s['zi'],N_exit=s['N_exit'],strict_sr=s['strict_sr'],
               GI_end=s['events'][0],SF_restart=s['events'][1],final_exit=s['events'][2],**base) for s in summaries])
        mesh=surface_mesh(model,base)
        v,f=mesh
        writecsv(ROOT/'data'/f'{model}_phase3D_surface_vertices_visual_v2.csv.gz',[dict(id=k,x=pt[0],z=pt[1],U=pt[2]) for k,pt in enumerate(v)])
        writecsv(ROOT/'data'/f'{model}_phase3D_surface_faces_visual_v2.csv.gz',[dict(id=k,vertex_a=ff[0],vertex_b=ff[1],vertex_c=ff[2]) for k,ff in enumerate(f)])
        pts=critical(model,base)
        writecsv(ROOT/'tables'/f'{model}_phase3D_critical_points_visual_v2.csv',pts)
        plot_single(model,base,paths,mesh,pts)
        metadata['models'][model]={'parameters':base,'orbits':summaries,'surface_vertices':len(v),'surface_faces':len(f),
          'solver':'DOP853, rtol=3e-11, atol=4e-13, max_step F1 .12, F2 .10','source':'F1 GI_SF_S02_source_system.py; F2 compact system from F2 Stage3 model'}
    (ROOT/'metadata'/'phase3D_visual_v2.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    print('ALL DONE',flush=True)
if __name__=='__main__':main()
