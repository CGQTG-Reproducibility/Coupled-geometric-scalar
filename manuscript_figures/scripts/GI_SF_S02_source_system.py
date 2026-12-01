#!/usr/bin/env python3
"""Reproduce numerical FLRW background cascades in F1 scalar-coupled CGQTG.

Source equations: manuscript v3.1, (113)-(125), changed chart X=(LH)^2.
This is an independent Python transcription, not the original report's code.
No observational perturbation predictions are implied.

Usage:
  python reproduce_gi_sf.py --output /mnt/data/gi_sf_reproduction --method LSODA
"""
import argparse
import csv
import json
from dataclasses import dataclass, asdict
from pathlib import Path
import warnings
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

SQ6=np.sqrt(6.)

@dataclass(frozen=True)
class Parameters:
    name: str
    f0: float
    nu: float
    alpha: float
    Xi: float
    gamma: float = .1
    xi: float = 0.
    zi: float = 0.

PARAMS = [
    Parameters('06B-1', .25, 1e-2, 2/3, 6),
    Parameters('06B-2', .50, 1e-2, 2/3, 6),
    Parameters('06B-3', .25, 1e-3, 2/3, 6),
    Parameters('06B-4', .50, 1e-3, 2/3, 6),
    Parameters('candidate', .2658415, .0974924, 1.6158544, 9.9334485),
]


def terms(y, p):
    """All expressions use Mpl=L=1, eta=N=ln(a/a_i)."""
    x,z,X=map(float,y)
    if not (np.isfinite(x) and np.isfinite(z) and np.isfinite(X) and X > 0 and abs(x) < 1 and abs(z) < 1):
        raise FloatingPointError(f'Unphysical/nonfinite state: {y!r}')
    beta = np.sqrt(6*p.alpha)
    expX = np.exp(X)
    B = p.gamma * X*X * expX
    # auxiliary geometric tower W(H) / H^2, and derivative w.r.t X
    w = p.gamma*X*((X+2)*expX - 2)
    wX = p.gamma*((X*X+4*X+2)*expX - 2)
    u = B/(1+B)
    ydot = x / np.sqrt(1-x*x)  # phi_dot/(sqrt(6) H)
    f = p.f0*z
    fp = (p.f0/beta)*(1-z*z)
    fpp = -2*(p.f0/beta**2)*z*(1-z*z)
    V = p.nu*z*z
    Vp = 2*p.nu*z*(1-z*z)/beta
    Rrad = 1+(1-f)*B+SQ6*w*fp*ydot - ydot**2 - V/(3*X)
    Omega_r = Rrad/(1+B)
    Omega_phi = (ydot**2 + V/(3*X))/(1+B)
    Omega_int = f*B/(1+B)-SQ6*w*fp*ydot/(1+B)
    denom = 2*(1+(1-f)*B*(3+X)) +2*SQ6*ydot*fp*(w+B*(3+X)) +3*w*w*fp*fp
    numer = 4*Rrad +6*ydot**2 +w*(6*ydot**2*fpp-4*SQ6*ydot*fp-fp*Vp/X+3*fp*fp*(w-B))
    Q = -numer/denom
    eps1 = -Q
    # C_H is evaluated holding (phi,phi_dot,rho_r) fixed, Eq.(90)
    C_H=3*np.sqrt(X)*(2*(1+(1-f)*B*(3+X))+SQ6*ydot*fp*(w+2*X*wX))
    KoverV = 3*X*ydot**2/V if V>0 else np.nan
    # full *signed* Friedmann corrections / H^2
    dg=(1-f)*B
    dc=SQ6*w*fp*ydot
    rho=3*X*Rrad
    return dict(x=x,z=z,X=X,B=B,w=w,u=u,ydot=ydot,fp=fp,f=f,fp2=fpp,
       V=V,Vp=Vp,Omega_r=Omega_r,Omega_phi=Omega_phi,Omega_int=Omega_int,
       D=denom,C_H=C_H,N=numer,Q=Q,eps1=eps1,delta_g=dg,delta_c=dc,
       KoverV=KoverV, rho_r=rho, rho_r_over_V=rho/V if V>0 else np.nan)


def rhs(n, y, p):
    t=terms(y,p)
    x,z,X=y
    sq=np.sqrt(1-x*x)
    xp=-(3+t['Q'])*x*(1-x*x) - (t['Vp']/(SQ6*X))*sq**3 + np.sqrt(3/2)*t['fp']*sq**3*(t['w']*(1+t['Q'])-t['B'])
    zp=(SQ6/np.sqrt(6*p.alpha))*(x/sq)*(1-z*z)
    Xp=2*X*t['Q']
    return np.array([xp,zp,Xp])


def eps2_from_path(ns, eps1):
    # Numerical Hubble second flow; exact definition eps2 = d ln(abs(eps1))/dN.
    # Undefined at eps1=0, and ill-conditioned near zero.
    eps2=np.full_like(eps1,np.nan)
    good=(np.isfinite(eps1)&(np.abs(eps1)>1e-10))
    for i in range(1,len(ns)-1):
        if good[i-1] and good[i] and good[i+1]:
            eps2[i]=(eps1[i+1]-eps1[i-1])/(ns[i+1]-ns[i-1])/eps1[i]
    return eps2


def integrate(p, method='LSODA', Nmax=210, rtol=2e-10, atol=1e-12, max_step=.075):
    y0=np.array([p.xi,p.zi,p.Xi])
    def f(n,y): return rhs(n,y,p)
    def final_exit(n,y):
        # Ignore the first crossing after GI at N ~ 3.48, look only at scalar exit.
        if n<12: return -1.
        return terms(y,p)['eps1']-1.
    final_exit.direction=1
    final_exit.terminal=True
    with warnings.catch_warnings(record=True) as warn:
        warnings.simplefilter('always')
        sol=solve_ivp(f,(0.,Nmax),y0,method=method,rtol=rtol,atol=atol,
                      max_step=max_step,events=final_exit,dense_output=True)
    return sol, [str(w.message) for w in warn]


def sample(sol, p, step=.025):
    ns=np.unique(np.r_[np.arange(sol.t[0],sol.t[-1],step), sol.t[-1]])
    yy=sol.sol(ns).T if sol.sol is not None else np.array([np.interp(ns,sol.t,sol.y[j]) for j in range(3)]).T
    fields=['x','z','X','B','u','Q','eps1','Omega_r','Omega_phi','Omega_int','D','C_H','delta_g','delta_c','KoverV','rho_r','rho_r_over_V']
    data={'N':ns}
    for k in fields:data[k]=np.empty(len(ns))
    for i,y in enumerate(yy):
        v=terms(y,p)
        for k in fields:data[k][i]=v[k]
    data['eps2']=eps2_from_path(ns,data['eps1'])
    initrho=terms(np.array([p.xi,p.zi,p.Xi]),p)['rho_r']
    data['radiation_residual_scaled']=(data['rho_r']-initrho*np.exp(-4*ns))/max(initrho,1e-250)
    data['constraint_partition_residual']=data['Omega_r']+data['Omega_phi']+data['Omega_int']-1
    return data


def crossing(ns, f, level, direction=0, region=None):
    idx=np.where((f[:-1]-level)*(f[1:]-level)<=0)[0]
    ans=[]
    for i in idx:
        if region is not None and ns[i]<region[0]:continue
        dy=f[i+1]-f[i]
        if direction and np.sign(dy)!=direction:continue
        if dy==0:continue
        ans.append(float(ns[i]+(level-f[i])/(f[i+1]-f[i])*(ns[i+1]-ns[i])))
    return ans


def longest_interval(mask, ns):
    start=None; best=(0.,None,None)
    for i,yes in enumerate(np.r_[mask,False]):
        if yes and start is None:start=i
        if not yes and start is not None:
            a=ns[start];b=ns[i-1];
            if b-a>best[0]:best=(float(b-a),float(a),float(b))
            start=None
    return best


def classify(d):
    n=d['N'];er=d['eps1']; eps2=d['eps2']; phi=d['Omega_phi']
    strict=(er>0)&(er<.05)&(np.abs(eps2)<.1)&(phi>.9)&(d['KoverV']<.1)&(d['rho_r_over_V']<.01)&(np.abs(d['delta_g'])<.1)&(np.abs(d['delta_c'])<.1)
    stronger=strict&(er<.01)&(d['KoverV']<.05)
    return dict(crossings_up_1=crossing(n,er,1,1), cross_down_1=crossing(n,er,1,-1),
       eps1_min=float(np.nanmin(er)),eps1_max=float(np.nanmax(er)),
       z2_max=float(np.nanmax(d['z']**2)),omega_phi_max=float(np.nanmax(phi)),
       sr_longest_approx=longest_interval(strict,n),sr_stronger_approx=longest_interval(stronger,n),
       omega_r_min=float(np.nanmin(d['Omega_r'])), D_min=float(np.nanmin(d['D'])),
       C_H_min=float(np.nanmin(d['C_H'])),rad_scaled_res_max=float(np.nanmax(np.abs(d['radiation_residual_scaled']))),
       constraint_partition_res_max=float(np.nanmax(np.abs(d['constraint_partition_residual']))))


def save_csv(path, data):
    keys=list(data.keys());n=len(data[keys[0]])
    with open(path,'w',newline='') as f:
        writer=csv.writer(f);writer.writerow(keys)
        writer.writerows([[data[k][i] for k in keys]for i in range(n)])


def plot_all(results, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if 'candidate' in results:
        d=results['candidate']['data']
        fig,ax=plt.subplots(figsize=(9.0,4.3)); ax.plot(d['N'],d['eps1'],lw=1.25)
        ax.axhline(1,ls='--',c='0.5');ax.set_xlim(0,max(d['N']));ax.set_ylim(0,2.5);ax.set_xlabel('N (e-folds)');ax.set_ylabel(r'$\epsilon_1$');ax.set_title('F1 coupled GI-SF: candidate, full evolution');fig.tight_layout();fig.savefig(path/'candidate_epsilon1_full.pdf');plt.close(fig)
        fig,ax=plt.subplots(figsize=(9.0,4.3));ax.plot(d['N'],d['eps1'],lw=1.5);ax.axhline(1,ls='--',c='0.5');ax.set_xlim(0,11);ax.set_ylim(0,2.4);ax.set_xlabel('N (e-folds)');ax.set_ylabel(r'$\epsilon_1$');ax.set_title('Candidate: geometric-scalar handoff');fig.tight_layout();fig.savefig(path/'candidate_epsilon1_early.pdf');plt.close(fig)
        fig,ax=plt.subplots(figsize=(9.0,4.3));
        for v in ['Omega_r','Omega_phi','Omega_int']: ax.plot(d['N'],d[v],label=v)
        ax.legend();ax.set_xlim(0,12);ax.set_xlabel('N (e-folds)');ax.set_ylabel('Friedmann fraction');fig.tight_layout();fig.savefig(path/'candidate_fractions.pdf');plt.close(fig)
        fig,ax=plt.subplots(figsize=(9.0,4.3));ax.plot(d['N'],d['z']**2,label=r'$z^2$');ax.plot(d['N'],d['u'],label=r'$u$');ax.legend();ax.set_xlim(0,15);ax.set_xlabel('N (e-folds)');fig.tight_layout();fig.savefig(path/'candidate_scalar_geometry.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(9.0,4.3));
    for name,v in results.items():
        if name.startswith('06B'):
            d=v['data'];ax.plot(d['N'],d['eps1'],lw=1,label=name)
    ax.axhline(1,ls='--',c='0.5');ax.set_xlim(0,8);ax.set_ylim(0,3);ax.set_xlabel('N (e-folds)');ax.set_ylabel(r'$\epsilon_1$');ax.legend();fig.tight_layout();fig.savefig(path/'06B_epsilon1.pdf');plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',default='/mnt/data/gi_sf_reproduction');parser.add_argument('--method',default='LSODA',choices=['LSODA','Radau','DOP853']);parser.add_argument('--Nmax',default=210.,type=float)
    parser.add_argument('--rtol',default=2e-10,type=float);parser.add_argument('--atol',default=1e-12,type=float)
    parser.add_argument('--max-step',default=.075,type=float);parser.add_argument('--sample-step',default=.025,type=float)
    args=parser.parse_args();out=Path(args.output);out.mkdir(exist_ok=True,parents=True)
    results={};summaries=[]
    for p in PARAMS:
        print('integrating',p.name,flush=True)
        try:
            sol,warn=integrate(p,method=args.method,Nmax=args.Nmax if p.name=='candidate' else 8.,rtol=args.rtol,atol=args.atol,max_step=args.max_step)
            d=sample(sol,p,step=args.sample_step)
            stats=classify(d);stats.update(name=p.name,parameters=asdict(p),success=bool(sol.success),message=sol.message,last_N=float(sol.t[-1]),function_evaluations=sol.nfev,event_time=float(sol.t_events[0][0]) if len(sol.t_events[0]) else None,warnings=warn)
            save_csv(out/f'{p.name}_trajectory.csv',d)
            results[p.name]=dict(data=d,summary=stats);summaries.append(stats)
            print(' done',p.name,'N',sol.t[-1], 'nfev',sol.nfev, 'success',sol.success,'stats', {k:stats[k] for k in ('crossings_up_1','cross_down_1','sr_longest_approx','z2_max','omega_phi_max','omega_r_min')},flush=True)
        except Exception as ex:
            import traceback
            traceback.print_exc()
            summaries.append({'name':p.name,'error':str(ex)})
    with open(out/'summary.json','w') as f:json.dump(summaries,f,indent=2,allow_nan=True)
    plot_all(results,out)
    print('written to',out,flush=True)

if __name__=='__main__':main()
