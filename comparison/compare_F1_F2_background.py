"""Exact homogeneous FLRW F1/F2 coupled scalar/radiation comparison, M_Pl=L=1.

State (s,y,h)=(atanh x, phi/beta, ln X); X=(LH)^2, beta=sqrt(6alpha).
This chart avoids x=+/-1 and z=+/-1 float roundoff and keeps X positive.
B=gamma X^3 exp(X^2); W/H^2=gamma X[(1+X^2)exp(X^2)-1].
No slow-roll approximation is used in the evolution.
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
import math
import numpy as np

@dataclass(frozen=True)
class Param:
    gamma: float
    f0: float
    nu: float
    alpha: float
    Xi: float
    xi: float=0.0
    zi: float=0.0
    source: str=""
    tower: str="F2"
    def y0(self):
        return np.array([np.arctanh(self.xi),np.arctanh(self.zi),np.log(self.Xi)],float)


def evaluate(Y: np.ndarray, p: Param, n:float=0.0, *, radiation_mode='constraint'):
    s,y,h=map(float,Y)
    if not (np.isfinite(s) and np.isfinite(y) and np.isfinite(h) and h<60 and h>-700 and abs(s)<300 and abs(y)<200):
        raise FloatingPointError(f'Outside computational chart: {Y!r}')
    X=math.exp(h)
    # e^(X²) manageable for initial selected X<10.1; avoid silent overflow.
    if p.tower=="F1":
        e=math.exp(X)
        B=p.gamma*X**2*e
        w=p.gamma*X*((X+2)*e-2.)
        wX=p.gamma*((X*X+4*X+2)*e-2.)
        Rb=3.+X
    elif p.tower=="F2":
        e=math.exp(X*X)
        B=p.gamma*X**3*e
        w=p.gamma*X*((1+X*X)*e-1.)
        wX=p.gamma*((1.+5*X*X+2*X**4)*e-1.)
        Rb=4.+2*X*X
    else:
        raise ValueError("Tower must be F1 or F2")
    z=math.tanh(y)
    # stable sech² even after z rounds to exactly +-1
    sf=1./math.cosh(y)
    sech2=sf*sf
    x=math.tanh(s)
    q=math.sinh(s)
    sq=1./math.cosh(s)
    beta=math.sqrt(6*p.alpha)
    f=p.f0*z
    fp=p.f0*sech2/beta
    fpp=-2.*p.f0*z*sech2/(beta*beta)
    V=p.nu*z*z
    Vp=2.*p.nu*z*sech2/beta
    # rho/(3X) from Friedmann, exact algebraic constraint
    rad_over3X=1+(1-f)*B+math.sqrt(6)*w*fp*q-q*q-V/(3*X)
    rho_constraint=3*X*rad_over3X
    # physical rho_r>0 analytically, independently tracked from initial 3Xi(1+Bi)
    B0=p.gamma*p.Xi**2*math.exp(p.Xi) if p.tower=="F1" else p.gamma*p.Xi**3*math.exp(p.Xi**2)
    q0=p.xi/math.sqrt(1-p.xi*p.xi)
    beta0=math.sqrt(6*p.alpha)
    fp0=p.f0*(1-p.zi*p.zi)/beta0
    w0=(p.gamma*p.Xi*((p.Xi+2)*math.exp(p.Xi)-2.) if p.tower=="F1" else p.gamma*p.Xi*((1+p.Xi*p.Xi)*math.exp(p.Xi*p.Xi)-1.))
    f00=p.f0*p.zi
    rad0=1+(1-f00)*B0+math.sqrt(6)*w0*fp0*q0-q0*q0-p.nu*p.zi*p.zi/(3*p.Xi)
    rho0=3*p.Xi*rad0
    rho_cont=rho0*math.exp(-4*n) if n<185 else 0.
    rad=rad_over3X if radiation_mode=='constraint' else rho_cont/(3*X)
    num=4*rad+6*q*q+w*(6*q*q*fpp-4*math.sqrt(6)*q*fp-fp*Vp/X+3*fp*fp*(w-B))
    den=2*(1+(1-f)*B*Rb)+2*math.sqrt(6)*q*fp*(w+B*Rb)+3*w*w*fp*fp
    Q=-num/den
    CH=3*math.sqrt(X)*(2*(1+(1-f)*B*Rb)+math.sqrt(6)*q*fp*(w+2*X*wX))
    # x'=...; s'=x'/(1-x²)
    spr=-(3+Q)*x-(Vp/(math.sqrt(6)*X))*sq+math.sqrt(1.5)*fp*sq*(w*(1+Q)-B)
    ypr=q/math.sqrt(p.alpha)
    hpr=2*Q
    rhs=np.array([spr,ypr,hpr],float)
    scaled_dg=abs((1-f)*B)
    signed_dg=(1-f)*B
    scaled_dc=abs(math.sqrt(6)*w*fp*q)
    signed_dc=math.sqrt(6)*w*fp*q
    omega_phi=(q*q+V/(3*X))/(1+B)
    omega_r=rad_over3X/(1+B)
    omega_r_cont=rho_cont/(3*X*(1+B))
    K_over_V=X*3*q*q/V if V>0 else float('nan')
    rad_over_V=rho_cont/V if V>0 else float('nan')
    return dict(X=X, x=x,z=z,s=s,y=y,H=math.sqrt(X),B=B,w=w,wX=wX,
                rad_over3X=rad_over3X,rho_constraint=rho_constraint,rho_cont=rho_cont,
                Q=Q,eps1=-Q,den=den,CH=CH, num=num,rhs=rhs,sprime=spr,
                omega_phi=omega_phi,omega_r=omega_r,omega_r_cont=omega_r_cont,
                delta_g=scaled_dg,delta_c=scaled_dc,delta_g_signed=signed_dg,delta_c_signed=signed_dc,K_over_V=K_over_V,
                rad_over_V=rad_over_V, f=f,fp=fp,fpp=fpp,V=V,Vp=Vp,q=q,
                rF=(rho_constraint-rho_cont)/(3*X*(1+B)),hprime=hpr)

def rhs(n,Y,p,mode='constraint'):
    return evaluate(Y,p,n,radiation_mode=mode)['rhs']


# Stage 5 driver: reference histories, early matched initial comparisons, CSV and figures.
# Long-term seven-dimensional viability is NOT certified by these short matches.
from scipy.integrate import solve_ivp
from pathlib import Path
import csv, json, argparse

F1=Param(gamma=.1,f0=.2658415,nu=.0974924,alpha=1.6158544,
         Xi=9.9334485,xi=0.,zi=0.,source="F1_verified",tower="F1")
F2=Param(gamma=44.14338802881857,f0=.40811810026457634,
         nu=.009628080068262896,alpha=.234656440444028,
         Xi=1.80821016343464,xi=0.,zi=0.,source="F2_verified",tower="F2")

def initial_pair(p,tower,label):
    import dataclasses
    X=p.Xi
    B=(p.gamma*X**2*math.exp(X) if p.tower=="F1" else p.gamma*X**3*math.exp(X*X))
    gamma=(B/(X**2*math.exp(X)) if tower=="F1" else B/(X**3*math.exp(X*X)))
    return dataclasses.replace(p,tower=tower,gamma=gamma,source=label)

def run_case(p,Nmax,rtol=3e-10,atol=3e-12,budget=None):
    initial=evaluate(p.y0(),p,0)
    calls=[0]
    def ode(N,Y):
        calls[0]+=1
        if budget and calls[0]>budget:
            raise RuntimeError(f"rhs_budget={budget} at N={N:.8g}")
        return rhs(N,Y,p)
    def final_exit(N,Y):
        return -1. if N<12 else evaluate(Y,p,N)['eps1']-1.
    final_exit.terminal=True
    final_exit.direction=1.
    try:
        sol=solve_ivp(ode,(0.,Nmax),p.y0(),method="DOP853",
                      max_step=.12,rtol=rtol,atol=atol,events=final_exit,
                      dense_output=True)
        N=np.unique(np.r_[np.arange(0.,sol.t[-1],.05),sol.t[-1]])
        rec=[evaluate(sol.sol(float(n)),p,float(n)) for n in N]
    except Exception as e:
        return dict(label=p.source,tower=p.tower,status="NUMERICALLY_INCONCLUSIVE",
                    error=str(e),Bi=initial['B'],eps1_i=initial['eps1'],
                    xprime_i=initial['rhs'][0]),None
    keys=["eps1","omega_phi","omega_r_cont","delta_g_signed",
          "delta_c_signed","den","CH","z","x","B","rF",
          "K_over_V","rad_over_V"]
    values={k:np.array([a[k] for a in rec]) for k in keys}
    values["N"]=N
    values["eps2"]=np.gradient(values["eps1"],N,edge_order=2)/np.where(
       np.abs(values["eps1"])>1e-12, values["eps1"],np.nan)
    a=values["eps1"]-1
    up=[];down=[]
    for i in range(len(N)-1):
        if a[i]*a[i+1]<=0 and a[i]!=a[i+1]:
            crossing=float(N[i]-a[i]*(N[i+1]-N[i])/(a[i+1]-a[i]))
            (up if a[i]<a[i+1] else down).append(crossing)
    strict=(values['eps1']>0)&(values['eps1']<.05)&(
        np.abs(values['eps2'])<.1)&(values['omega_phi']>.9)&(
        values['K_over_V']<.1)&(values['rad_over_V']<.01)&(
        np.abs(values['delta_g_signed'])<.1)&(
        np.abs(values['delta_c_signed'])<.1)
    lengths=[];start=None
    for i,ok in enumerate(np.r_[strict,False]):
        if ok and start is None:start=i
        if not ok and start is not None:
            lengths.append(float(N[i-1]-N[start]));start=None
    exit_time=(float(sol.t_events[0][-1])
               if len(sol.t_events[0]) else None)
    status=("COMPLETE_60" if exit_time is not None and len(down)>0
              and lengths and max(lengths)>=60 else
            "EXIT_SHORT_SR" if exit_time is not None else
            "RIGHT_CENSORED_SHORT_HORIZON" if Nmax<60 else
            "RIGHT_CENSORED_AT_HORIZON")
    return dict(label=p.source,tower=p.tower,status=status,
       Xi=p.Xi,Bi=initial['B'],eps1_i=initial['eps1'],
       xprime_i=initial['rhs'][0],GI_end=up[0] if up else None,
       SF_start=down[0] if down else None,N_exit=exit_time,
       longest_SR=max(lengths) if lengths else 0.,
       D_min=float(min(values['den'])),CH_min=float(min(values['CH'])),
       max_constraint_abs=float(max(abs(values['rF']))),
       last_N=float(N[-1]),calls=calls[0]),values

def save_csv(path,dat):
    with open(path,"w",newline="") as h:
        w=csv.writer(h);w.writerow(dat.keys());w.writerows(zip(*dat.values()))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",default=".")
    a=ap.parse_args()
    root=Path(a.out);(root/"data").mkdir(parents=True,exist_ok=True)
    (root/"figures").mkdir(exist_ok=True)
    cases=[(F1,205,None),(F2,145,None),
       (initial_pair(F1,"F2","F2_equal_F1_XB_scalar"),14,6000),
       (initial_pair(F2,"F1","F1_equal_F2_XB_scalar"),14,6000)]
    records=[];data={}
    for p,horizon,budget in cases:
        rec,trace=run_case(p,horizon,budget=budget)
        records.append(rec);print(rec,flush=True)
        if trace is not None:
            data[p.source]=trace
            save_csv(root/"data"/(p.source+".csv"),trace)
    (root/"data"/"common_solver_results.json").write_text(json.dumps(
      records,indent=2,allow_nan=False))
    # Figures regenerated from actual solved points with common normalization.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for fname,fields in {
       "epsilon1_epsilon2":["eps1","eps2"],
       "scalar_energy":["omega_phi","omega_r_cont","z"],
       "geometric_coupling":["delta_g_signed","delta_c_signed"],
       "regularity":["den","CH"],
       "friedmann_residual":["rF"]}.items():
        fig,ax=plt.subplots(len(fields),1,figsize=(7,2.8*len(fields)),sharex=True)
        ax=np.atleast_1d(ax)
        for j,k in enumerate(fields):
            for label in ("F1_verified","F2_verified"):
                if label not in data:continue
                x=data[label]["N"];y=data[label][k]
                if k=="z":y=y*y
                ax[j].plot(x,y,label=label)
            ax[j].set_ylabel("z^2" if k=="z" else k)
            ax[j].grid(alpha=.25)
        ax[0].legend();ax[-1].set_xlabel("N (e-folds)")
        fig.tight_layout()
        fig.savefig(root/"figures"/(fname+".png"),dpi=180)
        fig.savefig(root/"figures"/(fname+".pdf"))
        plt.close(fig)

if __name__=="__main__":
    main()
