#!/usr/bin/env python3
"""Regenerate the two manuscript PNGs: ACT P-ACT-LB and Balkenhol combined-CMB.

Homogeneous first-order Hubble-flow proxies; NOT primordial spectra for CGQTG.
Source ICs: ../metadata/phase3D_visual_v2.json. Numerical model equations
follow ../scripts/GI_SF_S02_source_system.py and the F1/F2 comparison code.
Only the existing two ns-vs-r figure paths are written.
"""
from dataclasses import dataclass
from pathlib import Path
import math
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"
ACT = (0.9743, 0.0034)       # Louis et al., JCAP 2025 (11) 062
CMB = (0.9682, 0.0032)       # Balkenhol et al., OJA 9 (2026)
R_LIMIT = 0.034              # Balkenhol combined CMB, with BK18
COLORS = ["#276A9A", "#DF842C", "#329978", "#C34B63", "#8255A0"]
DASHES = ["-", (0, (4, 1.5)), (0, (3, 1, 1, 1)), (0, (1.5, 1.2)), (0, (6, 1, 1, 1))]
plt.rcParams.update({"font.family":"serif", "mathtext.fontset":"stix",
    "font.size":10, "axes.labelsize":12, "xtick.labelsize":9,
    "ytick.labelsize":9, "legend.fontsize":9, "savefig.dpi":300,
    "axes.linewidth":0.8})

@dataclass(frozen=True)
class Model:
    name: str
    gamma: float
    f0: float
    nu: float
    alpha: float
    Xi: float
    ics: tuple

MODELS = [
    Model("F1", 0.1, 0.2658415, 0.0974924, 1.6158544, 9.9334485,
          ((0.,0.),(-.015,0.),(.015,0.),(0.,-.02),(0.,.02))),
    Model("F2", 44.14338802881857, 0.40811810026457634,
          0.009628080068262896, 0.234656440444028, 1.80821016343464,
          ((0.,0.),(-.012,.08),(.02,.08),(-.012,-.08),(.02,-.08))),
]

def evaluate(Y, p):
    s, y, h = map(float, Y)
    X = math.exp(h)
    if p.name == "F1":
        e = math.exp(X)
        B = p.gamma * X**2 * e
        w = p.gamma * X * ((X + 2) * e - 2)
        rb = 3 + X
    else:
        e = math.exp(X * X)
        B = p.gamma * X**3 * e
        w = p.gamma * X * ((1 + X*X) * e - 1)
        rb = 4 + 2 * X*X
    z = math.tanh(y)
    sech2 = 1 / math.cosh(y)**2
    x = math.tanh(s)
    q = math.sinh(s)
    sq = 1 / math.cosh(s)
    beta = math.sqrt(6*p.alpha)
    f = p.f0*z
    fp = p.f0*sech2/beta
    fpp = -2*p.f0*z*sech2/beta**2
    V = p.nu*z*z
    Vp = 2*p.nu*z*sech2/beta
    R = 1+(1-f)*B+math.sqrt(6)*w*fp*q-q*q-V/(3*X)
    num = 4*R+6*q*q+w*(6*q*q*fpp-4*math.sqrt(6)*q*fp
                        -fp*Vp/X+3*fp**2*(w-B))
    den = 2*(1+(1-f)*B*rb)+2*math.sqrt(6)*q*fp*(w+B*rb)+3*w*w*fp**2
    Q = -num/den
    spr = -(3+Q)*x-(Vp/(math.sqrt(6)*X))*sq + math.sqrt(1.5)*fp*sq*(w*(1+Q)-B)
    ypr = q/math.sqrt(p.alpha)
    hpr = 2*Q
    return np.array([spr,ypr,hpr]), -Q

def orbit(p, init):
    xi, zi = init
    y0 = np.array([np.arctanh(xi),np.arctanh(zi),np.log(p.Xi)])
    def rhs(n,y): return evaluate(y,p)[0]
    def exit_fn(n,y): return -1 if n < 12 else evaluate(y,p)[1]-1
    exit_fn.terminal = True
    exit_fn.direction = 1
    sol = solve_ivp(rhs, (0,250), y0, method="DOP853",
        rtol=3e-11, atol=4e-13,
        max_step=.10 if p.name=="F2" else .12,
        events=exit_fn, dense_output=True)
    if not sol.success or not len(sol.t_events[0]):
        raise RuntimeError(f"{p.name} integration did not reach final exit")
    Nend = sol.t[-1]
    N = np.r_[np.arange(0,Nend,.025),Nend]
    eps1 = np.array([evaluate(sol.sol(float(n)),p)[1] for n in N])
    # Hubble-flow eps2 is used only on the late regular inflationary branch;
    # other epochs can cross eps1=0 and are masked outside 40<=Nstar<=80.
    eps2 = np.gradient(np.log(np.maximum(eps1,1e-50)),N,edge_order=2)
    return dict(Nstar=Nend-N, ns=1-2*eps1-eps2, r=16*eps1)

def plot(p):
    traces = [orbit(p, ic) for ic in p.ics]
    a = traces[0]; idx = np.argsort(a["Nstar"])
    ns60 = np.interp(60,a["Nstar"][idx],a["ns"][idx])
    r60 = np.interp(60,a["Nstar"][idx],a["r"][idx])
    expect = (0.96642,0.00531) if p.name=="F1" else (0.96625,0.00081)
    if abs(ns60-expect[0])>0.00005 or abs(r60-expect[1])>0.00005:
        raise RuntimeError(f"{p.name} benchmark changed: {(ns60,r60)}")

    fig = plt.figure(figsize=(7.6,5.65),facecolor="white")
    ax = fig.add_axes([.32,.17,.64,.75])
    zoom = fig.add_axes([.070,.37,.225,.27])
    for panel in (ax,zoom):
        panel.axvspan(ACT[0]-ACT[1],ACT[0]+ACT[1],
                      color="#BD9750",alpha=.23,lw=0,zorder=0)
        panel.axvline(ACT[0],color="#947234",lw=1,ls=":",alpha=.9,zorder=1)
        panel.axvspan(CMB[0]-CMB[1],CMB[0]+CMB[1],
                      color="#347D98",alpha=.24,lw=0,zorder=0)
        panel.axvline(CMB[0],color="#25718E",lw=.95,ls="--",alpha=.9,zorder=1)
        panel.axhspan(0,R_LIMIT,facecolor="#9CACBC",alpha=.105,zorder=-1)
        panel.axhline(R_LIMIT,color="#8494A2",lw=.9,ls=(0,(4,2)),
                      alpha=.8,zorder=1)
        panel.grid(alpha=.16,lw=.55,color="#65717A",zorder=1)
        panel.spines["top"].set_visible(False)
        panel.spines["right"].set_visible(False)
        panel.set_xlim(.948,.981)
        panel.xaxis.set_major_locator(MultipleLocator(.005))
        panel.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
        panel.set_xlabel(r"$n_s^{\mathrm{(proxy)}}$",labelpad=5)
        panel.set_ylabel(r"$r^{\mathrm{(proxy)}}$",labelpad=5)
    ax.set_ylim(0,.05)
    ax.set_box_aspect(1)
    zoom.set_ylim((.002,.0128) if p.name=="F1" else (.00035,.00212))
    zoom.tick_params(labelsize=8,pad=2)
    zoom.xaxis.set_major_locator(MultipleLocator(.010))
    zoom.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    zoom.set_xlabel(r"$n_s^{\mathrm{(proxy)}}$",fontsize=9,labelpad=3)
    zoom.set_ylabel(r"$r^{\mathrm{(proxy)}}$",fontsize=9,labelpad=3)
    zoom.yaxis.set_major_locator(MultipleLocator(.002 if p.name=="F1" else .0005))
    if p.name=="F2":
        zoom.yaxis.set_major_formatter(FormatStrFormatter("%.4f"))
    orbit_handles=[]
    for i,tr in enumerate(traces):
        mask=(tr["Nstar"]>=40)&(tr["Nstar"]<=80)&np.isfinite(tr["ns"])&(tr["ns"]>.9)
        ns=tr["ns"][mask]; rr=tr["r"][mask]
        ordering=np.argsort(ns)
        ns,rr=ns[ordering],rr[ordering]
        params=dict(lw=1.55,color=COLORS[i],ls=DASHES[i],alpha=.93,zorder=4)
        ax.plot(ns,rr,**params)
        zoom.plot(ns,rr,**params)
        orbit_handles.append(Line2D([],[],color=COLORS[i],lw=1.7,ls=DASHES[i],
                                    label=f"Orbit {i+1}"))
    for panel in (ax,zoom):
        panel.plot(ns60,r60,marker="o",markersize=6.8,mec="#202C34",
                   mfc="white",mew=1.3,zorder=9)
    zoom.annotate(r"$N_*=60$",(ns60,r60),xytext=(6,12),
                  textcoords="offset points",fontsize=8,color="#293640",zorder=10)
    leg=ax.legend(handles=orbit_handles,loc="upper right",bbox_to_anchor=(.99,.82),
           fontsize=8.4,ncol=2,frameon=False,handlelength=2.5,borderpad=.2,
           columnspacing=.7,labelspacing=.3)
    ax.add_artist(leg)
    bands=[
        Patch(facecolor="#BD9750",alpha=.45,label="ACT P-ACT-LB (2025)"),
        Patch(facecolor="#347D98",alpha=.45,label="Balkenhol CMB (2026)"),
        Line2D([],[],ls="--",lw=1.2,color="#8494A2",
               label=r"CMB + BK18: $r_{0.05}<0.034$")
    ]
    ax.legend(handles=bands,loc="upper left",fontsize=8,frameon=False,
        handlelength=1.5,borderpad=.15,labelspacing=.34,handletextpad=.5)
    fig.text(.16,.28,r"Detail: $r\ll 0.05$",ha="center",fontsize=9,color="#5C6670")
    FIGURES.mkdir(exist_ok=True,parents=True)
    dest=FIGURES/f"{p.name}_conditional_ns_vs_r_Planck_BK_paper_square.png"
    fig.savefig(dest,dpi=300,facecolor="white",bbox_inches="tight",pad_inches=.11)
    plt.close(fig)
    print(p.name,"Nstar=60:",ns60,r60,"figure:",dest)

if __name__=="__main__":
    for model in MODELS:
        plot(model)
