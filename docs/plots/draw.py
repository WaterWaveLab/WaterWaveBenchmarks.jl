# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Rebuild the book's illustrations and tables from the measured sweeps."""
import json
from collections import defaultdict
from style import docs, hs, np, plt, rows, save

tables = {}
def methods():
    table("ends", ["Wave","Half length","Relative tail"],
          ([name,number(length,".5g"),number(ratio)] for name,length,ratio in rows("ends")))
    table("padding", ["Example","Points","Cutoff","Factors","Fine points"], rows("padding"))
    table("elliptic", ["Bits","Updates","Terms","Quarter period","Defect"],
          ([bits,steps,n,(k if len(k)<20 else k[:18]+"…"),number(d)] for bits,steps,n,k,d in rows("elliptic")))
    table("velocity", ["Wave","Points","Low","High","Bound","Updates","Residual"],
          ([name,n,number(a,".4f"),number(b,".4f"),number(c,".3f"),steps,number(err)]
           for name,n,a,b,c,steps,err in rows("velocity")))
    table("scaling", ["Wave","Points","Nonfinite","Distance"],
          ([name,n,bad,number(e)] for name,n,bad,e in rows("scaling")))
    for key,value in zip(("aliasSea","aliasTrain","loose","tight"),rows("probes")[0]):
        tables[key] = dict(value=number(value), digits=0)
    for name,method,*_,price,edge in rows("crossings"):
        if name=="serre_cnoidal" and edge=="hit" and method in ("LawsonDP54()","ETDRK43()"):
            tables["calls"+method[:3]] = dict(value=float(price), digits=1)

def table(key, titles, records):
    tables[key] = dict(header=titles, digits=[0]*len(titles), rows=list(records))

def number(x, fmt=".3g"):
    return format(float(x),fmt) if x else "–"

def portraits():
    fields = defaultdict(list)
    for name, *q in rows("fields"):
        fields[name].append(list(map(float,q)))

    def panel(key, names, labels, description, limits=None, common=False):
        fig, axes = plt.subplots(len(names), 1, sharey=common,
            figsize=(hs.WIDTH,1.36*len(names)+.45), layout="constrained", squeeze=False)
        for ax,name,label in zip(axes[:,0],names,labels):
            x,a,t,b = np.array(fields.pop(name)).T
            ax.plot(x,a,color=hs.NAVY,lw=1.15)
            if t[0]:
                ax.plot(x,b,color=hs.WINE,lw=1.25,ls="--")
            ax.set_xlim(limits if limits else (x[0],x[-1]))
            ax.set_ylabel(label)
            ax.set_title(name,loc="left",size=10,pad=3)
            ax.set_title("Position  $x$",loc="right",size=9,pad=3)
            ax.tick_params(labelsize=9)
            ax.margins(y=.12)
        save(fig,key,description)
    panel("phase",["linear","plane_wave"],["$η$","Re $ψ$"],
          "Real fields of the two single frequencies at the initial and a later time.")
    panel("packets",["soliton","bound_state","breather"],[r"$|ψ\,|$"]*3,
          "Envelope magnitudes of a travelling pulse, a compressing pair and a periodic breather.")
    panel("trains",["steady_train","cnoidal","disturbed_train"],["$u$"]*3,
          "The stationary and moving trains and the initial condition with five perturbed harmonics.",common=True)
    panel("collision",["overtaking"],["$u$"],
          "Two separated solitary waves and their interaction at time two.",(-15,15))
    panel("viscous",["viscous_bore","carried_bore","falling_film"],["$u$"]*3,
          "Bores at rest and in a unit current, then the initial thickness disturbance on the film.")
    panel("seas",["turbulence","damped_turbulence"],[r"$|ψ\,|$"]*2,
          "Both calculations start from the same random sea.",common=True)
    panel("developed",["focusing_sea","defocusing_sea"],[r"$|ψ\,|$"]*2,
          "Two initial fields after long preparation with forcing and damping, shown on one scale.",common=True)
    panel("depth",["serre_solitary","serre_cnoidal"],["$η$"]*2,
          "Surface elevation above a horizontal bed for a solitary wave and a periodic wave.")
    assert not fields

def trials():
    data = defaultdict(list)
    for w,m,t,e,c,fail,p,edge in rows("crossings"):
        if fail != "evaluation budget exhausted" and p:
            data[w,m].append((float(t),float(e),int(c),float(p),edge))
    # Choose a reversal with large margins in both directions. Each curve must
    # have a real bracket and both runs must use the same tolerance.
    common=defaultdict(list)
    for (w,m),runs in data.items():
        if len(m)>22 or {r[4] for r in runs} != {"","miss","hit"}:
            continue
        miss,hit=[next(r for r in runs if r[4]==key) for key in ("miss","hit")]
        if not (np.isfinite(miss[1]) and miss[1]>1e-6>hit[1]>0 and 0<miss[2]<hit[2]):
            continue
        for t,e,c,p,_ in runs:
            if t in (1e-4,1e-5,1e-6) and np.isfinite(e):
                common[w,t].append((m,e,c,p))
    choices = [(min(d/c,p/q),w,t,a,b) for (w,t),items in common.items()
               for a,e,c,p in items for b,f,d,q in items
               if c<d and p>q and e>1e-6>f and c>0]
    if not choices:
        raise ValueError("No reversal with a shared tolerance. Inspect the new results before using the opening example.")
    _,w,t,a,b = max(choices)
    fair,brackets=[],[]
    fig,axes=plt.subplots(1,2,figsize=(hs.WIDTH,2.85),layout="constrained")
    for j,m in enumerate((a,b)):
        runs=data[w,m]
        trial = next(r for r in runs if r[0]==t)
        _,e,c,p,_=trial
        lo,hi=[next(r for r in runs if r[4]==key) for key in ("miss","hit")]
        label="AB"[j]
        fair.append([label,m,number(t),c,number(e),round(p)])
        brackets.append([label,number(lo[1],".5g"),lo[2],number(hi[1],".5g"),hi[2],number(p,".2f")])
        for ax,i,target,y in zip(axes,[0,1],[t,1e-6],[c,p]):
            x,calls=zip(*[(r[i],r[2]) for r in runs if 0<r[i]<np.inf and r[2]>0])
            ax.loglog(x,calls,**hs.series(j),lw=1.2,markersize=3.8,label=label+"   "+m)
            ax.scatter(target,y,s=38,color=[hs.NAVY,hs.WINE][j],zorder=4)
    for ax,title,goal in zip(axes,["Local tolerance","Final relative error"],[t,1e-6]):
        ax.axvline(goal,ls=":",color=hs.INK,lw=.9)
        ax.set_xlabel(title)
        ax.invert_xaxis()
    axes[0].set_ylabel("Nonlinear calls")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="outside upper center",ncol=2)
    save(fig,"switch","The same two sweeps on "+w+" against tolerance and achieved error. Solid markers identify the two comparisons.")
    table("fair",["Key","Method","Tolerance","Calls","Error","Calls at 10⁻⁶"],fair)
    table("bracket",["Key","Miss","Calls","Hit","Calls","Estimate"],brackets)
    tables["wave"]=dict(value=w,digits=0)

    fair_wave=w
    # Prefer a return above the target, then any reversal of error.
    choices=[]
    for (w,m),runs in data.items():
        for i,(r,s) in enumerate(zip(runs,runs[1:])):
            edges={a[4] for a in runs[max(0,i-2):i+5]}
            if len(m)<24 and {"miss","hit"}<=edges and 0<r[1]<s[1]<np.inf and s[2]>0 and s[0]<r[0]:
                choices.append((r[1]<=1e-6<s[1],s[1]/r[1],w,m,i))
    if choices:
        _,_,w,m,i=max(choices)
    else:
        w,m=fair_wave,fair[0][1]
        i=next(k for k,r in enumerate(data[w,m]) if r[4]=="miss")
    runs=data[w,m]
    tables["case"]=dict(value=m+" on "+w,digits=0)
    table("turn",["Setting","Final error","Calls","At 10⁻⁶","Bracket"],
          ([number(t,".5g"),number(e,".5g"),c,"hit" if e<=1e-6 else "miss",edge or "–"]
           for t,e,c,p,edge in runs[max(0,i-2):i+5]))

def rankings():
    table("checks",["Wave","Points","Second run","Formula"],
          ([w,n,number(e),number(d)] for w,n,e,d in rows("checks")))
    table("scores",["Method","Mean","Worst","Wave","Omit","Time"],
          ([m,number(a,".4g"),number(b,".4g"),w,number(o,".4g"),number(t,".4g")]
           for m,a,b,w,t,o in rows("scores")))
    table("long",["Method","Tolerance","Calls","Error","Shape"],
          ([m,number(t),int(c),number(e),number(s)] for m,t,c,e,s in rows("long")))
    bymethod=defaultdict(dict)
    for w,n,m,p in rows("refinement"):
        bymethod[m][w,n]=round(float(p))
    table("grids",["Method","Travelling 65","129","257","Disturbed 65","129","257"],
          ([m]+[r[w,n] for w in ("cnoidal","disturbed_train") for n in ("65","129","257")]
           for m,r in sorted(bymethod.items()) if len(r)==6))
    table("groups",["Family","Method","Mean","Worst","Wave"],
          ([f,m,number(a,".4g"),number(b,".4g"),w] for f,m,a,b,w in rows("families")))

def overtaking():
    """One solitary wave of the first solver overtakes another and a small train stays behind."""
    x,start,finish = np.array([list(map(float,r)) for r in rows("overtaking")]).T
    fig,axes = plt.subplots(2,1,sharex=True,figsize=(hs.WIDTH,3.3),layout="constrained")
    axes[0].plot(x,start,color=hs.WINE,lw=1.25,ls="--")
    axes[0].plot(x,finish,color=hs.NAVY,lw=1.15)
    axes[0].set_title("Surface elevation  $η$  in metres",loc="left",size=10,pad=3)
    axes[1].plot(x,1e3*finish,color=hs.NAVY,lw=1.15)
    axes[1].set_ylim(-.1,.1)
    axes[1].set_title("The same after 235 s, in millimetres",loc="left",size=10,pad=3)
    axes[1].set_xlabel("Position  $x$  in metres")
    for ax in axes:
        ax.set_xlim(0,900)
        ax.tick_params(labelsize=9)
    save(fig,"overtaken","Two solitary waves before and after one overtakes the other, and the small train behind them.")
    # The shift is measured from where the crest would be without the encounter.
    def shift(a,origin):
        alone = origin+235*np.sqrt(9.80665*2)*(1+a/4)
        near = np.abs((x-alone+450)%900-450)<20
        i = np.flatnonzero(near)[np.argmax(finish[near])]
        p,q,r = finish[i-1:i+2]
        crest = x[i]+(x[1]-x[0])*(p-r)/(2*(p-2*q+r))
        return (crest-alone+450)%900-450
    tables["ahead"]=dict(value=shift(1.,100),digits=1)
    tables["behind"]=dict(value=-shift(.2,180),digits=1)

def analytical_and_solvers():
    # 1. Closed basins figure (V-basin modes + rectangular tank modes)
    b_series = defaultdict(list)
    for s, x, y in rows("analytical_basins"):
        b_series[s].append((float(x), float(y)))
    xvb, yvb = np.array(b_series["vbed"]).T
    xvr, yvr = np.array(b_series["vrock"]).T
    xvs, yvs = np.array(b_series["vsym"]).T
    xr1, yr1 = np.array(b_series["rm1"]).T
    xr2, yr2 = np.array(b_series["rm2"]).T

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.55), layout="constrained")
    axes[0].fill_between(xvb, -1.06, yvb, color=hs.SAND, zorder=0)
    axes[0].plot(xvb, yvb, color=hs.INK, lw=1.15, label="Rigid walls")
    axes[0].plot(xvr, yvr, color=hs.NAVY, lw=1.25, label="Rocking / Mode 1")
    axes[0].plot(xvs, yvs, color=hs.WINE, lw=1.25, ls="--", label="Symmetric / Mode 2")
    axes[0].plot([-1.0, 1.0], [0.0, 0.0], color=hs.MIST, lw=0.85, ls=":")
    axes[0].set_xlim(-1.18, 1.18)
    axes[0].set_ylim(-1.06, 0.20)
    axes[0].set_xlabel("Position  $x$  in metres")
    axes[0].set_ylabel("Vertical coordinate  $z$  in metres")
    axes[0].set_title("(a)  45° V-shaped basin", loc="left", size=10, pad=3)

    axes[1].fill_between([0.0, 2 * np.pi], -1.06, -1.0, color=hs.SAND, zorder=0)
    axes[1].plot([0.0, 0.0, 2 * np.pi, 2 * np.pi], [0.18, -1.0, -1.0, 0.18],
                 color=hs.INK, lw=1.15)
    axes[1].plot(xr1, yr1, color=hs.NAVY, lw=1.25)
    axes[1].plot(xr2, yr2, color=hs.WINE, lw=1.25, ls="--")
    axes[1].plot([0.0, 2 * np.pi], [0.0, 0.0], color=hs.MIST, lw=0.85, ls=":")
    axes[1].set_xlim(-0.25, 2 * np.pi + 0.25)
    axes[1].set_ylim(-1.06, 0.20)
    axes[1].set_xlabel("Position  $x$  in metres")
    axes[1].set_title("(b)  Rectangular tank", loc="left", size=10, pad=3)
    for ax in axes:
        ax.tick_params(labelsize=9)
    h0, l0 = axes[0].get_legend_handles_labels()
    fig.legend(h0[1:], l0[1:], loc="outside upper center", ncol=2)
    save(fig, "basins",
         "Exact standing linear modes at peak potential energy in a 45-degree V-shaped basin and a rectangular tank.")

    # 2. Moving shorelines figure (Carrier-Greenspan beach + Thacker planar canal)
    by_series = defaultdict(list)
    for s, x, y, bed in rows("analytical_runup"):
        by_series[s].append((float(x), float(y), float(bed)))
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.55), layout="constrained")
    x_bed = np.linspace(-0.35, 1.8, 120)
    axes[0].fill_between(x_bed, -1.8, -x_bed, color=hs.SAND, zorder=0)
    axes[0].plot(x_bed, -x_bed, color=hs.INK, lw=1.05)
    for key, col, ls, lbl in (("cg_up", hs.NAVY, "-", "Run-up (a) / t = 0 (b)"),
                              ("cg_down", hs.WINE, "--", "Run-down (a) / t = T/2 (b)")):
        x, y, _ = np.array(by_series[key]).T
        axes[0].plot(x, y, color=col, lw=1.25, ls=ls, label=lbl)
        axes[0].scatter([x[0]], [y[0]], s=28, facecolor="white", edgecolor=col, lw=1.2, zorder=4)
    axes[0].set_xlim(-0.3, 1.6)
    axes[0].set_ylim(-0.6, 0.35)
    axes[0].set_xlabel("Seaward position  $x$")
    axes[0].set_ylabel("Surface elevation  $η$")
    axes[0].set_title("(a)  Carrier–Greenspan beach", loc="left", size=10, pad=3)

    xt_bed = np.linspace(-13.5, 13.5, 200)
    yt_bed = -(1.0 - (xt_bed / 10.0) ** 2)
    axes[1].fill_between(xt_bed, -1.15, yt_bed, color=hs.SAND, zorder=0)
    axes[1].plot(xt_bed, yt_bed, color=hs.INK, lw=1.05)
    for key, col, ls in (("thacker_0", hs.NAVY, "-"), ("thacker_half", hs.WINE, "--")):
        x, y, _ = np.array(by_series[key]).T
        axes[1].plot(x, y, color=col, lw=1.25, ls=ls)
        axes[1].scatter([x[0], x[-1]], [y[0], y[-1]], s=24, facecolor="white", edgecolor=col, lw=1.2, zorder=4)
    axes[1].set_xlim(-13.5, 13.5)
    axes[1].set_ylim(-1.15, 0.85)
    axes[1].set_xlabel("Position  $x$  in metres")
    axes[1].set_ylabel("Elevation  $η$  (m)")
    axes[1].set_title("(b)  Thacker parabolic canal", loc="left", size=10, pad=3)
    for ax in axes:
        ax.tick_params(labelsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=2)
    save(fig, "runup",
         "Exact nonlinear moving-shoreline profiles on a plane beach (Carrier-Greenspan) and in a parabolic canal (Thacker).")

    # 3. Shallow-water benchmarks (Dam-breaks, MSV steep bed, iSGN solitary)
    by_p = defaultdict(list)
    for p, x, a, b, bed in rows("analytical_shallow"):
        by_p[p].append((float(x), float(a), float(b), float(bed)))
    fig, axes = plt.subplots(3, 1, figsize=(hs.WIDTH, 4.65), layout="constrained")
    xd, rit, stk, _ = np.array(by_p["dambreak"]).T
    axes[0].plot(xd, rit, color=hs.NAVY, lw=1.25, label="Ritter (dry bed)")
    axes[0].plot(xd, stk, color=hs.WINE, lw=1.25, ls="--", label="Stoker (wet bed, $h_R = 0.5$ m)")
    axes[0].set_xlim(xd[0], xd[-1])
    axes[0].set_ylabel("Depth  $H$  (m)")
    axes[0].set_title("(a)  Dam-break profiles at $t = 1$ s", loc="left", size=10, pad=3)
    axes[0].legend(loc="upper right", fontsize=8.5)

    xm, sup, sub, bedm = np.array(by_p["msv"]).T
    axes[1].fill_between(xm, -1.08, bedm, color=hs.SAND, zorder=0)
    axes[1].plot(xm, bedm, color=hs.INK, lw=1.05)
    axes[1].plot(xm, sup, color=hs.NAVY, lw=1.25, label="Supercritical ($\\mathrm{Fr} = 2$)")
    axes[1].plot(xm, sub, color=hs.WINE, lw=1.25, ls="--", label="Subcritical ($\\mathrm{Fr} = 0.2$)")
    axes[1].set_xlim(xm[0], xm[-1])
    axes[1].set_ylim(-1.08, 0.72)
    axes[1].set_ylabel("Level  $z$  (m)")
    axes[1].set_title("(b)  Modified Saint-Venant steady flow over a bump", loc="left", size=10, pad=3)
    axes[1].legend(loc="upper right", fontsize=8.5)

    xi, s0, sopt, _ = np.array(by_p["isgn"]).T
    axes[2].plot(xi, s0, color=hs.NAVY, lw=1.25, label="Classical Serre ($\\beta = 0$)")
    axes[2].plot(xi, sopt, color=hs.WINE, lw=1.25, ls="--", label="Improved dispersion ($\\beta = 2/15$)")
    axes[2].set_xlim(xi[0], xi[-1])
    axes[2].set_ylabel("Elevation  $η$  (m)")
    axes[2].set_xlabel("Horizontal coordinate  $x$  in metres")
    axes[2].set_title("(c)  Improved Serre–Green–Naghdi solitary wave ($a/d = 0.5$)", loc="left", size=10, pad=3)
    axes[2].legend(loc="upper right", fontsize=8.5)
    for ax in axes:
        ax.tick_params(labelsize=9)
    save(fig, "shallow",
         "Dam-break profiles (Ritter and Stoker), steep-bed modified Saint-Venant steady flow, and improved-dispersion Serre solitary waves.")

    # 4. Solver-agnostic work-precision and time-reversal comparison
    sw = defaultdict(list)
    sw_price = {}
    for m, s, err, cost, price in rows("solver_sweep"):
        sw[m].append((int(s), float(err), float(cost)))
        if price:
            sw_price[m] = float(price)
    rv = defaultdict(list)
    for m, dur, ret, drift in rows("reversal_sweep"):
        rv[m].append((float(dur), float(ret), float(drift)))
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout="constrained")
    for j, m in enumerate(("Fourier spectral", "2nd-order FD")):
        pts = sw[m]
        errs = [p[1] for p in pts]
        costs = [p[2] for p in pts]
        axes[0].loglog(errs, costs, **hs.series(j), lw=1.25, markersize=4.0, label=m)
        if m in sw_price:
            axes[0].scatter([1e-3], [sw_price[m]], s=38, color=[hs.NAVY, hs.WINE][j], zorder=4)
    axes[0].axvline(1e-3, ls=":", color=hs.INK, lw=0.9)
    axes[0].invert_xaxis()
    axes[0].set_xlim(2.5e-1, 1.5e-7)
    axes[0].set_xlabel("Final relative error")
    axes[0].set_ylabel("Work  (stages × grid points)")
    axes[0].set_title("(a)  BBM solitary wave", loc="left", size=10, pad=3)
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.64, 0.96), fontsize=8.5)

    for j, m in enumerate(("Implicit midpoint", "Explicit Euler")):
        pts = rv[m]
        durs = [p[0] for p in pts]
        rets = [max(p[1], 1e-16) for p in pts]
        axes[1].semilogy(durs, rets, **hs.series(j), lw=1.25, markersize=4.0, label=m)
    axes[1].set_xlabel("Half-trip duration  $T$  in seconds")
    axes[1].set_ylabel("Return relative error")
    axes[1].set_title("(b)  Time-reversal symmetry", loc="left", size=10, pad=3)
    axes[1].legend(loc="center right", fontsize=8.5)
    for ax in axes:
        ax.tick_params(labelsize=9)
    save(fig, "solvers",
         "Work-precision comparison of spectral and finite-difference BBM solvers alongside long-horizon time-reversal symmetry.")

    # 5. Tutorial 2 figure: finite-volume Stoker bore profile and two-case work-precision
    xt_p, hex_p, hrus_p, hmh_p = np.array(
        [list(map(float, r)) for r in rows("tut_shallow_profiles")]
    ).T
    twp = defaultdict(list)
    tprices = {}
    for case, method, grid, err, cost, price in rows("tut_shallow_work"):
        twp[(case, method)].append((int(grid), float(err), float(cost)))
        tprices[(case, method)] = float(price)

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout="constrained")
    axes[0].plot(xt_p, hex_p, color=hs.INK, lw=1.15, ls=":", label="Exact Stoker")
    axes[0].plot(xt_p, hrus_p, color=hs.WINE, lw=1.25, ls="--", label="Rusanov (1st order)")
    axes[0].plot(xt_p, hmh_p, color=hs.NAVY, lw=1.25, ls="-", label="MUSCL–Hancock (2nd order)")
    axes[0].set_xlim(-6.5, 6.5)
    axes[0].set_ylim(0.35, 2.15)
    axes[0].set_xlabel("Position  $x$  in metres")
    axes[0].set_ylabel("Water depth  $H$  in metres")
    axes[0].set_title("(a)  Stoker dam-break ($N = 160$, $t = 1$ s)", loc="left", size=10, pad=3)

    for j, (method, col, mk) in enumerate((
        ("MUSCL-Hancock", hs.NAVY, "o"),
        ("Rusanov", hs.WINE, "s"),
    )):
        pts_d = twp[("stoker_dambreak", method)]
        pts_t = twp[("thacker_planar", method)]
        axes[1].loglog([p[1] for p in pts_d], [p[2] for p in pts_d],
                       color=col, lw=1.25, ls="-" if j == 0 else "--",
                       marker=mk, markerfacecolor="white", markersize=4.2)
        axes[1].loglog([p[1] for p in pts_t], [p[2] for p in pts_t],
                       color=col, lw=1.05, ls="-." if j == 0 else ":",
                       marker=mk, markerfacecolor="white", markersize=3.8, alpha=0.88)
        axes[1].scatter([0.02], [tprices[("stoker_dambreak", method)]],
                        s=34, color=col, marker=mk, zorder=5)
        axes[1].scatter([0.02], [tprices[("thacker_planar", method)]],
                        s=34, color=col, marker="D", zorder=5)
    axes[1].axvline(0.02, ls=":", color=hs.SLATE, lw=0.9)
    axes[1].text(7.5e-2, 1.3e5, "Stoker", color=hs.SLATE, fontsize=8.5, ha="left")
    axes[1].text(1.8e-3, 2.2e3, "Thacker", color=hs.SLATE, fontsize=8.5, ha="left")
    axes[1].invert_xaxis()
    axes[1].set_xlim(9e-2, 2e-4)
    axes[1].set_ylim(6e2, 3.2e5)
    axes[1].set_xlabel("Relative depth error")
    axes[1].set_ylabel("Work  (flux sweeps × cells)")
    axes[1].set_title("(b)  Work-precision (Stoker & Thacker)", loc="left", size=10, pad=3)
    axes[1].grid(True, which="major", color=hs.MIST, lw=0.4, alpha=0.6)
    for ax in axes:
        ax.tick_params(labelsize=9)
    h_t, l_t = axes[0].get_legend_handles_labels()
    fig.legend(h_t, l_t, loc="outside upper center", ncol=3, fontsize=8.5)
    save(fig, "tut_shallow",
         "First-order Rusanov and second-order MUSCL-Hancock finite-volume profiles on Stoker's dam-break alongside work-precision curves on Stoker and Thacker benchmarks.")

    # Export measured tables for numbers.json
    table("solver_prices", ["Method", "Grid", "Relative error", "Work"],
          ([m, str(s), number(err), str(round(cost))]
           for m in ("Fourier spectral", "2nd-order FD")
           for s, err, cost in sw[m] if s in (64, 256, 1024)))
    table("atlas_sample", ["Benchmark", "Coordinates", "Field", "25-digit reference value"],
          ([c, coord, fld, val] for c, coord, fld, val in rows("atlas_sample")))
    tables["bbmSpecWork"] = dict(value=round(sw_price["Fourier spectral"]), digits=0)
    tables["bbmFdWork"] = dict(value=round(sw_price["2nd-order FD"]), digits=0)
    tables["tutMusclStoker"] = dict(value=round(tprices[("stoker_dambreak", "MUSCL-Hancock")]), digits=0)
    tables["tutRusStoker"] = dict(value=round(tprices[("stoker_dambreak", "Rusanov")]), digits=0)
    tables["tutMusclThacker"] = dict(value=round(tprices[("thacker_planar", "MUSCL-Hancock")]), digits=0)
    tables["tutRusThacker"] = dict(value=round(tprices[("thacker_planar", "Rusanov")]), digits=0)

portraits()
trials()
rankings()
methods()
overtaking()
analytical_and_solvers()
(docs/"numbers.json").write_text(json.dumps(tables,ensure_ascii=False,indent=2)+"\n")
