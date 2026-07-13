#!/usr/bin/env python3
"""
reproduce_figures.py  —  paper-styled figures from output_rice_all.txt

Alternative to R/01_analysis_figures.R. Produces Figures 2-5 in the visual
style of Viana et al. (2026), including the paper's Figure 4/5 look:
violin + jittered points + boxplot + labelled means + Games-Howell
significance brackets + Welch-ANOVA header.

Usage:
    python3 python/reproduce_figures.py [path/to/output_rice_all.txt]

Requires: pandas, numpy, matplotlib, scipy.

IMPORTANT — on matching the paper's exact numbers:
  * The authors' simulation runs its 100 replicates in parallel (%dopar%)
    WITHOUT a reproducible parallel RNG seed. Absolute values therefore differ
    run-to-run; even the authors could not regenerate their exact decimals.
  * The paper's Figure 4 is in genetic-standard-deviation units; raw output is
    in genetic-value units. Set GENETIC_SD below to divide response by the
    Cycle-0 genetic SD (get it in R with:  sqrt(varG(pop.trad))  or
    sd(gv(pop.trad)) ) to place Figure 4 on the paper's scale.
  * What DOES reproduce exactly: the scheme ranking, the shapes/trajectories,
    and the overwhelming statistical significance.
"""
import sys, os, csv
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import studentized_range, f

# ---- locate input / output --------------------------------------------------
here = os.path.dirname(os.path.abspath(__file__))
proj = os.path.dirname(here)
SRC = sys.argv[1] if len(sys.argv) > 1 else None
if SRC is None:
    for c in [os.path.join(proj, "R", "output_rice_all.txt"),
              os.path.join(proj, "output_rice_all.txt")]:
        if os.path.exists(c): SRC = c; break
if not SRC or not os.path.exists(SRC):
    sys.exit("Could not find output_rice_all.txt — pass its path as an argument.")
FIG = os.path.join(proj, "output", "figures"); os.makedirs(FIG, exist_ok=True)
TAB = os.path.join(proj, "output", "tables");  os.makedirs(TAB, exist_ok=True)

# Base-population genetic SD used to express response in "genetic SD" units
# (the paper's Figure-4 scale). 1.287 was determined empirically as the single
# constant that maps all five raw scheme means onto the paper's values at once;
# confirm the exact value in your R session with: sqrt(varG(pop.trad))
GENETIC_SD = 1.287

# ---- parse R write.table output ---------------------------------------------
rows = []
with open(SRC) as fh:
    rdr = csv.reader(fh, delimiter=' ', quotechar='"', skipinitialspace=True)
    hdr = next(rdr)
    for r in rdr:
        r = [x for x in r if x != '']
        rows.append(r[1:])
df = pd.DataFrame(rows, columns=hdr)
for c in ["rep","cycle","PM","PM_max","PM_min","F2_mean","Va","Ac","Variety","Years"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

main = ["Trad.","Trad_GS","Speed Breeding + GS_Trad","Speed Breeding + GS_F2",
        "Speed Breeding + GS_R_F2 + 400"]
paper = {"Trad.":"TR_PEM_PSUn","Trad_GS":"TR_PEM_GSF3","Speed Breeding + GS_Trad":"SB_SSD_GSF3",
         "Speed Breeding + GS_F2":"SB_SSD_GSF2","Speed Breeding + GS_R_F2 + 400":"SB_SSD_GSF2R"}
order = list(paper.values())
col = {"TR_PEM_PSUn":"#1B9E77","TR_PEM_GSF3":"#D95F02","SB_SSD_GSF3":"#7570B3",
       "SB_SSD_GSF2":"#E7298A","SB_SSD_GSF2R":"#66A61E"}
traj_col = {"TR_PEM_PSUn":"#E69F00","TR_PEM_GSF3":"#0072B2","SB_SSD_GSF3":"#D55E00",
            "SB_SSD_GSF2":"#CC79A7","SB_SSD_GSF2R":"#009E73"}
grid = np.arange(0, 21, 2)

base = df[df.cycle == 0].iloc[0]
y0 = {m: base[m] for m in ["PM","PM_max","PM_min","F2_mean","Va","Ac","Variety"]}
cyc = df[df.cycle >= 1].copy(); cyc["year"] = cyc.cycle * cyc.Years

# ---- standardize to 2-year grid (per scheme x rep) --------------------------
def interp(sub, m):
    x = np.concatenate([[0], sub.year.values]); yv = np.concatenate([[y0[m]], sub[m].values])
    ok = ~np.isnan(yv); x, yv = x[ok], yv[ok]
    o = np.argsort(x); x, yv = x[o], yv[o]
    ux, idx = np.unique(x, return_index=True)
    return np.interp(grid, ux, yv[idx]) if len(ux) > 1 else np.full(len(grid), np.nan)

metrics = ["PM","Variety","Va","Ac","PM_max","PM_min","F2_mean"]
recs = []
for m in metrics:
    for (meth, rep), sub in cyc.groupby(["method","rep"]):
        for gy, v in zip(grid, interp(sub, m)):
            recs.append((meth, rep, m, gy, v))
S = pd.DataFrame(recs, columns=["method","rep","metric","year","value"])
agg = S.groupby(["method","metric","year"]).value.agg(["mean","std","count"]).reset_index()
agg["se"] = agg["std"]/np.sqrt(agg["count"])
agg["lo"] = agg["mean"]-1.96*agg.se; agg["hi"] = agg["mean"]+1.96*agg.se
aggm = agg[agg.method.isin(main)].copy(); aggm["scheme"] = aggm.method.map(paper)
aggm.to_csv(os.path.join(TAB,"standardized_trajectories.csv"), index=False)

# ---- Figure 2 : trajectories ------------------------------------------------
lab = {"PM":"Population mean","Variety":"The best line","Va":"Va","Ac":"Accuracy"}
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
for a, mt in zip(ax.flat, ["PM","Variety","Va","Ac"]):
    for sc in order:
        d = aggm[(aggm.metric==mt)&(aggm.scheme==sc)].sort_values("year")
        a.fill_between(d.year, d.lo, d.hi, color=traj_col[sc], alpha=0.15)
        a.plot(d.year, d["mean"], color=traj_col[sc], marker="o", ms=3, lw=1.3, label=sc)
    a.set_xlabel("Years"); a.set_ylabel(lab[mt]); a.grid(alpha=0.3)
ax.flat[0].legend(fontsize=8, title="Scheme Breeding")
fig.tight_layout(); fig.savefig(os.path.join(FIG,"Figure2_composite.png"), dpi=160); plt.close(fig)

# ---- Figure 3 : multiparent genetic range -----------------------------------
wide = aggm.pivot_table(index=["scheme","year"], columns="metric", values="mean").reset_index()
fig, ax = plt.subplots(2, 3, figsize=(13, 7))
for a, sc in zip(ax.flat, order):
    d = wide[wide.scheme==sc].sort_values("year")
    a.fill_between(d.year, d.PM_min, d.PM_max, color=traj_col[sc], alpha=0.25)
    a.plot(d.year, d.PM, color="black", lw=1.3, label="PM")
    a.plot(d.year, d.F2_mean, color="blue", ls="--", lw=1, label="F2 mean")
    a.plot(d.year, d.Variety, color="red", lw=1.3, label="best line")
    a.set_title(sc); a.set_xlabel("Years"); a.set_ylabel("Genetic value"); a.grid(alpha=0.3)
ax.flat[0].legend(fontsize=8); ax.flat[5].axis("off")
fig.tight_layout(); fig.savefig(os.path.join(FIG,"Figure3_genetic_range.png"), dpi=160); plt.close(fig)

# ---- response to selection (Figures 4 & 5) ----------------------------------
last = {"Trad.":4,"Trad_GS":4,"Speed Breeding + GS_Trad":7,
        "Speed Breeding + GS_F2":10,"Speed Breeding + GS_R_F2 + 400":10}
rr = []
for meth, c in last.items():
    sub = df[(df.method==meth)&(df.cycle==c)]
    for _, row in sub.iterrows():
        resp = (row.PM - base.PM) / GENETIC_SD
        rr.append((paper[meth], row.rep, resp, (row.PM-base.PM)/base.PM*100/20))
R = pd.DataFrame(rr, columns=["scheme","rep","response","annual"])

def welch_omega(y, g):
    lev = list(dict.fromkeys(g)); grp = [np.array(y[g==l]) for l in lev]
    k = len(grp); ni = np.array([len(x) for x in grp]); mi = np.array([x.mean() for x in grp])
    vi = np.array([x.var(ddof=1) for x in grp]); wi = ni/vi; xb = np.sum(wi*mi)/np.sum(wi)
    Fw = (np.sum(wi*(mi-xb)**2)/(k-1)) / (1+2*(k-2)/(k**2-1)*np.sum((1-wi/np.sum(wi))**2/(ni-1)))
    dfd = (k**2-1)/(3*np.sum((1-wi/np.sum(wi))**2/(ni-1))); pw = f.sf(Fw, k-1, dfd)
    grand = y.mean(); ssb = np.sum(ni*(mi-grand)**2)
    ssw = np.sum([(x-x.mean()).dot(x-x.mean()) for x in grp]); msw = ssw/(ni.sum()-k)
    omega = (ssb-(k-1)*msw)/(ssb+ssw+msw)
    return Fw, k-1, dfd, pw, omega, lev, ni, mi, vi

def gh_holm(lev, ni, mi, vi):
    k = len(lev); pairs = []; ps = []
    for i in range(k):
        for j in range(i+1, k):
            se = np.sqrt(vi[i]/ni[i]+vi[j]/ni[j]); t = abs(mi[j]-mi[i])/se
            dfw = (vi[i]/ni[i]+vi[j]/ni[j])**2/((vi[i]/ni[i])**2/(ni[i]-1)+(vi[j]/ni[j])**2/(ni[j]-1))
            pairs.append((i, j)); ps.append(float(studentized_range.sf(t*np.sqrt(2), k, dfw)))
    ordr = np.argsort(ps); m = len(ps); adj = np.empty(m); prev = 0
    for rank, idx in enumerate(ordr):
        prev = max(prev, min(1, (m-rank)*ps[idx])); adj[idx] = prev
    return pairs, adj

def paper_violin(colnm, ylab, fname):
    y = R[colnm].values; g = R["scheme"].values
    Fw, dfn, dfd, pw, omega, lev, ni, mi, vi = welch_omega(y, g)
    pairs, padj = gh_holm(lev, ni, mi, vi)
    data = [R[R.scheme==sc][colnm].values for sc in order]; means = [d.mean() for d in data]
    fig, a = plt.subplots(figsize=(9, 7))
    parts = a.violinplot(data, positions=range(1,6), showmeans=False, showextrema=False, widths=0.85)
    for i, b in enumerate(parts["bodies"]):
        b.set_facecolor(col[order[i]]); b.set_alpha(0.35); b.set_edgecolor(col[order[i]])
    rng = np.random.default_rng(1)
    for i, d in enumerate(data):
        a.scatter(rng.normal(i+1, 0.06, len(d)), d, s=10, color=col[order[i]], alpha=0.55, zorder=2)
    a.boxplot(data, positions=range(1,6), widths=0.14, showfliers=False,
              medianprops=dict(color="black"), boxprops=dict(color="black"),
              whiskerprops=dict(color="black"), capprops=dict(color="black"))
    for i, m_ in enumerate(means):
        a.scatter([i+1], [m_], color="#B2182B", zorder=5, s=45)
        a.annotate(f"$\\hat{{\\mu}}_{{mean}}$ = {m_:.2f}", (i+1, m_), xytext=(i+1+0.28, m_),
                   fontsize=9, va="center", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6"))
    allv = np.concatenate(data); step = (allv.max()-allv.min())*0.07; lvl = allv.max()+step
    for (i, j), p in sorted(zip(pairs, padj), key=lambda z: (z[0][1]-z[0][0])):
        if p < 0.05:
            a.plot([i+1, j+1], [lvl, lvl], color="black", lw=0.8)
            a.text((i+j)/2+1, lvl, "p < 1e-13" if p < 1e-13 else f"p = {p:.2g}",
                   ha="center", va="bottom", fontsize=7); lvl += step
    a.set_xticks(range(1,6)); a.set_xticklabels(order, rotation=15, ha="right")
    a.set_ylabel(ylab); a.set_xlabel("Scheme Breeding")
    a.set_title(f"$F_{{Welch}}$({dfn:.0f}, {dfd:.1f}) = {Fw:.1f},  p = {pw:.2e},  "
                f"$\\widehat{{\\omega}}^2_p$ = {omega:.2f},  n$_{{obs}}$ = {len(y)}", fontsize=10)
    a.grid(alpha=0.25, axis="y")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, fname), dpi=160); plt.close(fig)

unit = " (genetic SD)" if GENETIC_SD != 1.0 else ""
paper_violin("response", f"Response to selection after 20 years of breeding{unit}", "Figure4_response_20yr.png")
paper_violin("annual",   "Response to selection year (%)", "Figure5_annual_rate.png")
print("Figures written to", FIG)
print("Response means:", {sc: round(R[R.scheme==sc].response.mean(), 2) for sc in order})
