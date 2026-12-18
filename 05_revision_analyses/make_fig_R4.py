"""Figure R4 - cross-experiment replication across independent blast exposures.

The within-exp2 permutation tests cannot support a causal claim, because all 32
blast organoids were exposed in one session (FACTS F9 / F12.2). What can support
it is agreement between INDEPENDENT exposures. This figure shows what that
agreement is and is not. All of FACTS F15.

(a) Transfer AUC matrix: direction trained on one dataset, applied to another.
(b) The four matched-timepoint exp1<->exp2 transfers against their correct null
    (training labels permuted and the direction refitted), which is wide because
    the training sets are small and high-dimensional.
(c) The NEGATIVE result: the mean sham->blast difference spectra do not align
    between independent exposures.

Run:  python3 xexp_permtest.py  (once, slow), then python3 make_fig_R4.py
"""
import os, sys, itertools, json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rc_style as R
import rev_paths
R.use_style()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xexp_load as L
from sklearn.pipeline import make_pipeline
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.metrics import roc_auc_score

NPERM_C = 5000   # NPERM_B comes from xexp_perm.json
SHORT = {"exp1_2h": "exp1\n2 h", "exp1_24h": "exp1\n24 h", "exp2_2h": "exp2\n2 h",
         "exp2_24h": "exp2\n24 h", "exp3_3H": "exp3\n3 h", "exp3_6H": "exp3\n6 h"}
DS = L.DATASETS

D = {}
for n in DS:
    X, y, w, _ = L.load(n)
    D[n] = dict(X=X, y=y, Z=(X - X.mean(0)) / (X.std(0) + 1e-12))
    print("loaded", n, X.shape)

def fit(a, yy=None):
    return make_pipeline(PCA(20, random_state=0), LDA()).fit(
        D[a]["Z"], D[a]["y"] if yy is None else yy)

def transfer(a, b, yy=None):
    return roc_auc_score(D[b]["y"], fit(a, yy).decision_function(D[b]["Z"]))

indep = lambda a, b: a.split("_")[0] != b.split("_")[0]
matched = lambda a, b: a.split("_")[1].rstrip("hH") == b.split("_")[1].rstrip("hH")

# ---------------------------------------------------------------- panel a
M = np.full((len(DS), len(DS)), np.nan)
for i, a in enumerate(DS):
    for j, b in enumerate(DS):
        if a != b:
            M[i, j] = transfer(a, b)
print("panel a done")

# ---------------------------------------------------------------- panel b
# The nulls are NOT recomputed here. They come from xexp_permtest.py, which is the
# single authoritative Monte Carlo sample (5000 draws per transfer, deterministic
# per-transfer seed). Recomputing them here is what previously made this figure
# print p-values that disagreed with FACTS by sampling noise.
MT = [(a, b) for a in DS for b in DS if indep(a, b) and matched(a, b)
      and a.startswith(("exp1", "exp2")) and b.startswith(("exp1", "exp2"))]
PJ = os.path.join(str(rev_paths.OUT), "xexp_perm.json")
NZ = os.path.join(str(rev_paths.OUT), "xexp_perm_nulls.npz")
if not (os.path.exists(PJ) and os.path.exists(NZ)):
    raise SystemExit("run xexp_permtest.py first: this figure reads xexp_perm.json "
                     "and xexp_perm_nulls.npz rather than drawing its own permutations")
PERM = json.load(open(PJ))
NPZ = np.load(NZ)
NULLS, OBS, PVAL = {}, {}, {}
for a, b in MT:
    k = "%s->%s" % (a, b)
    NULLS[(a, b)] = NPZ[k]
    PVAL[(a, b)] = PERM[k]["p"]
    OBS[(a, b)] = transfer(a, b)
    assert abs(OBS[(a, b)] - PERM[k]["auc"]) < 1e-9, (k, OBS[(a, b)], PERM[k]["auc"])
    print("panel b: %s AUC=%.4f p=%.4f (%d draws, from xexp_perm.json)"
          % (k, OBS[(a, b)], PVAL[(a, b)], PERM[k]["nperm"]))
NPERM_B = PERM["%s->%s" % MT[0]]["nperm"]

# ---------------------------------------------------------------- panel c
dl = lambda X, y: X[y == 1].mean(0) - X[y == 0].mean(0)
cos = lambda u, v: float(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)))
for n in DS:
    D[n]["d"] = dl(D[n]["X"], D[n]["y"])
rng2 = np.random.default_rng(1)
PD = {n: np.stack([dl(D[n]["X"], rng2.permutation(D[n]["y"])) for _ in range(NPERM_C)])
      for n in DS}
IP = [(a, b) for a, b in itertools.combinations(DS, 2) if indep(a, b)]
COS, N95 = [], []
for a, b in IP:
    COS.append(cos(D[a]["d"], D[b]["d"]))
    pa, pb = PD[a], PD[b]
    nc = np.einsum("ij,ij->i", pa, pb) / (np.linalg.norm(pa, axis=1) * np.linalg.norm(pb, axis=1))
    N95.append(np.quantile(nc, .95))
print("panel c done")

# ================================================================ draw
fig = plt.figure(figsize=(7.2, 7.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 0.95], width_ratios=[1.0, 1.0],
                      hspace=0.62, wspace=0.34,
                      left=0.11, right=0.93, top=0.95, bottom=0.145)
axa = fig.add_subplot(gs[0, :])
axb = fig.add_subplot(gs[1, 0])
axc = fig.add_subplot(gs[1, 1])

# ---- (a) matrix
im = axa.imshow(M, cmap="RdBu_r", vmin=0.0, vmax=1.0, aspect="auto")
axa.set_xticks(range(len(DS))); axa.set_xticklabels([SHORT[d] for d in DS])
axa.set_yticks(range(len(DS))); axa.set_yticklabels([SHORT[d] for d in DS])
axa.set_ylabel("trained on")
axa.set_xlabel("tested on\n(green outline: independent exposure, matched timepoint;  "
               "grey diagonal: not a transfer)", linespacing=1.6)
for i, a in enumerate(DS):
    for j, b in enumerate(DS):
        if a == b:
            axa.add_patch(Rectangle((j - .5, i - .5), 1, 1, facecolor="#dddddd",
                                    edgecolor="white", lw=1.2, zorder=2))
            continue
        v = M[i, j]
        axa.text(j, i, "%.2f" % v, ha="center", va="center", fontsize=7.5, zorder=4,
                 color="white" if (v < .22 or v > .78) else "black",
                 fontweight="bold" if (indep(a, b) and matched(a, b)) else "normal")
        if indep(a, b) and matched(a, b):
            axa.add_patch(Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                    edgecolor="#009E73", lw=2.0, zorder=3))
axa.set_xticks(np.arange(-.5, len(DS), 1), minor=True)
axa.set_yticks(np.arange(-.5, len(DS), 1), minor=True)
axa.grid(which="minor", color="white", lw=1.0)
axa.tick_params(which="minor", length=0)
for s in axa.spines.values():
    s.set_visible(False)
cb = fig.colorbar(im, ax=axa, fraction=0.026, pad=0.015, ticks=[0, .25, .5, .75, 1])
cb.set_label("transfer AUC", fontsize=8); cb.ax.tick_params(labelsize=7)
cb.ax.axhline(0.5, color="k", lw=0.9)
R.panel(axa, "a", dx=-0.075, dy=1.02)

# ---- (b) matched transfers vs their null
lab = ["%s→%s" % (a.split("_")[0], b.split("_")[0] + " " + b.split("_")[1])
       for a, b in MT]
xs = np.arange(len(MT))
for k, (a, b) in enumerate(MT):
    nl = NULLS[(a, b)]
    vp = axb.violinplot([nl], positions=[k], widths=.62, showextrema=False)
    for body in vp["bodies"]:
        body.set_facecolor("#cccccc"); body.set_edgecolor("none"); body.set_alpha(1.0)
    q95 = np.quantile(nl, .95)
    axb.plot([k - .31, k + .31], [q95, q95], color=R.CREF, lw=1.1, ls=(0, (3, 2)), zorder=3)
    p = PVAL[(a, b)]
    axb.plot([k], [OBS[(a, b)]], marker="o", ms=7, mfc=R.CGAIN, mec="k", mew=.7, zorder=5)
    axb.annotate("p=%.3f" % p, (k, OBS[(a, b)]), textcoords="offset points",
                 xytext=(0, 9), ha="center", fontsize=7.5)
axb.axhline(0.5, color=R.CREF, lw=.9)
axb.set_xticks(xs)
axb.set_xticklabels(["%s→%s\n%s" % (a.split("_")[0].replace("exp", "e"),
                                      b.split("_")[0].replace("exp", "e"),
                                      a.split("_")[1].replace("h", " h"))
                     for a, b in MT], fontsize=8)
axb.set_ylabel("transfer AUC"); axb.set_ylim(-0.03, 1.14)
axb.set_yticks([0, .25, .5, .75, 1.0])
R.panel(axb, "b")

# ---- (c) the negative result
o = np.argsort(COS)
yy = np.arange(len(IP))
axc.barh(yy, np.array(COS)[o], color="#bbbbbb", edgecolor="k", lw=.5, height=.68)
axc.plot(np.array(N95)[o], yy, ls="none", marker="|", ms=11, mew=1.6,
         color=R.CLOSS, zorder=4)
axc.axvline(0, color=R.CREF, lw=.9)
axc.set_yticks(yy)
_nm = lambda d: d.replace("exp", "e").replace("_", " ").replace("H", "h")
axc.set_yticklabels(["%s / %s" % (_nm(IP[i][0]), _nm(IP[i][1])) for i in o], fontsize=7)
axc.set_xlabel("cosine of mean difference spectra")
axc.set_xlim(-0.75, 0.80)
R.panel(axc, "c")

fig.legend(handles=[
    Line2D([], [], marker="o", ls="none", mfc=R.CGAIN, mec="k", ms=7,
           label="observed transfer AUC (b)"),
    Line2D([], [], color="#cccccc", lw=7, label="null, training labels permuted (b)"),
    Line2D([], [], color=R.CREF, lw=1.1, ls=(0, (3, 2)), label="null 95th pct (b)"),
    Line2D([], [], color=R.CLOSS, marker="|", ls="none", ms=11, mew=1.6,
           label="null 95th pct, difference-spectrum cosine (c)")],
    loc="lower center", bbox_to_anchor=(0.5, 0.004), ncol=2, fontsize=7.5, frameon=False)

R.save(fig, "Figure_R4_cross_experiment_replication")
print("\n--- numbers in this figure ---")
for a, b in MT:
    nl = NULLS[(a, b)]
    print("  %-9s -> %-9s AUC=%.4f  null mean=%.3f 95th=%.3f  p=%.4f  (%d draws)"
          % (a, b, OBS[(a, b)], nl.mean(), np.quantile(nl, .95),
             PVAL[(a, b)], NPERM_B))
print("  panel c: %d/%d cosines positive, %d/%d above their own null 95th pct"
      % (sum(c > 0 for c in COS), len(COS),
         sum(c > n for c, n in zip(COS, N95)), len(COS)))
