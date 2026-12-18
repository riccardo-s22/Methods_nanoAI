"""
Cross-experiment replication of the sham-vs-blast spectral signature across three
INDEPENDENT blast exposures (different days, different organoid batches).

Why this is the test that matters: treatment was assigned once per experiment, so
the experiment -- not the well -- is the exchangeable unit for the treatment effect.
Within-experiment permutation tests (any unit) cannot separate blast from session.
Agreement BETWEEN independently-exposed experiments can.

Why it is also a position control: the three experiments have DIFFERENT and
incompatible plate confounds --
  exp1  blocked      (sham cols 2-5 | blast cols 6-9, one plate)
  exp2  interleaved  (sham even cols | blast odd cols, one plate)
  exp3  split-plate  (sham on one plate | blast on another)
A direction that agrees across all three cannot be any one of their layout artefacts.

Primary statistic: cosine between the sham->blast difference vectors of two
experiments, in the shared 2560-channel shape space. Null by permuting labels
within each experiment independently.

Secondary: TRANSFER AUC -- project experiment B's wells onto experiment A's
difference direction and score against B's labels. Note this statistic is exactly
invariant to any per-experiment additive offset (a constant shift moves every
projection equally), so it needs no batch correction and no labels from B.
Its exact null is the Mann-Whitney permutation distribution.
"""
import os, sys, itertools, json
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import xexp_load as L
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu

NPERM = 5000
RNG = np.random.default_rng(0)
def pr(*a): print(*a); sys.stdout.flush()

D = {}
for n in L.DATASETS:
    X, y, w, _ = L.load(n)
    D[n] = dict(X=X, y=y, w=w)
    pr("loaded %-9s n=%d (sham %d / blast %d)  features=%d"
       % (n, len(y), (y == 0).sum(), (y == 1).sum(), X.shape[1]))

def delta(X, y):
    return X[y == 1].mean(0) - X[y == 0].mean(0)

def cos(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))

# ---------------------------------------------------------------- 1. within-experiment
pr("\n" + "=" * 78)
pr("1. WITHIN-EXPERIMENT leave-one-well-out AUC  (in-fold scaler+PCA20+LDA)")
pr("   Baseline only. Each is confounded with its own single exposure session.")
pr("=" * 78)
for n in L.DATASETS:
    X, y = D[n]["X"], D[n]["y"]
    npca = min(20, len(y) - 2)
    p = np.zeros(len(y))
    for tr, te in LeaveOneOut().split(X):
        m = make_pipeline(StandardScaler(), PCA(npca, random_state=0), LDA()).fit(X[tr], y[tr])
        p[te] = m.decision_function(X[te])
    D[n]["loo_auc"] = roc_auc_score(y, p)
    pr("   %-9s LOO AUC = %.4f   (PCA%d)" % (n, D[n]["loo_auc"], npca))

# ---------------------------------------------------------------- 2. delta concordance
pr("\n" + "=" * 78)
pr("2. DIFFERENCE-VECTOR CONCORDANCE between independent exposures")
pr("   cosine(delta_A, delta_B), delta = mean(blast) - mean(sham) in shape space")
pr("   p = one-sided upper tail, %d label permutations within each experiment" % NPERM)
pr("=" * 78)
for n in L.DATASETS:
    D[n]["d"] = delta(D[n]["X"], D[n]["y"])

pairs = list(itertools.combinations(L.DATASETS, 2))
# shared permutation draws so the pairwise p-values come from one coherent null
perm_d = {}
for n in L.DATASETS:
    X, y = D[n]["X"], D[n]["y"]
    acc = np.empty((NPERM, X.shape[1]))
    for i in range(NPERM):
        acc[i] = delta(X, RNG.permutation(y))
    perm_d[n] = acc
    pr("   built %d permutation deltas for %s" % (NPERM, n))

res_cos = {}
pr("")
pr("   %-22s %8s %8s %10s   %s" % ("pair", "cosine", "null95", "p", "independent exposures?"))
for a, b in pairs:
    c = cos(D[a]["d"], D[b]["d"])
    pa, pb = perm_d[a], perm_d[b]
    nullc = np.einsum("ij,ij->i", pa, pb) / (np.linalg.norm(pa, axis=1) * np.linalg.norm(pb, axis=1))
    p = (np.sum(nullc >= c) + 1) / (NPERM + 1)
    indep = a.split("_")[0] != b.split("_")[0]
    res_cos[f"{a}|{b}"] = dict(cosine=c, p=p, null95=float(np.quantile(nullc, .95)), independent=indep)
    pr("   %-22s %+8.3f %8.3f %10.4f   %s"
       % (f"{a} vs {b}", c, np.quantile(nullc, .95), p, "YES" if indep else "no (same exposure)"))

# ---------------------------------------------------------------- 3. transfer AUC
pr("\n" + "=" * 78)
pr("3. TRANSFER AUC  (direction learned on A, applied to B, scored on B's labels)")
pr("   score_i = <x_i, delta_A>. Invariant to per-experiment additive offset.")
pr("   p = exact one-sided Mann-Whitney. Diagonal blank (not a transfer).")
pr("=" * 78)
res_tr = {}
pr("   %-11s -> %-11s %8s %10s   %s" % ("train", "test", "AUC", "p", "independent?"))
for a in L.DATASETS:
    for b in L.DATASETS:
        if a == b:
            continue
        s = D[b]["X"] @ D[a]["d"]
        yb = D[b]["y"]
        auc = roc_auc_score(yb, s)
        p = mannwhitneyu(s[yb == 1], s[yb == 0], alternative="greater").pvalue
        indep = a.split("_")[0] != b.split("_")[0]
        res_tr[f"{a}->{b}"] = dict(auc=auc, p=float(p), independent=indep)
        if indep:
            pr("   %-11s -> %-11s %8.4f %10.2g   %s" % (a, b, auc, p, "YES"))
pr("\n   -- same-experiment transfers (2 h <-> 24 h etc.; NOT independent) --")
for k, v in res_tr.items():
    if not v["independent"]:
        a, b = k.split("->")
        pr("   %-11s -> %-11s %8.4f %10.2g" % (a, b, v["auc"], v["p"]))

# ---------------------------------------------------------------- 4. per-excitation
pr("\n" + "=" * 78)
pr("4. PER-EXCITATION concordance, independent-exposure pairs only")
pr("=" * 78)
hdr = [f"{a.split('_')[0]}{a.split('_')[1]}/{b.split('_')[0]}{b.split('_')[1]}"
       for a, b in pairs if a.split("_")[0] != b.split("_")[0]]
ipairs = [(a, b) for a, b in pairs if a.split("_")[0] != b.split("_")[0]]
pr("   ex    " + "".join("%14s" % h for h in hdr))
res_ex = {}
for k, ex in enumerate(L.EXC):
    sl = slice(k * 512, (k + 1) * 512)
    row = []
    for a, b in ipairs:
        c = cos(D[a]["d"][sl], D[b]["d"][sl])
        row.append(c); res_ex[f"{ex}|{a}|{b}"] = c
    pr("   %-6d" % ex + "".join("%+14.3f" % c for c in row))

# ---------------------------------------------------------------- 5. summary
pr("\n" + "=" * 78)
pr("5. SUMMARY -- independent-exposure evidence only")
pr("=" * 78)
ind_c = [v for v in res_cos.values() if v["independent"]]
ind_t = [v for v in res_tr.values() if v["independent"]]
pr("   independent experiment pairs (cosine): n=%d" % len(ind_c))
pr("     positive cosine : %d/%d" % (sum(v["cosine"] > 0 for v in ind_c), len(ind_c)))
pr("     p < 0.05        : %d/%d" % (sum(v["p"] < .05 for v in ind_c), len(ind_c)))
pr("     median cosine   : %+.3f  (range %+.3f to %+.3f)"
   % (np.median([v["cosine"] for v in ind_c]),
      min(v["cosine"] for v in ind_c), max(v["cosine"] for v in ind_c)))
pr("   independent transfer directions: n=%d" % len(ind_t))
pr("     AUC > 0.5       : %d/%d" % (sum(v["auc"] > .5 for v in ind_t), len(ind_t)))
pr("     p < 0.05        : %d/%d" % (sum(v["p"] < .05 for v in ind_t), len(ind_t)))
pr("     median AUC      : %.3f  (range %.3f to %.3f)"
   % (np.median([v["auc"] for v in ind_t]),
      min(v["auc"] for v in ind_t), max(v["auc"] for v in ind_t)))

import rev_paths
out = os.path.join(str(rev_paths.OUT), "xexp_results.json")
json.dump(dict(cosine=res_cos, transfer=res_tr, per_excitation=res_ex,
               loo={n: D[n]["loo_auc"] for n in L.DATASETS},
               n={n: int(len(D[n]["y"])) for n in L.DATASETS}, nperm=NPERM),
          open(out, "w"), indent=1)
pr("\nwrote " + out)
