"""
THE authoritative cross-experiment permutation test. Single source for every
transfer p-value quoted in FACTS F15, the dossier's Concern 4 and Figure R4b.

Why this file exists: the p-values are Monte Carlo estimates, so two scripts that
each draw their own permutations disagree by sampling noise. Earlier drafts had
exactly that problem (0.006 vs 0.004 for the same transfer). Here each transfer
gets its OWN deterministic RNG, seeded from a stable CRC of its name, so the
result does not depend on loop order or on how many transfers are run; and
NPERM is raised to 5000, which puts the standard error at p = 0.01 near 0.0014
and makes three decimals honest.

The null: permute the TRAINING experiment's labels and refit the direction, then
re-score the (untouched) test experiment. This is the correct null because it
asks whether the real training labels matter, i.e. it accounts for the direction
having been chosen by fitting. The Mann-Whitney p-values on the same transfers
reach 1e-10 and are NOT quoted anywhere, because they treat the direction as
given.

Writes scripts/xexp_perm.json (summary) and scripts/xexp_perm_nulls.npz (the full
null distributions, so Figure R4b can draw them without refitting).
"""
import os, sys, json, zlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rev_paths; OUT = str(rev_paths.OUT)
import numpy as np
import xexp_load as L
from sklearn.pipeline import make_pipeline
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.metrics import roc_auc_score

NPERM = 5000
PAIRS = ["exp1_2h", "exp1_24h", "exp2_2h", "exp2_24h"]

def pr(*a):
    print(*a); sys.stdout.flush()

D = {}
for n in PAIRS:
    X, y, w, _ = L.load(n)
    D[n] = dict(y=y, Z=(X - X.mean(0)) / (X.std(0) + 1e-12))
    pr("loaded %-9s n=%d (sham %d / blast %d)" % (n, len(y), (y == 0).sum(), (y == 1).sum()))

def transfer(a, b, yy=None):
    m = make_pipeline(PCA(20, random_state=0), LDA()).fit(
        D[a]["Z"], D[a]["y"] if yy is None else yy)
    return roc_auc_score(D[b]["y"], m.decision_function(D[b]["Z"]))

indep = lambda a, b: a.split("_")[0] != b.split("_")[0]
matched = lambda a, b: a.split("_")[1].rstrip("hH") == b.split("_")[1].rstrip("hH")
XP = [(a, b) for a in PAIRS for b in PAIRS if indep(a, b)]

pr("\nNPERM = %d per transfer, independent CRC-seeded RNG per transfer" % NPERM)
pr("%-11s -> %-11s %6s %8s %10s %10s %9s %s"
   % ("train", "test", "match", "AUC", "null mean", "null 95th", "p", "SE(p)"))
res, nulls = {}, {}
for a, b in XP:
    key = "%s->%s" % (a, b)
    rng = np.random.default_rng(zlib.crc32(key.encode()))
    obs = transfer(a, b)
    ya = D[a]["y"]
    nl = np.array([transfer(a, b, rng.permutation(ya)) for _ in range(NPERM)])
    p = (np.sum(nl >= obs) + 1) / (NPERM + 1)
    se = float(np.sqrt(p * (1 - p) / NPERM))
    res[key] = dict(auc=float(obs), p=float(p), se=se, matched=bool(matched(a, b)),
                    null_mean=float(nl.mean()), null_p95=float(np.quantile(nl, .95)),
                    nperm=NPERM, seed=int(zlib.crc32(key.encode())))
    nulls[key] = nl
    pr("%-11s -> %-11s %6s %8.4f %10.3f %10.3f %10.4f %9.4f"
       % (a, b, "YES" if matched(a, b) else "-", obs, nl.mean(),
          np.quantile(nl, .95), p, se))

m = [k for k, v in res.items() if v["matched"]]
pr("\nMatched-timepoint family (the pre-specifiable one), %d tests:" % len(m))
pr("  Bonferroni alpha = 0.05/%d = %.4f" % (len(m), .05 / len(m)))
for k in m:
    pr("  %-24s AUC=%.4f  p=%.4f  %s"
       % (k, res[k]["auc"], res[k]["p"],
          "survives" if res[k]["p"] < .05 / len(m) else "does NOT survive"))
pr("  -> %d of %d survive Bonferroni within the family."
   % (sum(res[k]["p"] < .05 / len(m) for k in m), len(m)))
pr("  Note these %d are 2 dataset pairs tested in both directions, so there are" % len(m))
pr("  effectively 2 independent comparisons (the 2 h pair and the 24 h pair).")

json.dump(res, open(os.path.join(OUT, "xexp_perm.json"), "w"), indent=1)
np.savez_compressed(os.path.join(OUT, "xexp_perm_nulls.npz"), **nulls)
pr("\nwrote xexp_perm.json and xexp_perm_nulls.npz")
