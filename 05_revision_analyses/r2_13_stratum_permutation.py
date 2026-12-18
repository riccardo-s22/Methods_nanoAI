"""Is the chronic-stratum DE count real, or what this pipeline returns at n=5 vs 3?
Exact permutation of condition labels over the donors of each stratum."""
import anndata as ad, numpy as np, pandas as pd, sys, itertools
from scipy import sparse, stats, special
sys.stdout.reconfigure(encoding='utf-8')
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
H5 = rev_paths.H5
a = ad.read_h5ad(H5); X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
cond = a.obs['condition'].astype(str).values
det = (X > 0).astype(np.int8)
elig = np.maximum(np.asarray(det[cond=='TBI'].sum(0)).ravel()/(cond=='TBI').sum(),
                  np.asarray(det[cond=='control'].sum(0)).ravel()/(cond=='control').sum()) >= 0.20
don = a.obs['donor'].astype(str).values
rows=[]
for d in pd.unique(don):
    m = don==d; t = a.obs['time_post_injury'].astype(str).values[m][0]
    rows.append(dict(donor=d, condition=cond[m][0], n=int(m.sum()),
                     tpi=(float(t) if t not in ('','nan') else np.nan),
                     counts=np.asarray(X[m].sum(0)).ravel()))
pb = pd.DataFrame(rows); mat = np.vstack(pb.pop('counts').values)

def mod_t_fdr(lg, ga, gb):
    na, nb = ga.sum(), gb.sum(); ma, mb = lg[ga].mean(0), lg[gb].mean(0)
    lfc = ma-mb; dfr = na+nb-2
    s2 = (((lg[ga]-ma)**2).sum(0) + ((lg[gb]-mb)**2).sum(0))/dfr
    ls2 = np.log(s2[s2>0]); ev = np.var(ls2, ddof=1) - special.polygamma(1, dfr/2)
    if ev <= 0: d0, s02 = 0.0, float(np.mean(s2))
    else:
        from scipy.optimize import brentq
        try: d0 = brentq(lambda z: special.polygamma(1, z/2)-ev, 1e-6, 1e6)
        except Exception: d0 = 4.0
        s02 = float(np.exp(np.mean(ls2)+special.digamma(dfr/2)-np.log(dfr/2)
                           -special.digamma(d0/2)+np.log(d0/2)))
    s2p = (d0*s02+dfr*s2)/(d0+dfr); se = np.sqrt(s2p*(1/na+1/nb))
    t = np.divide(lfc, se, out=np.zeros_like(lfc), where=se>0)
    p = 2*stats.t.sf(np.abs(t), dfr+d0)
    n=len(p); o=np.argsort(p)
    qs=np.minimum.accumulate((p[o]*n/np.arange(1,n+1))[::-1])[::-1]
    q=np.empty(n); q[o]=np.clip(qs,0,1)
    return int((q<0.05).sum())

for tag, sel in [("chronic_ge48h", (pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['tpi']>=48))),
                 ("acute_lt48h",   (pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['tpi']<48))),
                 ("all15donors",   pd.Series([True]*len(pb)))]:
    sub = pb[sel]; m = mat[sel.values][:, elig]
    lg = np.log2(m/m.sum(1, keepdims=True)*1e6 + 1)
    lab = (sub['condition']=='TBI').values
    obs_n = mod_t_fdr(lg, lab, ~lab)
    k = int((~lab).sum()); N = len(lab)
    null = []
    for combo in itertools.combinations(range(N), k):
        g = np.ones(N, bool); g[list(combo)] = False      # g = "TBI" group
        if np.array_equal(g, lab): continue
        null.append(mod_t_fdr(lg, g, ~g))
    null = np.array(null)
    ge = int((null >= obs_n).sum())
    print(f"\n=== {tag}: {lab.sum()} TBI vs {k} control donors ===")
    print(f"  observed genes at FDR<0.05: {obs_n}")
    print(f"  {len(null)} other label assignments: null median {int(np.median(null))}, "
          f"90th pct {int(np.percentile(null,90))}, max {int(null.max())}")
    print(f"  exact permutation p = {(ge+1)/(len(null)+1):.4f}  "
          f"({ge} assignments matched or exceeded the real one)")
