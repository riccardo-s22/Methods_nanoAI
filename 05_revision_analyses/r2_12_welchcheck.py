"""Welch's t returns ~1,800 genes where every other test returns none. Is that signal,
or is Welch anti-conservative at 3 control donors? Exact permutation over all label
assignments answers it."""
import anndata as ad, numpy as np, pandas as pd, sys, itertools
from scipy import sparse, stats
sys.stdout.reconfigure(encoding='utf-8')
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
H5 = rev_paths.H5
a = ad.read_h5ad(H5); X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
cond = a.obs['condition'].astype(str).values
det = (X>0).astype(np.int8)
elig = np.maximum(np.asarray(det[cond=='TBI'].sum(0)).ravel()/(cond=='TBI').sum(),
                  np.asarray(det[cond=='control'].sum(0)).ravel()/(cond=='control').sum()) >= .20
don = a.obs['donor'].astype(str).values
rows=[]
for d in pd.unique(don):
    m = don==d
    rows.append((d, cond[m][0], int(m.sum()), np.asarray(X[m].sum(0)).ravel()))
pb = pd.DataFrame(rows, columns=['donor','condition','n','counts'])
mat = np.vstack(pb.pop('counts').values)
m = mat[:, elig]
lg = np.log2(m/m.sum(1,keepdims=True)*1e6 + 1)
lab = (pb['condition']=='TBI').values
N, k = len(lab), int((~lab).sum())

def bh(p):
    p = np.nan_to_num(p, nan=1.0); n=len(p); o=np.argsort(p)
    qs=np.minimum.accumulate((p[o]*n/np.arange(1,n+1))[::-1])[::-1]
    q=np.empty(n); q[o]=np.clip(qs,0,1); return q

def n_sig(g, equal_var):
    t,p = stats.ttest_ind(lg[g], lg[~g], equal_var=equal_var)
    return int((bh(p)<0.05).sum())

for name, ev in (("Welch (unequal var)", False), ("Student (equal var)", True)):
    obs = n_sig(lab, ev)
    null=[]
    for combo in itertools.combinations(range(N), k):
        g = np.ones(N, bool); g[list(combo)] = False
        if np.array_equal(g, lab): continue
        null.append(n_sig(g, ev))
    null = np.array(null)
    ge = int((null >= obs).sum())
    print(f"\n{name}: observed {obs} genes at FDR<0.05")
    print(f"  {len(null)} other 12-vs-3 label assignments: median {int(np.median(null))}, "
          f"90th pct {int(np.percentile(null,90))}, max {int(null.max())}")
    print(f"  exact permutation p = {(ge+1)/(len(null)+1):.4f}  ({ge} assignments matched or beat it)")
