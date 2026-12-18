"""R2.13: (a) age-matched sensitivity analysis restricting the TBI arm to its oldest
donors so the arms overlap in age; (b) acute vs chronic post-injury stratification,
the one covariate this cohort properly supports. Same pseudobulk + moderated-t
machinery as the R2.12 benchmark."""
import anndata as ad, numpy as np, pandas as pd, sys, os
from scipy import sparse, stats, special
sys.stdout.reconfigure(encoding='utf-8')
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
OUT = str(rev_paths.OUT)
H5 = rev_paths.H5

a = ad.read_h5ad(H5)
X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
obs = a.obs
cond = obs['condition'].astype(str).values
det = (X > 0).astype(np.int8)
dt = np.asarray(det[cond=='TBI'].sum(0)).ravel()/ (cond=='TBI').sum()
dc = np.asarray(det[cond=='control'].sum(0)).ravel()/ (cond=='control').sum()
elig = np.maximum(dt, dc) >= 0.20
sym = a.var['gene_symbol'].astype(str).values
print(f"eligible genes: {int(elig.sum())}")

don = obs['donor'].astype(str).values
rows = []
for d in pd.unique(don):
    m = don == d
    t = obs['time_post_injury'].astype(str).values[m][0]
    rows.append(dict(donor=d, condition=cond[m][0], n=int(m.sum()),
                     age=int(obs['age'].astype(str).values[m][0]),
                     sex=obs['sex'].astype(str).values[m][0],
                     tpi_h=(float(t) if t not in ('', 'nan') else np.nan),
                     counts=np.asarray(X[m].sum(0)).ravel()))
pb = pd.DataFrame(rows); mat = np.vstack(pb.pop('counts').values)
print(pb.to_string(index=False))

def moderated_t(lg, ga, gb):
    na, nb = ga.sum(), gb.sum()
    ma, mb = lg[ga].mean(0), lg[gb].mean(0)
    lfc = ma - mb
    dfr = na + nb - 2
    s2 = (((lg[ga]-ma)**2).sum(0) + ((lg[gb]-mb)**2).sum(0)) / dfr
    ls2 = np.log(s2[s2 > 0]); ev = np.var(ls2, ddof=1) - special.polygamma(1, dfr/2)
    if ev <= 0: d0, s02 = 0.0, float(np.mean(s2))
    else:
        from scipy.optimize import brentq
        try: d0 = brentq(lambda d: special.polygamma(1, d/2) - ev, 1e-6, 1e6)
        except Exception: d0 = 4.0
        s02 = float(np.exp(np.mean(ls2) + special.digamma(dfr/2) - np.log(dfr/2)
                           - special.digamma(d0/2) + np.log(d0/2)))
    s2p = (d0*s02 + dfr*s2)/(d0+dfr)
    se = np.sqrt(s2p*(1/na + 1/nb))
    t = np.divide(lfc, se, out=np.zeros_like(lfc), where=se>0)
    return lfc, 2*stats.t.sf(np.abs(t), dfr+d0), d0

def bh(p):
    n=len(p); o=np.argsort(p); q=p*n/np.arange(1,n+1)[np.argsort(o)]
    qs=np.minimum.accumulate((p[o]*n/np.arange(1,n+1))[::-1])[::-1]
    out=np.empty(n); out[o]=np.clip(qs,0,1); return out

def run(mask, tag):
    sub = pb[mask].copy()
    if (sub['condition']=='TBI').sum() < 2 or (sub['condition']=='control').sum() < 2:
        print(f"\n=== {tag}: only {(sub['condition']=='TBI').sum()} TBI vs "
              f"{(sub['condition']=='control').sum()} control donors -> not estimable")
        return None
    m = mat[mask.values][:, elig]
    lg = np.log2(m/m.sum(1, keepdims=True)*1e6 + 1)
    c = sub['condition'].values
    lfc, p, d0 = moderated_t(lg, c=='TBI', c=='control')
    q = bh(p)
    print(f"\n=== {tag} ===")
    print(f"  {(c=='TBI').sum()} TBI (ages {sorted(sub.loc[c=='TBI','age'])}) vs "
          f"{(c=='control').sum()} control (ages {sorted(sub.loc[c=='control','age'])})")
    print(f"  FDR<0.05: {(q<0.05).sum()} | nominal p<0.05: {(p<0.05).sum()} | prior df0={d0:.2f}")
    df = pd.DataFrame(dict(gene_symbol=sym[elig], log2FC=lfc, p=p, fdr=q)).sort_values('p')
    df.to_csv(f"{OUT}/r2_13_{tag}.tsv", sep="\t", index=False)
    print("  top 8:", ", ".join(df.head(8)['gene_symbol']))
    return df

# (a) age-matched: TBI donors at or above the bottom of the control age range (69)
#     and a looser 62+ variant, since 69+ leaves very few
run((pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['age']>=69)), "agematch_TBI_ge69")
run((pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['age']>=62)), "agematch_TBI_ge62")
run((pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['age']>=62) & (pb['n']>=20)), "agematch_TBI_ge62_min20")

# (b) acute vs chronic post-injury strata, against the same controls
run((pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['tpi_h']<48)), "acute_lt48h")
run((pb['condition']=='control') | ((pb['condition']=='TBI') & (pb['tpi_h']>=48)), "chronic_ge48h")
