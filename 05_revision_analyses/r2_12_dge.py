"""R2.12 benchmark, step 1: donor-level pseudobulk DE, TBI vs control excitatory neurons.
Mirrors the Geneformer route's gene universe (det >= 20% in either group) and uses the
same moderated t-test with empirical-Bayes variance shrinkage the paper applies to the
corona proteomics. Writes the up/down signatures for the connectivity-map step."""
import anndata as ad, numpy as np, pandas as pd, sys, json
from scipy import sparse, stats, special
sys.stdout.reconfigure(encoding='utf-8')

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
H5 = rev_paths.H5
OUT = str(rev_paths.OUT)
import os; os.makedirs(OUT, exist_ok=True)

a = ad.read_h5ad(H5)
X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
print(f"matrix: {a.shape[0]} nuclei x {a.shape[1]} genes")
print(f"feature types: {dict(a.var['feature_type'].value_counts())}")

cond = a.obs['condition'].astype(str).values
is_tbi, is_ctl = cond == 'TBI', cond == 'control'
print(f"condition: {is_ctl.sum()} control, {is_tbi.sum()} TBI")

# ---- eligible-gene universe: detected in >=20% of nuclei of EITHER group ----
det = (X > 0).astype(np.int8)
det_tbi = np.asarray(det[is_tbi].sum(axis=0)).ravel() / is_tbi.sum()
det_ctl = np.asarray(det[is_ctl].sum(axis=0)).ravel() / is_ctl.sum()
det_max = np.maximum(det_tbi, det_ctl)
elig = det_max >= 0.20
sym = a.var['gene_symbol'].astype(str).values
print(f"\nELIGIBLE UNIVERSE: {int(elig.sum())} genes at det>=20% "
      f"(paper states 7,374) -> {'MATCH' if int(elig.sum()) == 7374 else 'MISMATCH'}")
# symbols usable for Enrichr (drop missing / ENSG-only), as the original screen does
ok_sym = np.array([s not in ('', 'nan') and not s.startswith('ENSG') for s in sym])
background = sorted(set(sym[elig & ok_sym]))
print(f"background symbols for Enrichr: {len(background)}")

# ---- donor-level pseudobulk ----
donor = a.obs['donor'].astype(str).values
rows = []
for d in pd.unique(donor):
    m = donor == d
    rows.append(dict(donor=d, condition=cond[m][0], n_nuclei=int(m.sum()),
                     age=a.obs['age'].astype(str).values[m][0],
                     sex=a.obs['sex'].astype(str).values[m][0],
                     counts=np.asarray(X[m].sum(axis=0)).ravel()))
pb = pd.DataFrame(rows)
mat = np.vstack(pb.pop('counts').values)          # donors x genes, summed raw counts
print("\npseudobulk donors:")
print(pb.to_string(index=False))

def moderated_t(logcpm, grp_a, grp_b):
    """limma-style moderated t: OLS per gene + empirical-Bayes variance shrinkage."""
    na, nb = grp_a.sum(), grp_b.sum()
    ma, mb = logcpm[grp_a].mean(0), logcpm[grp_b].mean(0)
    lfc = ma - mb
    ssa = ((logcpm[grp_a] - ma) ** 2).sum(0)
    ssb = ((logcpm[grp_b] - mb) ** 2).sum(0)
    dfr = na + nb - 2
    s2 = (ssa + ssb) / dfr
    # method-of-moments prior from the distribution of log s2
    ls2 = np.log(s2[s2 > 0])
    ev = np.var(ls2, ddof=1) - special.polygamma(1, dfr / 2)
    if ev <= 0:
        d0, s02 = 0.0, np.mean(s2)
    else:
        d0 = 2 * special.polygamma(1, dfr / 2)  # placeholder, solved below
        from scipy.optimize import brentq
        f = lambda d: special.polygamma(1, d / 2) - ev
        try:
            d0 = brentq(f, 1e-6, 1e6)
        except Exception:
            d0 = 4.0
        s02 = float(np.exp(np.mean(ls2) + special.digamma(dfr / 2) - np.log(dfr / 2)
                           - special.digamma(d0 / 2) + np.log(d0 / 2)))
    s2_post = (d0 * s02 + dfr * s2) / (d0 + dfr)
    se = np.sqrt(s2_post * (1 / na + 1 / nb))
    t = np.divide(lfc, se, out=np.zeros_like(lfc), where=se > 0)
    p = 2 * stats.t.sf(np.abs(t), dfr + d0)
    return lfc, t, p, d0, s02

def bh(p):
    n = len(p); o = np.argsort(p); r = np.empty(n, int); r[o] = np.arange(1, n + 1)
    q = p * n / r
    q_sorted = np.minimum.accumulate(q[o][::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q_sorted, 0, 1)
    return out

def run(keep_donors, tag):
    sub = pb['donor'].isin(keep_donors).values
    m = mat[sub][:, elig]
    cpm = m / m.sum(1, keepdims=True) * 1e6
    lg = np.log2(cpm + 1)
    c = pb.loc[sub, 'condition'].values
    ga, gb = c == 'TBI', c == 'control'
    lfc, t, p, d0, s02 = moderated_t(lg, ga, gb)
    q = bh(p)
    df = pd.DataFrame(dict(gene_symbol=sym[elig], ensembl_id=a.var['ensembl_id'].astype(str).values[elig],
                           log2FC_TBI_vs_ctrl=lfc, t=t, p=p, fdr=q,
                           det_tbi=det_tbi[elig], det_ctl=det_ctl[elig]))
    df = df.sort_values('p')
    df.to_csv(f"{OUT}/pseudobulk_DE_{tag}.tsv", sep="\t", index=False)
    print(f"\n=== {tag}: {ga.sum()} TBI vs {gb.sum()} control donors | prior df0={d0:.2f} ===")
    print(f"  FDR<0.05: {(q<0.05).sum()}  (up in TBI {int(((q<0.05)&(lfc>0)).sum())}, "
          f"down {int(((q<0.05)&(lfc<0)).sum())})")
    print(f"  nominal p<0.05: {(p<0.05).sum()}")
    print("  top 15 by p:")
    print(df.head(15)[['gene_symbol','log2FC_TBI_vs_ctrl','p','fdr']].to_string(index=False))
    return df

all_d = list(pb['donor'])
big_d = list(pb.loc[pb['n_nuclei'] >= 20, 'donor'])
res_all = run(all_d, "all15donors")
res_big = run(big_d, "min20nuclei")

json.dump({"eligible_genes": int(elig.sum()), "background_n": len(background),
           "donors_all": all_d, "donors_min20": big_d},
          open(f"{OUT}/r2_12_setup.json", "w"), indent=1)
pd.Series(background).to_csv(f"{OUT}/background_symbols.txt", index=False, header=False)
pb.to_csv(f"{OUT}/pseudobulk_donors.tsv", sep="\t", index=False)
print("\nwrote DE tables, background and donor table to", OUT)
