"""R2.14: leave-one-donor-out robustness of the FINE-TUNED in silico perturbation
screen. Caches per-(cell, gene) shifts once per arm, then recomputes the ISP
statistics for every donor exclusion exactly as script 10 does, and compares each
fold's gene ranking with the full-cohort ranking."""
import sys, time, random, pickle
from pathlib import Path
from collections import defaultdict
sys.path.insert(0, str(Path(__file__).resolve().parent)); import rev_paths; sys.path.insert(0, str(rev_paths.FT_CODE))
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np, pandas as pd
import statsmodels.stats.multitest as smt
from scipy.stats import ranksums, spearmanr
from perturb_safeguards import (RunSpec, iter_per_cell_shifts, load_donor_map,
                                load_token_maps, make_parse_full_run)
from fast_ranksums import RankSums

BASE = rev_paths.GF_WORK
TOK  = BASE / "tokenized_paperQC_nGene1000/excitatory_neuron/GSE209552_excitatory_neurons_nGene1000.dataset"
OUT  = rev_paths.OUT
OUT.mkdir(parents=True, exist_ok=True)
CAP, SEED = 100_000, 42

ARMS = {
 "rescue_delete":       dict(dir="perturb_neurons_finetuned_tbi_to_control/chunks_delete",
                             prefix="excit_finetuned_rescue", mode="delete", start="TBI", goal="control", total=2047),
 "rescue_overexpress":  dict(dir="perturb_neurons_finetuned_tbi_to_control/chunks_overexpress",
                             prefix="excit_finetuned_rescue", mode="overexpress", start="TBI", goal="control", total=2047),
 "induction_delete":    dict(dir="perturb_neurons_finetuned_control_to_tbi/chunks_delete",
                             prefix="excit_finetuned", mode="delete", start="control", goal="TBI", total=3978),
 "induction_overexpress":dict(dir="perturb_neurons_finetuned_control_to_tbi/chunks_overexpress",
                             prefix="excit_finetuned", mode="overexpress", start="control", goal="TBI", total=3978),
}

def isp_stats(cells, tokens, shifts, keep_mask):
    """Geneformer's isp_stats_to_goal_state on the kept cells."""
    c, t, s = cells[keep_mask], tokens[keep_mask], shifts[keep_mask]
    order = np.argsort(t, kind='stable')
    t, s = t[order], s[order]
    bounds = np.searchsorted(t, np.unique(t), side='left')
    uniq = np.unique(t)
    ends = np.append(bounds[1:], len(t))
    mega = s.tolist()
    if len(mega) > CAP:
        random.seed(SEED); mega = random.sample(mega, k=CAP)
    rs = RankSums(mega)
    rows = []
    for tok, b, e in zip(uniq, bounds, ends):
        v = s[b:e]
        rows.append((int(tok), float(v.mean()), float(rs.p(v)), int(v.size)))
    df = pd.DataFrame(rows, columns=["gene_token", "mean_shift", "pval", "n_cells"])
    df["fdr"] = smt.multipletests(df["pval"], alpha=0.05, method="fdr_bh")[1]
    return df

tok2ens, tok2sym = load_token_maps()
report = []
for arm, cfg in ARMS.items():
    t0 = time.time()
    donors, _ = load_donor_map(TOK, condition=cfg["start"])
    donors = np.array(donors)
    spec = RunSpec(chunks_dir=BASE / "results" / cfg["dir"],
                   parse_fn=make_parse_full_run(cfg["prefix"], cfg["mode"]),
                   cells_per_chunk=56, total_tbi_cells=cfg["total"], goal_state=cfg["goal"])
    cache = OUT / f"shifts_{arm}.npz"
    if cache.exists():
        z = np.load(cache); cells, tokens, shifts = z["cells"], z["tokens"], z["shifts"]
    else:
        C, T, Sv = [], [], []
        for ci, tk, sh in iter_per_cell_shifts(spec):
            C.append(ci); T.append(tk); Sv.append(sh)
        cells = np.array(C, dtype=np.int32); tokens = np.array(T, dtype=np.int32)
        shifts = np.array(Sv, dtype=np.float64)
        np.savez_compressed(cache, cells=cells, tokens=tokens, shifts=shifts)
    print(f"\n{'='*74}\n{arm}: {len(shifts):,} (cell,gene) shifts, "
          f"{len(np.unique(tokens)):,} genes, {len(set(donors))} start-state donors "
          f"[{time.time()-t0:.0f}s]")

    if arm == "rescue_delete":
        _o = np.argsort(tokens, kind="stable"); _t, _s = tokens[_o], shifts[_o]
        _u = np.unique(_t); _b = np.searchsorted(_t, _u, "left"); _e = np.append(_b[1:], len(_t))
        _m = _s.tolist(); random.seed(SEED); _m = random.sample(_m, k=CAP) if len(_m) > CAP else _m
        _rs = RankSums(_m); _w = 0.0
        for _k in np.linspace(0, len(_u) - 1, 120).astype(int):
            _v = _s[_b[_k]:_e[_k]]
            _w = max(_w, abs(_rs.p(_v) - ranksums(_m, _v).pvalue))
        print(f"  fast rank-sum validated on real data: max |dp| = {_w:.3e}")
        assert _w < 1e-12, "fast rank-sum diverges on real data"
    full = isp_stats(cells, tokens, shifts, np.ones(len(shifts), bool)).set_index("gene_token")
    full_rank = full["mean_shift"]
    top100_full = set(full_rank.sort_values(ascending=False).head(100).index)

    rows = []
    for d in sorted(set(donors), key=lambda x: (len(x), x)):
        keep = donors[cells] != d
        if keep.sum() == 0: continue
        f = isp_stats(cells, tokens, shifts, keep).set_index("gene_token")
        common = full_rank.index.intersection(f.index)
        rho, p = spearmanr(full_rank.loc[common].values, f.loc[common, "mean_shift"].values)
        t100 = set(f["mean_shift"].sort_values(ascending=False).head(100).index)
        rows.append(dict(excluded_donor=d, n_cells_dropped=int((donors == d).sum()),
                         genes=len(f), spearman_vs_full=rho,
                         top100_overlap=len(t100 & top100_full)/100,
                         n_fdr_sig=int((f["fdr"] < 0.05).sum())))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / f"r2_14_lodo_{arm}.tsv", sep="\t", index=False)
    print(r.to_string(index=False))
    print(f"  full cohort: {len(full)} genes, {int((full['fdr']<0.05).sum())} at FDR<0.05")
    print(f"  MEDIAN Spearman vs full-cohort ranking: {r['spearman_vs_full'].median():.3f} "
          f"(range {r['spearman_vs_full'].min():.3f} to {r['spearman_vs_full'].max():.3f})")
    print(f"  MEDIAN top-100 overlap: {r['top100_overlap'].median():.2f} "
          f"(range {r['top100_overlap'].min():.2f} to {r['top100_overlap'].max():.2f})")
    report.append(dict(arm=arm, median_rho=float(r['spearman_vs_full'].median()),
                       min_rho=float(r['spearman_vs_full'].min()), max_rho=float(r['spearman_vs_full'].max()),
                       median_top100=float(r['top100_overlap'].median()),
                       n_donors=len(r), full_fdr_sig=int((full['fdr']<0.05).sum())))
pd.DataFrame(report).to_csv(OUT / "r2_14_summary.tsv", sep="\t", index=False)
print("\n\n=== SUMMARY ===")
print(pd.DataFrame(report).to_string(index=False))
