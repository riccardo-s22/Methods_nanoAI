"""R2.14, the question actually asked: do the DRUG nominations survive excluding any one
TBI donor? Only the rescue arms start from TBI cells, so those are recomputed per fold and
the induction arms are taken from the published per-gene tables (verified earlier to be
reproduced exactly by this pipeline)."""
import sys, random
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent)); import rev_paths; sys.path.insert(0, str(rev_paths.FT_CODE))
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np, pandas as pd, gseapy as gp
import statsmodels.stats.multitest as smt
from perturb_safeguards import load_donor_map, load_token_maps
from fast_ranksums import RankSums

BASE = rev_paths.GF_WORK
TOK  = BASE / "tokenized_paperQC_nGene1000/excitatory_neuron/GSE209552_excitatory_neurons_nGene1000.dataset"
OUT  = rev_paths.OUT
CAP, SEED, FDR, NMIN, PCT = 100_000, 42, 0.05, 50, 0.75
DOWN = ["LINCS_L1000_Chem_Pert_down","Drug_Perturbations_from_GEO_down"]
UP   = ["LINCS_L1000_Chem_Pert_up","Drug_Perturbations_from_GEO_up"]
ALIAS = {"plx4032":"vemurafenib","plx-4032":"vemurafenib"," vorinostat":"vorinostat"}
ARTIFACTS = {"hypochlorous","phosgene","monuron","laccaic","mt19c",
 "2,3,7,8-tetrachlorodibenzo-p-dioxin","lipopolysaccharide","halothane","cisplatin",
 "carboplatin","oxaliplatin","paraquat","rotenone","tunicamycin","thapsigargin",
 "hydrogen","ozone","formaldehyde","benzo","acrolein","vx","sodium"}
CONS = ["resveratrol","diclofenac","vemurafenib","methamphetamine","dexamethasone","morphine"]
PUB = {
 "induction_overexpress": BASE/"results/perturb_neurons_finetuned_control_to_tbi/stats_overexpress/excit_finetuned_overexpress_unfiltered_all_gene_ranked.tsv",
 "induction_delete":      BASE/"results/perturb_neurons_finetuned_control_to_tbi/stats_delete/excit_finetuned_delete_unfiltered_all_gene_ranked.tsv",
}
tok2ens, tok2sym = load_token_maps()
elig = set(int(t) for t in pd.read_csv(OUT/"eligible_tokens.csv")["gene_token"])
bg = [l.strip() for l in open(OUT/"background_symbols.txt") if l.strip()]
donors = np.array(load_donor_map(TOK, condition="TBI")[0])
Z = {a: np.load(OUT/f"shifts_{a}.npz") for a in ("rescue_delete","rescue_overexpress")}

def pub_hits(arm):
    d = pd.read_csv(PUB[arm], sep="\t")
    sig = d[(d.gene_token.isin(elig)) & (d.mean_shift > 0) & (d.goal_end_fdr < FDR)
            & (d.n_cells_perturbed >= NMIN)]
    if sig.empty: return set()
    fg = sig[sig.mean_shift > sig.mean_shift.quantile(PCT)]
    return set(fg.gene_symbol.dropna().astype(str)) - {"", "nan"}

def rescue_hits(arm, drop):
    z = Z[arm]; cells, tokens, shifts = z["cells"], z["tokens"], z["shifts"]
    keep = np.ones(len(shifts), bool) if drop is None else donors[cells] != drop
    t, s = tokens[keep], shifts[keep]
    o = np.argsort(t, kind='stable'); t, s = t[o], s[o]
    u = np.unique(t); b = np.searchsorted(t, u, 'left'); ee = np.append(b[1:], len(t))
    mega = s.tolist()
    if len(mega) > CAP: random.seed(SEED); mega = random.sample(mega, k=CAP)
    rs = RankSums(mega)
    rec = [(int(tk), float(s[i:j].mean()), float(rs.p(s[i:j])), int(j-i)) for tk,i,j in zip(u,b,ee)]
    df = pd.DataFrame(rec, columns=["gene_token","mean_shift","pval","n_cells"])
    df["fdr"] = smt.multipletests(df.pval, alpha=0.05, method="fdr_bh")[1]
    sig = df[(df.gene_token.isin(elig)) & (df.mean_shift > 0) & (df.fdr < FDR) & (df.n_cells >= NMIN)]
    if sig.empty: return set()
    fg = sig[sig.mean_shift > sig.mean_shift.quantile(PCT)]
    return {tok2sym.get(int(x), "") for x in fg.gene_token} - {""}

IND_OE, IND_DEL = pub_hits("induction_overexpress"), pub_hits("induction_delete")
print(f"induction arms from published tables: OE {len(IND_OE)}, DEL {len(IND_DEL)} targets")

def drugs(drop):
    inh = IND_OE | rescue_hits("rescue_delete", drop)
    act = IND_DEL | rescue_hits("rescue_overexpress", drop)
    c = inh & act; inh -= c; act -= c
    found = {}
    for genes, libs in ((inh, DOWN), (act, UP)):
        genes = sorted(g for g in genes if not g.startswith("ENSG"))
        if len(genes) < 15: continue
        r = gp.enrichr(gene_list=genes, gene_sets=libs, background=bg, outdir=None,
                       no_plot=True, verbose=False).results
        for term, ap in zip(*[r[r["Adjusted P-value"]<0.05][c] for c in ("Term","Adjusted P-value")]):
            d = str(term).split(" ")[0].lower().strip(); d = ALIAS.get(d, d)
            if d not in ARTIFACTS: found[d] = min(found.get(d, 1.0), float(ap))
    return found, len(inh), len(act)

base, ni, na = drugs(None)
print(f"FULL COHORT: INHIBIT {ni}, ACTIVATE {na} -> {len(base)} compounds; "
      f"consensus present {[c for c in CONS if c in base]}")
rows = []
for d in sorted(set(donors), key=lambda x: (len(x), x)):
    f, ni, na = drugs(d)
    rows.append(dict(excluded_donor=d, n_cells=int((donors==d).sum()), n_inhibit=ni, n_activate=na,
                     n_drugs=len(f), resveratrol=("YES" if "resveratrol" in f else "no"),
                     consensus=sum(c in f for c in CONS),
                     jaccard=round(len(set(f)&set(base))/max(1,len(set(f)|set(base))), 3)))
    print(f"  drop donor {d:>3} ({rows[-1]['n_cells']:4d} cells): {len(f):3d} compounds, "
          f"resveratrol {rows[-1]['resveratrol']}, consensus {rows[-1]['consensus']}/6")
r = pd.DataFrame(rows); r.to_csv(OUT/"r2_14_drug_lodo_TBIdonors.tsv", sep="\t", index=False)
print(f"\nresveratrol retained in {(r.resveratrol=='YES').sum()}/{len(r)} folds")
print(f"median consensus retained {r.consensus.median():.1f}/6 | median Jaccard {r.jaccard.median():.2f}")
