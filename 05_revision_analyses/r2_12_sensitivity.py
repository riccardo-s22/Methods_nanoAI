"""Does the conventional route's recovery of resveratrol depend on how the signature
was cut? Repeat the connectivity-map step at several thresholds."""
import pandas as pd, numpy as np, gseapy as gp, sys
sys.stdout.reconfigure(encoding='utf-8')
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
OUT = str(rev_paths.OUT)
DOWN = ["LINCS_L1000_Chem_Pert_down","Drug_Perturbations_from_GEO_down"]
UP   = ["LINCS_L1000_Chem_Pert_up","Drug_Perturbations_from_GEO_up"]
ALIAS = {"plx4032":"vemurafenib","plx-4032":"vemurafenib"}
ARTIFACTS = {"hypochlorous","phosgene","monuron","laccaic","mt19c",
 "2,3,7,8-tetrachlorodibenzo-p-dioxin","lipopolysaccharide","halothane","cisplatin",
 "carboplatin","oxaliplatin","paraquat","rotenone","tunicamycin","thapsigargin",
 "hydrogen","ozone","formaldehyde","benzo","acrolein","vx","sodium"}
CONS = ["resveratrol","diclofenac","vemurafenib","methamphetamine","dexamethasone","morphine"]
bg = [l.strip() for l in open(f"{OUT}/background_symbols.txt") if l.strip()]

def run(genes, libs):
    genes = sorted(set(g for g in genes if g and not str(g).startswith("ENSG")))
    if len(genes) < 15: return {}
    r = gp.enrichr(gene_list=genes, gene_sets=libs, background=bg, outdir=None,
                   no_plot=True, verbose=False).results
    r = r[r["Adjusted P-value"] < 0.05]
    out = {}
    for term, ap in zip(r["Term"], r["Adjusted P-value"]):
        d = str(term).split(" ")[0].lower().strip(); d = ALIAS.get(d, d)
        if d in ARTIFACTS: continue
        out[d] = min(out.get(d, 1.0), float(ap))
    return out

for src in ("all15donors","min20nuclei"):
    de = pd.read_csv(f"{OUT}/pseudobulk_DE_{src}.tsv", sep="\t").sort_values("p")
    print(f"\n{'='*70}\n{src}")
    for label, sel in [("nominal p<0.05", de[de.p < 0.05]),
                       ("nominal p<0.01", de[de.p < 0.01]),
                       ("top 250 by p",   de.head(250)),
                       ("top 500 by p",   de.head(500)),
                       ("top 1000 by p",  de.head(1000))]:
        up_t = sel[sel.log2FC_TBI_vs_ctrl > 0]["gene_symbol"]
        dn_t = sel[sel.log2FC_TBI_vs_ctrl < 0]["gene_symbol"]
        found = {**run(up_t, DOWN), **run(dn_t, UP)}
        hit = [c for c in CONS if c in found]
        print(f"  {label:16s} ({len(up_t):4d} up / {len(dn_t):4d} down) -> "
              f"{len(found):3d} compounds | resveratrol "
              f"{'YES p=%.1e' % found['resveratrol'] if 'resveratrol' in found else 'no'} "
              f"| consensus {len(hit)}/6 {hit}")
