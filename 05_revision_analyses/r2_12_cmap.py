"""R2.12 benchmark, step 2: connectivity-map enrichment on the pseudobulk DE signatures,
using the same libraries, background, FDR threshold, name parsing and exclusion list as
the Geneformer route (scripts/excit_drug_repurpose.py)."""
import pandas as pd, numpy as np, gseapy as gp, sys, os, json
sys.stdout.reconfigure(encoding='utf-8')
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
OUT = str(rev_paths.OUT)

DOWN_LIBS = ["LINCS_L1000_Chem_Pert_down", "Drug_Perturbations_from_GEO_down"]
UP_LIBS   = ["LINCS_L1000_Chem_Pert_up",   "Drug_Perturbations_from_GEO_up"]
ALIAS = {"plx4032": "vemurafenib", "plx-4032": "vemurafenib", " vorinostat": "vorinostat"}
ARTIFACTS = {"hypochlorous","phosgene","monuron","laccaic","mt19c",
             "2,3,7,8-tetrachlorodibenzo-p-dioxin","lipopolysaccharide","halothane",
             "cisplatin","carboplatin","oxaliplatin","paraquat","rotenone","tunicamycin",
             "thapsigargin","hydrogen","ozone","formaldehyde","benzo","acrolein","vx","sodium"}
CONSENSUS = ["resveratrol","diclofenac","vemurafenib","methamphetamine","dexamethasone","morphine"]

background = [l.strip() for l in open(f"{OUT}/background_symbols.txt") if l.strip()]
print(f"background: {len(background)} symbols")

def drug_name(term):
    d = str(term).split(" ")[0].lower().strip()
    return ALIAS.get(d, d)

def enrich(genes, libs, tag):
    genes = sorted(set(g for g in genes if g and not g.startswith("ENSG")))
    if len(genes) < 15:
        print(f"  [{tag}] only {len(genes)} genes -> skipped (same rule as the original screen)")
        return pd.DataFrame()
    d = f"{OUT}/enrichr_{tag}"; os.makedirs(d, exist_ok=True)
    r = gp.enrichr(gene_list=genes, gene_sets=libs, background=background,
                   outdir=d, no_plot=True, verbose=False).results.copy()
    r.to_csv(f"{d}/allterms.csv", index=False)
    print(f"  [{tag}] {len(genes)} genes -> {len(r)} terms, "
          f"{(r['Adjusted P-value'] < 0.05).sum()} significant")
    return r

def rank(dn, up, tag):
    rows = []
    for r, direction in [(dn, "down/inhibit"), (up, "up/activate")]:
        if r.empty: continue
        rr = r[r["Adjusted P-value"] < 0.05].copy()
        if rr.empty: continue
        rr["drug"] = rr["Term"].map(drug_name)
        rr["mlog10adjp"] = -np.log10(rr["Adjusted P-value"].clip(lower=1e-300))
        rr["direction"] = direction
        rows.append(rr[["drug","direction","Term","Gene_set","Adjusted P-value","Odds Ratio","mlog10adjp"]])
    if not rows:
        print(f"  [{tag}] no significant drug terms in either direction")
        return pd.DataFrame()
    allr = pd.concat(rows, ignore_index=True)
    agg = (allr.groupby("drug").agg(n_terms=("Term","size"),
             directions=("direction", lambda x: "+".join(sorted(set(x)))),
             sum_signal=("mlog10adjp","sum"), best_adjp=("Adjusted P-value","min"))
           .reset_index())
    agg["both_axes"] = agg["directions"].str.contains(r"\+")
    agg["artifact"] = agg["drug"].isin(ARTIFACTS)
    agg = agg.sort_values(["artifact","both_axes","sum_signal"], ascending=[True,False,False]).reset_index(drop=True)
    agg.to_csv(f"{OUT}/conventional_drug_candidates_{tag}.tsv", sep="\t", index=False)
    clean = agg[~agg["artifact"]].reset_index(drop=True)
    print(f"\n  [{tag}] unique drugs {len(agg)} | after exclusions {len(clean)}")
    print(clean.head(25).to_string(index=False))
    hit = [c for c in CONSENSUS if c in set(clean["drug"])]
    print(f"\n  consensus compounds recovered by the conventional route: "
          f"{hit if hit else 'NONE'}  ({len(hit)}/6)")
    print(f"  resveratrol recovered: {'YES' if 'resveratrol' in set(clean['drug']) else 'NO'}")
    return clean

summary = {}
for tag, src in [("all15donors","all15donors"), ("min20nuclei","min20nuclei")]:
    de = pd.read_csv(f"{OUT}/pseudobulk_DE_{src}.tsv", sep="\t")
    print(f"\n{'='*70}\n{tag}: {len(de)} eligible genes tested, "
          f"{(de['fdr']<0.05).sum()} at FDR<0.05, {(de['p']<0.05).sum()} at nominal p<0.05")
    # No gene survives correction, so the signatures are taken at nominal p<0.05 -- the
    # most favourable treatment of the conventional route -- and that is stated as such.
    up_tbi = de[(de['p'] < 0.05) & (de['log2FC_TBI_vs_ctrl'] > 0)]['gene_symbol']
    dn_tbi = de[(de['p'] < 0.05) & (de['log2FC_TBI_vs_ctrl'] < 0)]['gene_symbol']
    print(f"  signature: {len(up_tbi)} up in TBI (query drug-DOWN), "
          f"{len(dn_tbi)} down in TBI (query drug-UP)")
    dn = enrich(up_tbi, DOWN_LIBS, f"{tag}_inhibit_down")
    up = enrich(dn_tbi, UP_LIBS, f"{tag}_activate_up")
    clean = rank(dn, up, tag)
    summary[tag] = dict(n_fdr=int((de['fdr']<0.05).sum()), n_nominal=int((de['p']<0.05).sum()),
                        n_up=int(len(up_tbi)), n_down=int(len(dn_tbi)),
                        drugs=list(clean['drug']) if len(clean) else [],
                        consensus_recovered=[c for c in CONSENSUS if len(clean) and c in set(clean['drug'])])
json.dump(summary, open(f"{OUT}/r2_12_summary.json","w"), indent=1)
print("\nwrote", f"{OUT}/r2_12_summary.json")
