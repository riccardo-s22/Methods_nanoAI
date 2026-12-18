"""R2.12 step 3: compare the conventional candidate list with the Geneformer route."""
import pandas as pd, numpy as np, sys
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8')
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
OUT = str(rev_paths.OUT)
GF  = str(rev_paths.GF_DRUG)

ARTIFACTS = {"hypochlorous","phosgene","monuron","laccaic","mt19c",
             "2,3,7,8-tetrachlorodibenzo-p-dioxin","lipopolysaccharide","halothane",
             "cisplatin","carboplatin","oxaliplatin","paraquat","rotenone","tunicamycin",
             "thapsigargin","hydrogen","ozone","formaldehyde","benzo","acrolein","vx","sodium"}

ft = pd.read_csv(f"{GF}/FT/drug_candidates_ranked_union.tsv", sep="\t")
ft = ft[~ft["drug"].isin(ARTIFACTS)].reset_index(drop=True)
print(f"Geneformer FT route: {len(ft)} compounds after exclusions")
print(ft[["drug","sum_signal","directions"]].head(20).to_string(index=False))

cons = pd.read_csv(f"{GF}/crossmodel_consensus.tsv", sep="\t")
cons = cons[~cons["drug"].isin(ARTIFACTS)]
print(f"\ncross-model consensus (the six): {list(cons['drug'])}")

for tag in ("all15donors","min20nuclei"):
    cv = pd.read_csv(f"{OUT}/conventional_drug_candidates_{tag}.tsv", sep="\t")
    cv = cv[~cv["artifact"]].reset_index(drop=True)
    print(f"\n{'='*72}\n{tag}: conventional route returns {len(cv)} compounds")
    shared = sorted(set(cv["drug"]) & set(ft["drug"]))
    print(f"  shared with the Geneformer FT list: {len(shared)} -> {shared}")
    print(f"  of the six consensus compounds: "
          f"{sorted(set(cv['drug']) & set(cons['drug']))}")
    if len(shared) >= 3:
        a = cv.set_index("drug").loc[shared, "sum_signal"]
        b = ft.set_index("drug").loc[shared, "sum_signal"]
        rho, p = stats.spearmanr(a.values, b.values)
        print(f"  Spearman rank correlation of signal over the {len(shared)} shared "
              f"compounds: rho = {rho:.3f}, p = {p:.3f}")
    # specificity comparison
    print(f"  list length: conventional {len(cv)} vs Geneformer FT {len(ft)} "
          f"vs cross-model consensus {len(cons)}")
