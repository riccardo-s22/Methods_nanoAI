"""Audit both SWCNT reads using the Figure 4B model and R2.7 bootstrap."""
import csv
from itertools import combinations
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out = rev_paths.OUT
archive = rev_paths.EXP3
package = rev_paths.DATA04
reference = np.load(package/"chirality_features/exp3_3H_peakfeats.npz")
groups = ["sham", "tbi", "resv_tbi", "mg132_tbi", "resv_sham", "mg132_sham"]
draw = np.random.default_rng(0).integers(0, 32, (5000, 3, 32))
records = []
for hour in (3, 6):
    files = sorted(archive.glob(f"*{hour}H__*.txt"))
    assert len(files) == 10
    for plate in ("TBI", "SHAM"):
        assert sorted(int(p.stem.split("__")[-1]) for p in files if p.name.startswith(plate)) == [570,640,670,750,780]
    if hour == 3:
        for p in files:
            assert p.read_bytes() == (package/"spectra"/p.name).read_bytes()
    with (archive/f"exp3_{hour}H_chirality_peak_features.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert {r["timepoint"] for r in rows} == {f"{hour}H"}
    ids = [(r["plate"], r["well_row"], r["well_col"], r["group"]) for r in rows]
    assert len(set(k[:3] for k in ids)) == len(rows) == 190
    if hour == 3:
        first_ids = ids
    else:
        assert first_ids == ids
    cols = [k for k in rows[0] if k.startswith("max_")]
    assert len(cols) == 12
    features = {}
    for g in groups + ["swcnt_noncm"]:
        m = np.array([[float(r[k]) for k in cols] for r in rows if r["group"] == g])
        if hour == 3:
            np.testing.assert_array_equal(m, reference["MX_"+g])
        m += 1e-6
        features[g] = np.column_stack([np.log10(m[:,a]/m[:,b]) for a,b in combinations(range(12),2)])
    assert [len(features[g]) for g in groups] == [32,32,32,32,32,24]
    # Match the SVD tolerance and unit-length discriminant of Figure 4B.
    control = np.vstack((features["sham"], features["tbi"]))
    mu, sd = control.mean(0), control.std(0)
    z = (control-mu)/sd
    means = z.reshape(2,32,66).mean(1)
    dev = z - np.repeat(means,32,axis=0)
    scale = dev.std(0)
    _,sv,vt = np.linalg.svd(dev/scale,full_matrices=False)
    keep = sv > 1e-4*np.sqrt(len(dev)-2)
    transform = vt[keep].T/scale[:,None]/sv[keep]
    w = transform @ (transform.T @ (means[1]-means[0]))
    w /= np.linalg.norm(w)
    scores = {g:(features[g]-mu)/sd @ w for g in groups}
    actual = [scores[g].mean() for g in groups]
    expected = {3:[-.220,.220,.029,.199,-.370,-.093],6:[-.068,.068,.073,.032,.043,-.034]}
    print(hour, actual)
    np.testing.assert_allclose(actual, expected[hour], atol=.001)
    for drug, g in [("Resveratrol","resv_tbi"), ("MG132","mg132_tbi")]:
        s,b,d = (scores[x] for x in ("sham","tbi",g))
        shift = 100*(b.mean()-d.mean())/(b.mean()-s.mean())
        sb,bb,db = [a[draw[:,i]].mean(1) for i,a in enumerate((s,b,d))]
        valid = np.abs(bb-sb)>1e-9
        lo,hi = np.percentile(100*(bb-db)[valid]/(bb-sb)[valid], [2.5,97.5])
        records.append(dict(drug=drug, hours=hour, wells_per_group=len(s),
                            sham_vehicle_mean=s.mean(), blast_vehicle_mean=b.mean(),
                            blast_drug_mean=d.mean(), shift_pct=shift,
                            fixed_axis_ci_low_pct=lo, fixed_axis_ci_high_pct=hi))
records.sort(key=lambda r:(r["drug"]=="MG132", r["hours"]))
base = out/"R2.22_incubation_comparison"
with open(str(base)+".csv", "w", newline="") as f:
    writer=csv.DictWriter(f, fieldnames=records[0])
    writer.writeheader()
    writer.writerows(records)

plt.rcParams.update({"pdf.fonttype":42,"font.family":"DejaVu Sans","font.size":10})
ink, sub = "#162F46","#425D71"
fig = plt.figure(figsize=(8,4.35))
ax = fig.add_axes([.306,.33,.417,.455])
def label(x,y,t,size=10,color=ink,weight="normal",ha="left"):
    fig.text(x,y,t,fontsize=size,color=color,fontweight=weight,ha=ha,va="center")
label(.04,.923,"SWCNT incubation and the spectral shift in blast media",15,ink,"bold")
label(.04,.852,"Each estimate uses the sham and blast vehicle means from the same read.",10,sub)
ax.set(xlim=(-53,70),ylim=(-.55,3.55),xticks=[-40,-20,0,20,40,60],yticks=[])
ax.spines[:].set_visible(False)
ax.tick_params(length=0,colors=sub,labelsize=9)
ax.grid(axis="x",c="#e0e9ef",lw=.8)
ax.axvline(0,color=ink,lw=1)
ax.axhline(1.5,color="#d2dee6",lw=.8)
for i,r in enumerate(records):
    x,l,h = (r[k] for k in ["shift_pct","fixed_axis_ci_low_pct","fixed_axis_ci_high_pct"])
    y=3-i
    pos = .33+.455*(y+.55)/4.1
    color = "#006D70" if r["hours"]==3 else "#874B20"
    label(.04,pos,r["drug"],10,ink,"bold")
    label(.22,pos,str(r["hours"])+" h",10,color,"bold")
    ax.errorbar(x,y,xerr=[[x-l],[h-x]],fmt="o" if i%2==0 else "s",color=color,lw=2,capsize=3,ms=6)
    label(.96,pos,f"{x:.1f}%  [{l:.1f}, {h:.1f}]".replace("-","−"),9.5,ink,ha="right")
label(.51,.227,"Shift toward sham (% of the vehicle gap)",10,ink,"bold","center")
label(.04,.145,"Points show the shift from blast vehicle. Bars show 95% bootstrap intervals (5,000 resamples,",9,sub)
label(.04,.098,"32 wells per group). Each read uses a separately fitted axis held fixed during resampling.",9,sub)
label(.04,.051,"The same plates were read twice. No test of a difference between incubation times was performed.",9,sub)
fig.savefig(str(base)+".pdf")
