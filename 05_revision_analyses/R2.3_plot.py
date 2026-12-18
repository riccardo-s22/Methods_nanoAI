"""Rebuild R2.3 from the two instrument exports for each of five excitations."""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out = rev_paths.OUT
data = rev_paths.EXP2
exc = [570, 640, 670, 750, 780]
blue, red, ink = "#1269A5", "#D14A2D", "#192F44"
colors = [blue, red]
plt.rcParams.update({"pdf.fonttype":42, "font.size":9, "font.family":"DejaVu Sans",
    "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#627684",
    "axes.linewidth":.7, "axes.labelcolor":ink, "text.color":ink, "xtick.color":ink,
    "ytick.color":ink, "xtick.labelsize":8, "ytick.labelsize":8, "path.simplify":False})
fig, axes = plt.subplots(3, 2, figsize=(9.1, 7.35), sharex=True, sharey="row")
fig.subplots_adjust(left=.101, right=.985, bottom=.105, top=.828, hspace=.205, wspace=.105)
fig.text(.04,.953,"Sham and blast spectra before and after normalization",fontsize=14,weight="bold")
fig.text(.04,.911,"32 wells per group   /   Thin lines show individual wells. Bold lines show group means.",fontsize=9)
fig.legend(handles=[Line2D([],[],color=c,lw=2,label=g) for c,g in zip(colors,["Sham","Blast"])],
           frameon=False, loc="upper right",bbox_to_anchor=(.99,.941),ncol=2,columnspacing=1.2)
fig.text(.54,.035,"Emission wavelength (nm)",ha="center",fontsize=10)
fix, panels = plt.subplots(2,2,figsize=(10,6.6),sharex=True,sharey="row")
fix.subplots_adjust(left=.102, right=.986, bottom=.105, top=.904, hspace=.28, wspace=.115)
fix.text(.54,.028,"Emission wavelength (nm)",ha="center",fontsize=10)
records, sums = {}, []
ref = np.loadtxt(out/"R1.7_spectral_differences.csv",delimiter=",",skiprows=1)
for j,h in enumerate([2,24]):
    raw = np.stack([np.loadtxt(next((data/f"{h}h").glob(f"*__{e}.txt"))) for e in exc])
    assert raw.shape==(5,512,97) and np.isfinite(raw).all()
    em = raw[0,:,0]
    assert np.all(raw[:,:,0]==em) and np.all(em==ref[:,0]) and np.all(np.diff(em)>0)
    records["Emission (nm)"]=em
    cube=raw[:,:,1:]
    col=np.tile(np.arange(1,13),8)
    ix=[np.flatnonzero(np.isin(col,g)) for g in [[2,4,6,8],[3,5,7,9],[1],[10],[11],[12]]]
    ix[2]=ix[2][1:]  # exclude A1 placeholder
    assert list(map(len,ix))==[32,32,7,8,8,8]
    keep=np.concatenate(ix)
    assert np.array_equal(np.sort(keep),np.arange(1,96))
    tot=cube.sum(1)
    assert (tot[:,keep]>0).all()
    shape=cube/tot[:,None,:]
    np.testing.assert_allclose(shape[:,:,keep].sum(1),1)
    means=[shape[:,:,idx].mean(2) for idx in ix]
    delta=[(v-means[0]).mean(0) for v in means]
    np.testing.assert_allclose(delta[1],ref[:,3+j],atol=1e-14)
    print(h, "h, minimum difference (nm)",em[delta[1].argmin()])
    for name,q in [("670 nm",tot[2]),("five excitations",tot.sum(0))]:
        a,b=[q[l] for l in ix[:2]]
        print(name, "ratio and p", b.mean()/a.mean(),mannwhitneyu(a,b,alternative="two-sided").pvalue)
    top, mid, low=axes[:,j]
    top.set_title(f"{h} h incubation",weight="bold",fontsize=11,pad=9)
    a,c=panels[:,1-j]
    name="Figure S1" if j==0 else "Figure 1"
    a.set_title(name+"A     /     "+str(h)+" h, 670 nm excitation",fontsize=10,weight="bold",loc="left",pad=10)
    c.set_title(name+"C     /     "+str(h)+" h, five excitations",fontsize=10,weight="bold",loc="left",pad=10)
    for k,g in enumerate(["Sham","Blast"]):
        s=cube[2][:,ix[k]]
        top.plot(em,s*1e13,lw=.46,alpha=.19,color=colors[k],zorder=1)
        top.plot(em,s.mean(1)*1e13,lw=1.55,color=colors[k],zorder=3)
        mid.plot(em,means[k][2]*1e3,lw=1.5,color=colors[k])
        a.plot(em,means[k][2],color=colors[k],lw=1.55,label=g)
        for label,y in [("raw mean",s.mean(1)),("raw SD",s.std(1,ddof=1)),("mean normalized",means[k][2])]:
            records[f"{h}h {g} 670 nm {label}"]=y
        for idx in ix[k]:
            well="ABCDEFGH"[idx//12]+str(idx%12+1)
            sums.append([h,well,g,*tot[:,idx],tot[:,idx].sum()])
            records[f"{h}h {g} {well} raw 670 nm"]=cube[2,:,idx]
    a.legend(frameon=False,loc="upper right")
    a.set_ylim(-.001,.0122)
    for ax in [a,c]:
        ax.set_xlim(900,1450)
        ax.set_xticks(np.arange(900,1451,100))
    c.axhline(0,color="#697783",ls="--",lw=.8)
    for idx,lab,clr in zip([2,3,4,5,1],["Unconditioned","25% blast","50% blast","75% blast","Blast"],
                            ["#7F8C8D","#91D3B0","#49AD79","#14774D",red]):
        c.plot(em,delta[idx]*1e4,lw=1.4 if idx==1 else 1.05,color=clr,label=lab)
        records[f"{h}h {lab} minus sham normalized five excitations"]=delta[idx]
    c.set_ylim(-9,5)
    c.legend(frameon=False,loc="lower right",fontsize=8)
    low.axhline(0,color="#697783",lw=.8)
    low.plot(em,delta[1]*1e4,lw=1.35,color=ink)
    low.fill_between(em,0,delta[1]*1e4,color="#BAD5DE",alpha=.72)
    for ax in [top,mid,low]:
        ax.set_xlim(em[0],em[-1])
        ax.set_xticks([900,1050,1200,1350,1500,1650])
        ax.tick_params(length=3)
    top.set(ylim=(-.55,9.5),yticks=[0,3,6,9])
    mid.set(ylim=(-.7,12.6),yticks=[0,4,8,12])
    low.set(ylim=(-9.2,5.1),yticks=[-8,-4,0,4])
    for ax,lbl in zip([top,mid,low],["Raw, 670 nm","Normalized, 670 nm","Five excitations"]):
        ax.text(.974,.91 if ax!=low else .1,lbl,ha="right",va="top" if ax!=low else "bottom",
                transform=ax.transAxes,fontsize=8.5,color="#455E70")
for ax,label,letter in zip(axes[:,0],["Intensity\n(×10⁻¹³ a.u.)","Normalized\nintensity (×10⁻³)","Blast − sham\n(×10⁻⁴)"],"ABC"):
    ax.set_ylabel(label,fontsize=9.4)
    ax.text(-.18,1.015,letter,transform=ax.transAxes,weight="bold",fontsize=12)
panels[0,0].set_ylabel("Normalized intensity",fontsize=10)
panels[1,0].set_ylabel("Group − sham (×10⁻⁴)",fontsize=10)
for f,stem in [(fig,"R2.3_raw_and_normalized"),(fix,"R2.3_replacement_panels")]:
    f.savefig(out/(stem+".pdf"))
    plt.close(f)
with (out/"R2.3_spectra.csv").open("w",newline="",encoding="utf-8-sig") as file:
    w=csv.writer(file)
    w.writerow(records.keys())
    w.writerows(zip(*records.values()))
with (out/"R2.3_well_totals.csv").open("w",newline="",encoding="utf-8-sig") as file:
    w=csv.writer(file)
    w.writerow(["Incubation (h)","Well","Condition",*[str(e)+" nm sum" for e in exc],"Total across five excitations"])
    w.writerows(sums)
