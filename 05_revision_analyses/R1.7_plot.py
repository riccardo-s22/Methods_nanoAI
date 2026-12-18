from pathlib import Path
import sys
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out = rev_paths.OUT
sys.dont_write_bytecode = True
import xexp_load as L
em = np.loadtxt(next((rev_paths.EXP2 / "2h").glob("*__570.txt")))[:, 0]
assert np.max(abs(np.loadtxt(rev_paths.EXP1/"tbi/E2__570_WL.txt").ravel()-em)) < .01
assert len(em) == 512
plt.rcParams.update({"pdf.fonttype":42,"font.family":"DejaVu Sans","font.size":9,
                     "axes.spines.right":False,"axes.spines.top":False,
                     "axes.linewidth":.7,"axes.edgecolor":"#5A6974",
                     "xtick.color":"#273847","ytick.color":"#273847",
                     "xtick.major.size":3,"ytick.major.size":3})
navy, blue, red, grey = "#152C40", "#3A89B9", "#DA6E3B", "#D7E0E5"
fig, axes = plt.subplots(2,2,figsize=(9.6,6.45),sharex=True,sharey=True)
fig.subplots_adjust(left=.11,right=.984,bottom=.15,top=.827,hspace=.41,wspace=.10)
records = {"Emission (nm)":em}
for row,(exp,loader) in enumerate([(1,L.load_exp1),(2,L.load_exp2)]):
    for col,tp in enumerate(["2h","24h"]):
        cube,wells,y=loader(tp)
        if col==0:
            pairs=(wells,y)
        else:
            assert all(np.array_equal(a,b) for a,b in zip(pairs,(wells,y)))
        norm=cube/cube.sum(1,keepdims=True)
        ds=(norm[y==1].mean(0)-norm[y==0].mean(0)).mean(1)
        assert abs(ds.sum())<1e-12
        centroid=ds@em
        pos=ds.clip(min=0)
        redpct=100*pos[em>=1130].sum()/pos.sum()
        win=(em>=900)&(em<=1450)
        print(exp,tp,"mean centroid contrast",centroid,"red %",redpct,
              "900-1450 nm red %",100*pos[win&(em>=1130)].sum()/pos[win].sum())
        records[f"Experiment {exp} {tp} blast minus sham"]=ds
        ax=axes[row,col]
        ax.set_xlim(em[0],em[-1])
        ax.set_ylim(-10.6,9.3)
        ax.set_xticks([900,1050,1200,1350,1500,1650])
        ax.set_yticks([-10,-5,0,5])
        ax.tick_params(labelbottom=True, labelsize=8.5)
        v=ds*1e4
        ax.axhline(0,color="#708493",lw=.75)
        ax.axvline(1130,color="#708493",lw=.85,ls=(0,(3,3)))
        ax.fill_between(em,v,0,where=v<0,interpolate=True,color=grey)
        for mask,color in [(em<1130,blue),(em>=1130,red)]:
            ax.fill_between(em,v,0,where=(v>0)&mask,interpolate=True,color=color,alpha=.83)
        ax.plot(em,v,lw=1.05,color=navy)
        ax.set_title(f"Experiment {exp}    /    {2 if col==0 else 24} h",loc="left",pad=8,
                     fontsize=10.4,fontweight="bold",color=navy)
        ax.text(.99,1.05,f"n = {len(y)//2} per group",ha="right",va="bottom",
                transform=ax.transAxes,color="#455E70",fontsize=8.8)
        ax.text(.972,.093,f"Centroid difference   {centroid:+.2f} nm".replace("-", "\u2212")+
                f"\nGain below 1,130 nm   {100-redpct:.1f}%"+
                f"\nGain at or above   {redpct:.1f}%",ha="right",va="bottom",fontsize=8.5,
                linespacing=1.45,color=navy,transform=ax.transAxes)
fig.text(.032,.495,"Blast minus sham, normalized emission (\u00d710\u207b\u2074)",
         rotation=90,ha="center",va="center",fontsize=10,color=navy)
fig.text(.545,.067,"Emission wavelength (nm)",ha="center",fontsize=10,color=navy)
fig.text(.11,.953,"Spectral differences after 2 h and 24 h of SWCNT exposure",
         fontsize=14,weight="bold",color=navy)
fig.legend(handles=[Patch(facecolor=blue,label="Gain below 1,130 nm"),
                    Patch(facecolor=red,label="Gain at or above 1,130 nm"),
                    Patch(facecolor=grey,label="Loss"),
                    Line2D([0],[0],color=navy,lw=1,label="Mean difference")],
           loc="upper left",bbox_to_anchor=(.101,.932),ncol=4,frameon=False,
           handlelength=1.45,handletextpad=.6,columnspacing=2,fontsize=9)
base=out/"R1.7_spectral_differences"
# Keep the underlying contrasts in their original normalized units.
with Path(str(base)+".csv").open("w",newline="",encoding="utf-8-sig") as file:
    writer=csv.writer(file)
    writer.writerow(records.keys())
    writer.writerows(zip(*records.values()))
fig.savefig(str(base)+".pdf")
plt.close(fig)
