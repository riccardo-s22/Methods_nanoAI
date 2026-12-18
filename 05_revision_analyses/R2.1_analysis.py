"""R2.1 exploratory reanalysis. Run from the revision_analysis_20261214 folder with NumPy, SciPy and Matplotlib.
Read the archived experiment 3 spectra and the corrected well map. Output the figure and the two out-of-fold scores per well.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
from pathlib import Path
import numpy as np, csv
from itertools import combinations
from scipy import stats
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out=rev_paths.OUT
base=rev_paths.DATA04
z=np.load(base/'chirality_features/exp3_3H_peakfeats.npz')
a,b=np.array(list(combinations(range(12),2))).T
G=['sham','tbi','mg132_sham','mg132_tbi','resv_sham','resv_tbi']
raw={}
for pl in ['SHAM','TBI']:
 files={int(p.stem.split('__')[-1]):p for p in (base/'spectra').glob(pl+'*3H*.txt')}
 mats=[np.loadtxt(files[k]) for k in [570,640,670,750,780]]
 em=mats[0][:,0];raw[pl]=np.stack([t[:,2:].T for t in mats],axis=-1)
rec=list(csv.DictReader((base/'per_well_scores/exp3_3H_organoid_scores.csv').open()))
records=[r for g0 in G for r in rec if r['group']==g0]
g=np.array([G.index(r['group']) for r in records])
row=np.array([ord(r['well'][0])-65 for r in records])
col=np.array([int(r['well'][1:]) for r in records])
assert len(g)==184 and all(set(col[g==i])==set(range(start,start+4)) for i,start in enumerate([1,5,9,1,5,9]))
assert all(np.all(row[g==i]==np.arange(sum(g==i))//4) for i in range(6))
cube=np.stack([raw[r['plate']][12*ro+co-1] for r,ro,co in zip(records,row,col)])
S=cube/cube.sum(1,keepdims=True)
shape=S.reshape(len(g),-1)
m=np.vstack([z['MX_'+u] for u in G])
rat=np.log10((m[:,a]+1e-6)/(m[:,b]+1e-6))
def auc(y,v):
 y=y.astype(bool);return (stats.rankdata(v)[y].sum()-y.sum()*(y.sum()+1)/2)/(y.sum()*(~y).sum())
# Fit a pooled within-class LDA direction by SVD. Anchor training means at 0 and 1.
def fit(X,sel,pos):
 A=X[sel]; y=pos[sel];mu=A.mean(0);sd=A.std(0)
 Z=(A-mu)/sd
 base0=Z[~y].mean(0);base1=Z[y].mean(0)
 C=Z-np.where(y[:,None],base1,base0)
 scale=C.std(0)
 _,sv,Vt=np.linalg.svd(C/scale,full_matrices=False)
 ok=sv>1e-4*np.sqrt(len(C)-2)
 V=Vt[ok].T/scale[:,None]/sv[ok]
 w=V@(V.T@(base1-base0));w/=np.linalg.norm(w)
 return ((X-mu)/sd@w-base0@w)/((base1-base0)@w)

# Gram matrix PCA uses training wells only. k=0 is the 66-ratio sensitivity check.
def calc(X,sel,pos,k):
 if k:
  z=(X-X[sel].mean(0))/X[sel].std(0)
  ev,u=np.linalg.eigh(z[sel]@z[sel].T)
  assert ev[-k]>0
  W=(z@z[sel].T)@u[:,-k:]/np.sqrt(ev[-k:])
  return fit(W,sel,pos)
 return fit(X,sel,pos)
def cv(X=shape,keep=row<6,folds=row,k=20):
 pred=np.full((len(g),2),np.nan)
 for block in np.unique(folds[keep]):
  test=(folds==block)&keep
  for v in (1,2):
   tr=(folds!=block)&keep&((g==0)|(g==v))
   pred[test,v-1]=calc(X,tr,g==v,k)[test]
 return pred

def single(X,sel,pos):
 a=X[sel]; y=pos[sel]
 # Single emission channel, selected using training rows only by highest absolute rank separation
 rr=stats.rankdata(a,axis=0)
 val=(rr[y].sum(0)-y.sum()*(y.sum()+1)/2)/(y.sum()*(~y).sum())
 j=np.argmax(abs(val-.5))
 lo=a[~y,j].mean(); hi=a[y,j].mean()
 return (X[:,j]-lo)/(hi-lo), j
keep=row<6
P=cv()
def pair(i,j,v,mask=keep):
 ix=mask&np.isin(g,[i,j])
 return auc(g[ix]==j,v[ix])
def simple():
 A=S.mean(2)
 for j in [1,2]:
  signal=np.zeros(len(g)); peaks=[]
  for r in range(6):
   tr=keep&(row!=r)&np.isin(g,[0,j])
   s,h=single(A,tr,g==j)
   signal[row==r]=s[row==r];peaks.append(em[h])
  print('best channel',j,pair(0,j,signal),peaks)
simple()
# column relabeling as a layout sensitivity check
sel=keep&np.isin(g,[0,2]); choices=np.unique(col[sel])
test=[]
for block in combinations(choices,4):
 y=np.isin(col,block)
 v=np.zeros(len(g))
 for r in range(6):
  tr=sel&(row!=r)
  v[row==r]=calc(shape,tr,y,20)[row==r]
 test.append(auc(y[sel],v[sel]))
print('assignments',len(test),test[-1],sum(np.array(test)>=test[-1]-1e-10),np.sort(test)[-10:])
# 2 h spectral check, exp 2
data=[np.loadtxt(next((rev_paths.EXP2/'2h').glob('*__'+str(w)+'.txt'))) for w in [570,640,670,750,780]]
A=np.stack([m0[:,1:].T for m0 in data],axis=2)
A=(A/A.sum(1,keepdims=True)).mean(2)
channel=data[0][:,0]; cols=np.arange(96)%12+1
ix=(cols>=2)&(cols<=9)
y=cols[ix]%2==1
V=A[ix]; B=np.sign(V[y].mean(0)-V[~y].mean(0))*V
aucs=np.array([auc(y,k) for k in B.T])
print('single checks',sum(aucs>.85),channel[aucs==1])
print('Well results')
for i in range(6): print(G[i], P[keep&(g==i)].mean(0),P[keep&(g==i)].min(0),P[keep&(g==i)].max(0))
for i,j in [(0,1),(0,2),(1,3)]:
 print('within rows',i,j,[[pair(i,j,v,row==r) for r in range(6)] for v in P.T])

# Check the well map and repeat the two contrasts under alternative settings.
assert len(set((r['plate'],r['well']) for r in records))==184
assert np.array_equal(np.bincount(g[keep]),np.full(6,24))
for name,pred,sel in [('Row',P,keep),('Column',cv(folds=(col-1)%4),keep),('All rows',cv(keep=row<8),row<8),('10 PCs',cv(k=10),keep),('Peak ratios',cv(X=rat,k=0),keep)]:
 print(name,'AUC for blast, MG132 in sham, MG132 in blast. Columns are blast score, MG132 score.')
 print(np.round([[pair(i,j,v,sel) for v in pred.T] for i,j in [(0,1),(0,2),(1,3)]],5))
# No blast data enter the fit of the MG132 reference. Test all blast rows with a single frozen model.
frozen=calc(shape,keep&np.isin(g,[0,2]),g==2,20)
print('frozen MG132 test in blast, matched / all',pair(1,3,frozen),pair(1,3,frozen,row<8))
assert abs(pair(0,1,P[:,0])-564/576)<1e-8 and abs(pair(0,2,P[:,1])-421/576)<1e-8
assert sum(aucs==1)==16 and sum(aucs>.85)==55
with (out/'R2.1_well_scores.csv').open('w',encoding='utf-8-sig',newline='') as F:
 writer=csv.writer(F)
 writer.writerow(['plate','well','condition','held_out_row','blast_score','MG132_score'])
 for i in np.flatnonzero(keep):
  writer.writerow([records[i]['plate'],records[i]['well'],G[g[i]],records[i]['well'][0],*P[i]])

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':'#192E40','axes.edgecolor':'#97A9B6','xtick.color':'#34495A','ytick.color':'#34495A','xtick.major.size':3,'ytick.major.size':3})
fig=plt.figure(figsize=(10.2,8.2))
ink='#153245'; dim='#445F73'
colors=['#335E91','#B45417','#007B69']
syms=['o','^','D']
names=['Vehicle','MG132','Resveratrol']
fig.text(.065,.95,'Two reference scores from each 3 h SWCNT spectrum',color=ink,fontsize=16,weight='bold')
fig.text(.065,.918,'Experiment 3    /    24 wells per condition across rows A–F    /    Each row scored by models fitted on the other five rows',fontsize=9.4,color=dim)
fig.legend(handles=[Line2D([],[],marker=m,ms=7,linestyle='',color=c,label=l) for m,c,l in zip(syms,colors,names)],loc='upper left',bbox_to_anchor=(.055,.905),ncol=3,frameon=False,handlelength=1,handletextpad=.45,columnspacing=1.6)
def panel(x,y,name,title):
 fig.text(x,y,name,fontsize=13.5,weight='bold',color=ink)
 fig.text(x+.033,y,title,fontsize=11.2,weight='bold',color=ink)
def style(ax):
 ax.set_axisbelow(True)
 ax.grid(color='#E2E9ED',lw=.6)
 ax.set_xlabel('Blast reference score',labelpad=5)
 ax.set_ylabel('MG132 reference score',labelpad=6)
mu=np.array([P[keep&(g==j)].mean(0) for j in range(6)])
for i in [0,1]:
 left=.091+.49*i
 panel(left-.047,.824,'AB'[i],['Sham plate','Blast plate'][i])
 ax=fig.add_axes([left,.548,.374,.247])
 style(ax)
 ax.set_xlim(-2,2.85);ax.set_ylim(-1.16,2.38)
 ax.set_xticks([-2,-1,0,1,2]);ax.set_yticks([-1,0,1,2])
 for q in range(3):
  j=i+2*q
  ax.scatter(*P[keep&(g==j)].T,facecolors=colors[q],marker=syms[q],alpha=.62,edgecolors='white',linewidths=.45,s=29)
  ax.scatter(*mu[j],marker=syms[q],c=colors[q],s=117,edgecolors='white',linewidths=1.2,zorder=4)
panel(.044,.442,'C','Mean scores by condition')
ax=fig.add_axes([.091,.131,.374,.278])
style(ax)
ax.set_xlim(-.39,1.26);ax.set_ylim(-.405,1.04)
ax.set_xticks([-.25,0,.25,.5,.75,1,1.25])
ax.set_yticks([-.25,0,.25,.5,.75,1])
for i in [0,1]:
 for q in [1,2]:
  j=2*q+i
  ax.plot(*mu[[i,j]].T, color=colors[q],lw=1.3,alpha=.72,zorder=2)
 for q in [0,1,2]:
  j=2*q+i
  ax.scatter(*mu[j],marker=syms[q],c=colors[q],s=92,edgecolors='white',linewidths=1.1,zorder=4)
  dx,dy=[(-11,-1),(10,4),(10,2),(11,-1),(10,0),(9,-8)][j]
  ax.annotate(names[q],mu[j],xytext=(dx,dy),textcoords='offset points',ha='left' if dx>0 else 'right',va='center',color=colors[q],fontsize=8.5)
for x,name in [(-.015,'Sham'),(.87,'Blast')]:
 ax.text(x,.929,name,ha='center',weight='bold',color=ink,fontsize=9.5)
panel(.534,.442,'D','Discrimination on held-out rows')
ax=fig.add_axes([.534,.115,.43,.305])
ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1)
for x,title in [(.576,'Blast\nscore'),(.855,'MG132\nscore')]:
 ax.text(x,.91,title,ha='center',va='center',weight='bold',color=ink)
ax.text(0,.91,'Comparison',ha='left',va='center',weight='bold',color=dim)
for r,(lab,(i,j)) in enumerate(zip(['Blast vs sham\n(vehicle)','MG132 vs vehicle\n(sham)','MG132 vs vehicle\n(blast)'],[(0,1),(0,2),(1,3)])):
 y=.70-.229*r
 ax.text(0,y,lab,ha='left',va='center',color=ink,linespacing=1.36)
 for h,x in enumerate([.576,.855]):
  a0=pair(i,j,P[:,h])
  color=('#1D6676' if a0>.85 else '#C1E4E2' if a0>=.7 else '#E9F1F4')
  ax.add_patch(Rectangle((x-.133,y-.107),.266,.214,facecolor=color,edgecolor='none'))
  ax.text(x,y,f'{a0:.3f}',fontsize=12,weight='bold',color='white' if a0>.85 else ink,ha='center',va='center')
ax.text(0,.022,'AUC is reported in the fitted direction. Chance = 0.5.',color=dim,fontsize=8.5)
fig.text(.065,.047,'Large symbols show means. The models used vehicle and sham MG132 controls. Resveratrol wells were excluded from fitting.',fontsize=8.6,color=ink)
fig.text(.065,.025,'MG132 versus vehicle shifted the mean MG132 score by +0.53 in sham and −0.13 after blast. Plate and column effects may contribute.',fontsize=8.6,color=dim)
fig.savefig(out/'R2.1_reference_scores.pdf')
plt.close(fig)
