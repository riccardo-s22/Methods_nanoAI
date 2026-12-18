"""Reproduce Fig. S5G–H, donor-disjoint outer test set of the FT model.

Usage: python R2.26_figure.py [Geneformer_TBI directory]
Requires Python 3, PyArrow, NumPy, Matplotlib. The saved UMAP used all nuclei.
PCA is fitted de novo on outer test embeddings only, with no label inputs.
"""
from pathlib import Path
import csv, sys
from collections import Counter
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
root=Path(sys.argv[1]) if len(sys.argv)>1 else rev_paths.GF_WORK
out=rev_paths.OUT
ft=root/'results'/'finetune_tbi_excitatory'
umap=root/'results'/'umap'
def read_split(name):
    file=ft/f'excit_tbi_clf_labeled_{name}.dataset'/'data-00000-of-00001.arrow'
    with pa.memory_map(str(file),'r') as source:
        t=pa.ipc.open_stream(source).read_all()
        cells=Counter((str(d),str(s),str(r),'control' if int(y)==0 else 'TBI') for d,s,r,y in zip(
            *[t[k].to_pylist() for k in ('donor','sample','region','label')]))
    return cells
tr,te=read_split('train'),read_split('test')
train={x[0] for x in tr}
test={x[0] for x in te}
assert len(train)==12 and test=={'502','6','19'} and train.isdisjoint(test)
assert sum(tr.values())==4579 and sum(te.values())==1446
emb=pq.read_table(umap/'excit_ft_cellembs.parquet')
xy=pq.read_table(umap/'excit_ft_umap_coords.parquet')
assert len(emb)==len(xy)==6025
for k in ('donor','sample','region','condition'):
    assert emb[k].to_pylist()==xy[k].to_pylist()
labels=[tuple(map(str,x)) for x in zip(*[emb[k].to_pylist() for k in ('donor','sample','region','condition')])]
assert Counter(labels)==tr+te
idx=np.array([i for i,lbl in enumerate(labels) if lbl[0] in test])
assert Counter(labels[i] for i in idx)==te
donors=np.array([labels[i][0] for i in idx])
assert Counter(donors)=={'502':973,'6':275,'19':198}
X=np.column_stack([emb[str(i)].to_numpy()[idx] for i in range(768)]).astype(np.float64)
U=np.column_stack([xy[k].to_numpy()[idx] for k in ('UMAP1','UMAP2')])
assert X.shape==(1446,768) and np.isfinite(X).all() and np.isfinite(U).all()
# Center each embedding dimension without scaling. Scores use only test nuclei.
X-=X.mean(axis=0)
values,basis=np.linalg.eigh(X.T@X)
var=100*values[:-3:-1]/values.sum()
V=basis[:,-1:-3:-1].copy()
V*=np.sign(V[np.argmax(np.abs(V),axis=0),np.arange(2)])
P=X@V
np.testing.assert_allclose((P*P).sum(axis=0)/(X*X).sum()*100,var,atol=1e-8)
print('PCA explained variance (%)',var)
for d in ['502','6','19']:
    print('Donor',d,'PCA center',P[donors==d].mean(axis=0),'UMAP center',U[donors==d].mean(axis=0))
with (out/'R2.26_heldout_coordinates.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f)
    w.writerow(['embedding_row_0based','donor','condition','sample','UMAP1_joint','UMAP2_joint','PC1_test_only','PC2_test_only'])
    for j,i in enumerate(idx):
        w.writerow([i,donors[j],labels[i][-1],labels[i][1],*U[j],*P[j]])

plt.rcParams.update({'pdf.fonttype':42,'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                     'svg.fonttype':'none','font.size':9,'text.color':'#1f2935','axes.labelcolor':'#233142',
                     'xtick.color':'#425568','ytick.color':'#425568','axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(7.2,3.8))
choices=[('502','Control','#2171B5','o'),('6','TBI','#C55419','^'),('19','TBI','#883887','s')]
for k,(label,name,sub,M,xx,yy) in enumerate([
    ('G','Original UMAP','Fit on all 6,025 nuclei',U,'UMAP 1','UMAP 2'),
    ('H','Test-only PCA','Fit on 1,446 held-out nuclei',P,f'PC1 ({var[0]:.1f}%)',f'PC2 ({var[1]:.1f}%)')]):
    left=.5*k
    fig.text(left+.009,.957,label,weight='bold',size=14,va='center',color='#18212c')
    fig.text(left+.062,.958,name,weight='bold',size=10.6,va='center')
    fig.text(left+.062,.894,sub,size=8.8,color='#415469',va='center')
    ax=fig.add_axes([left+.086,.268,.395,.57])
    for d,_,c,marker in choices:
        sel=M[donors==d]
        ax.scatter(*sel.T,marker=marker,s=6.5 if marker!='^' else 10,alpha=.6,linewidths=0,c=c)
    ax.margins(.052)
    ax.set_xlabel(xx,labelpad=2)
    ax.set_ylabel(yy,labelpad=2)
    ax.spines[['left','bottom']].set_color('#6A7984')
    ax.tick_params(labelsize=8,width=.65,length=2.8,pad=2)
    ax.locator_params(nbins=5)
handles=[Line2D([],[],color=c,marker=m,linestyle='None',markersize=5.8,
          label=f'{t} {d} (n = {(donors==d).sum()})') for d,t,c,m in choices]
fig.legend(handles=handles,ncol=3,loc='lower center',bbox_to_anchor=(.50,.007),frameon=False,
           handlelength=1,handletextpad=.32,columnspacing=1.6,fontsize=8.6)
fig.text(.50,.124,'Held-out donors only in both panels',ha='center',va='center',fontsize=8.9,weight='bold')
for ext in ['pdf','png','svg']:
    fig.savefig(out/f'R2.26_heldout.{ext}',dpi=600)
plt.close(fig)
