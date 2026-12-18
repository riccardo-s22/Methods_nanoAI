"""Verify excitatory-neuron predictions and regenerate proposed Figure S5C–E.

Run with Python, Matplotlib, NumPy and SciPy. Optional argument 1 is the
directory containing heldout_pred_dict.pkl. MT values are recorded summaries.
"""
import csv
import pickle
import sys
from pathlib import Path
import numpy as np
from scipy.special import softmax
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out = rev_paths.OUT
source = Path(sys.argv[1]) if len(sys.argv)>1 else rev_paths.GF_WORK/'results/finetune_tbi_excitatory/heldout_eval'
class DataOnly(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError('Expected plain prediction lists')

with (source/'heldout_pred_dict.pkl').open('rb') as f:
    data=DataOnly(f).load()
y=np.asarray(data['label_ids'])
pred=np.asarray(data['pred_ids'])
donor=np.asarray(data['prediction_metadata']['donor'], dtype=str)
logits=np.asarray(data['predictions'])
assert len(y)==len(pred)==len(donor)==1446
assert set(donor)=={'502','6','19'} and np.array_equal(y,(donor!='502').astype(int))
assert np.array_equal(pred,logits.argmax(axis=1))
cm=np.zeros((2,2),dtype=int)
np.add.at(cm,(y,pred),1)
assert cm.tolist()==[[973,0],[80,393]]
rows=[]
for d in ['502','6','19']:
    sub=donor==d
    correct=int((pred[sub]==y[sub]).sum())
    rows.append([d,'control' if d=='502' else 'TBI',int(sub.sum()),correct,
                 int(sub.sum())-correct,correct/sub.sum()])
with (out/'R2.16_FT_by_donor.csv').open('w',newline='',encoding='utf-8-sig') as f:
    writer=csv.writer(f)
    writer.writerow(['donor','condition','nuclei','correct','incorrect','fraction_correct'])
    writer.writerows(rows)
ft=cm/cm.sum(axis=1,keepdims=True)
acc=cm.trace()/cm.sum()
ba=np.diag(ft).mean()
macro=np.mean(2*cm.diagonal()/(cm.sum(axis=0)+cm.sum(axis=1)))
n1=int(y.sum())
ranks=rankdata(softmax(logits,axis=1)[:,1])
auc=(ranks[y==1].sum()-n1*(n1+1)/2)/(n1*(len(y)-n1))
print('FT accuracy, balanced accuracy, macro F1 and AUROC',acc,ba,macro,auc)
assert [round(x,3) for x in (acc,ba,macro,auc)]==[.945,.915,.934,.978]

# These are the surviving MT condition summaries in make_suppfig5_model_metrics.py.
# Sample counts and exact balanced accuracy cannot be recovered from rounded recalls.
mt_control,mt_tbi,mt_macro=.970,.621,.732
mt=np.array([[mt_control,1-mt_control],[1-mt_tbi,mt_tbi]])
mt_ba=(mt_control+mt_tbi)/2
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'font.family':'sans-serif',
                     'font.sans-serif':['Arial','DejaVu Sans'],'svg.fonttype':'none'})
fig=plt.figure(figsize=(9.5,2.52))
blue,orange,ink='#2B79D5','#ED7135','#24272C'
for k,(lab,title,values,col) in enumerate([('C','Excitatory neurons (FT)',ft,blue),
                                            ('D','Multiple cell types (MT)',mt,orange)]):
    x0=.006+.314*k
    fig.text(x0,.893,lab,fontsize=17,weight='bold')
    fig.text(x0+.046,.905,title,fontsize=10,weight='bold',color=ink)
    ax=fig.add_axes([x0+.092,.236,.195,.583])
    ax.set_xlim(0,2)
    ax.set_ylim(2,0)
    ax.axis('off')
    for i,name in enumerate(['Control','TBI']):
        ax.text(-.06,i+.5,name,ha='right',va='center',color=ink)
        ax.text(i+.5,2.15,name,ha='center',va='center',color=ink)
        for j in range(2):
            v=values[i,j]
            ax.add_patch(Rectangle((j+.025,i+.025),.95,.95,facecolor=col,alpha=v))
            ax.add_patch(Rectangle((j+.025,i+.025),.95,.95,facecolor='none',edgecolor='#D7DCE1',lw=.6))
            c='white' if v>.74 else ink
            if k==0:
                ax.text(j+.5,i+.35,str(cm[i,j]),ha='center',va='center',color=c,fontsize=12)
            ax.text(j+.5,i+(.69 if k==0 else .5),f'{v:.1%}',ha='center',va='center',color=c,fontsize=9 if k==0 else 11)
    ax.text(-.79,1,'Actual',rotation=90,ha='center',va='center',color=ink)
    ax.text(1,2.52,'Predicted',ha='center',va='center',color=ink)
fig.text(.642,.893,'E',fontsize=17,weight='bold')
fig.text(.685,.905,'TBI classification',fontsize=10,weight='bold',color=ink)
for x,title,col in [(.873,'FT',blue),(.954,'MT',orange)]:
    fig.text(x,.756,title,ha='center',weight='bold',color=col,fontsize=10)
for i,(lab,a,b) in enumerate([('TBI recall',f'{ft[1,1]:.1%}',f'{mt_tbi:.1%}'),
                               ('Control recall',f'{ft[0,0]:.1%}',f'{mt_control:.1%}'),
                               ('Balanced accuracy',f'{ba:.1%}',f'≈{mt_ba:.0%}'),
                               ('Macro F1',f'{macro:.3f}',f'{mt_macro:.3f}')]):
    yy=.609-i*.137
    for x,t,align in [(.655,lab,'left'),(.873,a,'center'),(.954,b,'center')]:
        fig.text(x,yy,t,ha=align,va='center',color=ink)
for i in range(5):
    y0=.68-i*.137
    fig.add_artist(plt.Line2D([.65,.995],[y0,y0],transform=fig.transFigure,
                            color=ink if i in (0,4) else '#CED4DA',lw=.7))
for ext in ['pdf','svg']:
    fig.savefig(out/f'R2.16_S5C-E.{ext}')
plt.close(fig)
