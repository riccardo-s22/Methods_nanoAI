"""Reproduce the held-out FT donor breakdown in Figure S5F.

Dependencies: pyarrow, matplotlib, PyMuPDF. Optional argument: Geneformer_TBI
root. The combined C-F panel reuses R2.16_S5C-E.pdf without rasterizing it.
"""
import csv
from collections import Counter
import math
from pathlib import Path
import pickle
import re
import sys

import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pyarrow as pa

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out = rev_paths.OUT
root = Path(sys.argv[1]) if len(sys.argv)>1 else rev_paths.GF_WORK
ft = root / "results/finetune_tbi_excitatory"

class DataOnly(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError('Only plain data are supported')

def read_saved(path):
    with path.open('rb') as f:
        return DataOnly(f).load()

def split(name):
    filename = ft / f"excit_tbi_clf_labeled_{name}.dataset/data-00000-of-00001.arrow"
    cols = ['sample', 'donor', 'label', 'region', 'sex', 'age', 'cell_type']
    with pa.ipc.open_stream(str(filename)) as stream:
        return stream.read_all().select(cols).to_pydict()

labels = read_saved(ft / 'excit_tbi_clf_id_class_dict.pkl')
assert labels == {0:'control', 1:'TBI'}
preds = read_saved(ft / 'heldout_eval/heldout_pred_dict.pkl')
train,test = split("train"), split("test")
donors = ['502', '6', '19']
assert set(test['donor']) == set(donors)
assert not set(train['donor']).intersection(test['donor'])
assert len(train['label']) == 4579 and len(set(train['donor'])) == 12
assert len(test['label']) == 1446
assert len(set(train['sample']+test['sample'])) == 17
with (root/'metadata/gse209552_sample_metadata_curated.tsv').open(encoding='utf-8-sig') as f:
    geo = {r['sample']:r for r in csv.DictReader(f, delimiter='\t')}
for data in [train,test]:
    assert set(data['cell_type']) == {'excitatory_neuron'}
    for gsm,donor,condition in zip(data['sample'],data['donor'],data['label']):
        row = geo[gsm]
        assert row['donor'] == donor and row['condition'] == labels[condition]
        assert row['assay'] == 'snRNAseq_10x'
assert set(preds['prediction_metadata']) == {'label','donor','age','sex','region'}
for key,values in preds['prediction_metadata'].items():
    assert test[key] == values
assert test['label'] == preds['label_ids']
assert len(preds['pred_ids']) == len(preds['predictions']) == 1446
for logits,yhat in zip(preds['predictions'],preds['pred_ids']):
    assert len(logits)==2 and all(map(math.isfinite,logits))
    assert yhat == logits.index(max(logits))

rows = []
all_counts = Counter()
for donor in donors:
    idx = [i for i,d in enumerate(test['donor']) if donor==d]
    conditions = {test['label'][i] for i in idx}
    samples = {test['sample'][i] for i in idx}
    assert len(conditions)==len(samples)==1
    y = conditions.pop()
    counts = Counter(preds['pred_ids'][i] for i in idx)
    for k in [0,1]:
        all_counts[y,k] += counts[k]
    correct = counts[y]
    rows.append(dict(donor=donor, sample=samples.pop(), condition=labels[y],
                     nuclei=len(idx),predicted_control=counts[0], predicted_TBI=counts[1],
                     correct=correct,incorrect=len(idx)-correct,percent_correct=100*correct/len(idx)))

log = (root/'logs/finetune_eval_57711262.out').read_text(encoding="utf-8")
for y in [0,1]:
    logged = re.search(rf'^{labels[y]}\s+(\d+)\s+(\d+)\s*$',log,re.M)
    assert tuple(map(int,logged.groups())) == (all_counts[y,0],all_counts[y,1])
hits = sum(r['correct'] for r in rows)
n = sum(r['nuclei'] for r in rows)
assert math.isclose(hits/n,float(re.search(r'Accuracy:\s*([\d.]+)',log)[1]))
assert hits==1366 and n==1446
assert [(r['predicted_control'], r['predicted_TBI']) for r in rows] == [(973,0),(80,195),(0,198)]
with (out/'R2.27_FT_predictions_by_donor.csv').open('w',newline='',encoding='utf-8') as file:
    writer=csv.DictWriter(file,fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'font.family':'sans-serif',
                     'font.sans-serif':['Arial','DejaVu Sans'],'svg.fonttype':'none'})
ink='#24272C'
fig = plt.figure(figsize=(9.5,1.65))
ax=fig.add_axes([0,0,1,1], xlim=(0,1), ylim=(0,1))
ax.axis('off')
def text(x,y,s,ha='center',weight='normal',size=10,**kw):
    ax.text(x,y,s,ha=ha,va='center',weight=weight,fontsize=size,color=ink,**kw)
text(.006,.89,'F',ha='left',size=17,weight='bold')
text(.052,.89,'Excitatory neuron classification by held-out donor (FT)',ha='left',size=11,weight='bold')
xs=[.106,.227,.350,.519,.714,.897]
for x,heading in zip(xs,['Donor','Condition','Nuclei','Predicted control','Predicted TBI','Correct (%)']):
    text(x,.707,heading,weight='bold',size=10)
for k in range(4):
    ax.plot([.052,.974],[.621-.183*k]*2,color=ink if k in [0,3] else '#D4D9DD',lw=.8)
for i,r in enumerate(rows):
    y=.621-.183*(i+.5)
    color,marker=[('#2171B5','o'),('#C55419','^'),('#883887','s')][i]
    ax.plot([.077],[y],marker=marker,color=color,markersize=7,markeredgewidth=0)
    text(.119,y,r['donor'])
    for x,value in zip(xs[1:],[r['condition'].capitalize() if i==0 else r['condition'],r['nuclei'],
                r['predicted_control'],r['predicted_TBI'],f"{r['percent_correct']:.1f}"]):
        text(x,y,str(value))
for ext in ('svg','pdf','png'):
    fig.savefig(out/f'R2.27_S5F.{ext}',dpi=450)
plt.close(fig)

source = out/'R2.16_S5C-E.pdf'
if source.exists():
    with fitz.open(source) as top, fitz.open(out/'R2.27_S5F.pdf') as bottom, fitz.open() as combined:
        t,b=top[0].rect,bottom[0].rect
        assert abs(t.width-b.width)<.1
        page=combined.new_page(width=t.width,height=t.height+b.height)
        page.show_pdf_page(t,top,0)
        page.show_pdf_page(fitz.Rect(0,t.height,t.width,t.height+b.height),bottom,0)
        combined.save(out/'R2.27_S5C-F.pdf',deflate=True,garbage=4)
        page.get_pixmap(dpi=450).save(out/'R2.27_S5C-F.png')
print("Correct",hits,"of",n,rows)
