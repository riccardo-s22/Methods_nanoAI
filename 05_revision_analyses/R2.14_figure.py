"""Verify the saved leave-one-donor-out results and plot candidate membership and gene ranks."""
from pathlib import Path
import csv, ast
from statistics import median
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out = rev_paths.OUT
gf = rev_paths.GF_DRUG
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def lookup(path, key):
    rows = read(path)
    tab = {r[key]:r for r in rows}
    assert len(tab)==len(rows)
    return tab
tree = ast.parse((rev_paths.HERE/'r2_14_drugs_tbi.py').read_text(encoding='utf-8-sig'))
cfg = {v.targets[0].id:ast.literal_eval(v.value) for v in tree.body
       if isinstance(v,ast.Assign) and getattr(v.targets[0],'id','') in ('ARTIFACTS','CONS')}
def candidates(path):
    return set(lookup(gf/path,'drug'))-cfg['ARTIFACTS']
ft, mt = [candidates(x+'/drug_candidates_ranked_union.tsv') for x in ('FT','MT')]
cons = candidates('crossmodel_consensus.tsv')
assert ft & mt == cons == set(cfg['CONS']) and len(cons)==6 and len(ft)==34
don = lookup(out/'donor_table.tsv','donor')
drug = lookup(out/'r2_14_drug_lodo_TBIdonors.tsv','excluded_donor')
assert set(drug)=={d for d in don if don[d]['condition']=='TBI'} and len(drug)==12
summary = lookup(out/'r2_14_summary.tsv','arm')
gene = {}
for arm,s in summary.items():
    tab = lookup(out/f'r2_14_lodo_{arm}.tsv','excluded_donor')
    expected = set(drug) if arm.startswith('rescue') else set(don)-set(drug)
    assert set(tab)==expected
    assert all(int(r['n_cells_dropped'])==int(don[d]['n']) for d,r in tab.items())
    for metric,ref in [('spearman_vs_full','median_rho'),('top100_overlap','median_top100')]:
        assert abs(median(float(r[metric]) for r in tab.values())-float(s[ref]))<1e-10
    gene[arm]=tab
result=[]
for d in sorted(don,key=int):
    row=dict(donor=d,group=don[d]['condition'],nuclei=int(don[d]['n']))
    if d in drug:
        r=drug[d]
        assert row['nuclei']==int(r['n_cells']) and r['resveratrol']=='YES' and int(r['consensus'])==len(cons)
        n=int(r['n_drugs'])
        # A rounded Jaccard value and both set sizes determine one integer intersection here.
        options=[k for k in range(min(n,len(ft))+1) if round(k/(n+len(ft)-k),3)==float(r['jaccard'])]
        assert len(options)==1
        k=options[0]
        row.update(nominees_retained=int(r['consensus']),total=n,retained=k,lost=len(ft)-k,
                   added=n-k,jaccard=k/(n+len(ft)-k))
    for suffix in ['delete','overexpress']:
        g=gene[('rescue_' if d in drug else 'induction_')+suffix][d]
        row[suffix+'_gene_rho']=float(g['spearman_vs_full'])
        row[suffix+'_top100']=round(100*float(g['top100_overlap']))
    result.append(row)
with (out/'R2.14_donor_results.csv').open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fieldnames=list(result[0]))
    w.writeheader()
    w.writerows(result)
tbi=[r for r in result if r['group']=='TBI']
for field in ('retained','added','jaccard'):
    vals=[r[field] for r in tbi]
    print(field,min(vals),median(vals),max(vals))
navy,teal,gold,gray,line='#16344B','#007D76','#E9AB48','#465F71','#DCE6EA'
plt.rcParams.update({'font.size':9,'text.color':navy,'axes.labelcolor':navy,
                     'xtick.color':gray,'ytick.color':gray,'pdf.fonttype':42})
fig=plt.figure(figsize=(8,7.15))
def label(x,y,t,size=9,bold=False,c=navy,align='left'):
    fig.text(x,y,t,fontsize=size,weight='bold' if bold else 'normal',color=c,ha=align,va='center')
label(.055,.949,'Sensitivity to individual donor exclusions',16,True)
label(.055,.899,'A    Significant compounds after excluding each TBI donor',11,True)
label(.055,.857,'All six original nominees, including resveratrol, remained significant in each of the 12 analyses.',9.4)
ax=fig.add_axes([.115,.565,.824,.218])
x=range(len(tbi))
keep=[r['retained'] for r in tbi]
ax.bar(x,keep,width=.68,color=teal)
ax.bar(x,[r['added'] for r in tbi],bottom=keep,width=.68,color=gold)
ax.axhline(len(ft),color=navy,ls=(0,(3,3)),lw=1)
for i,r in enumerate(tbi):
    ax.text(i,19,str(r['retained']),ha='center',va='center',color='white',weight='bold')
    ax.text(i,max(r['total'],34)+3.3,str(r['total']),ha='center',va='center',fontsize=8)
ax.set(ylabel='Compounds',xlabel='Excluded TBI donor',ylim=(0,48),xlim=(-.6,len(tbi)-.4))
ax.set_xticks(list(x),[r['donor'] for r in tbi])
ax.tick_params(length=0,pad=4)
ax.spines[:].set_visible(False)
ax.set_axisbelow(True)
ax.grid(axis='y',color=line,lw=.6)
ax.legend(handles=[Patch(color=teal,label='Retained'),Patch(color=gold,label='Newly significant'),
                   plt.Line2D([0],[0],ls='--',lw=1,color=navy,label='Full cohort (34)')],
          loc='lower center',bbox_to_anchor=(.5,1.005),frameon=False,ncol=3,fontsize=8.5)
label(.055,.447,'B    Gene rankings after excluding each TBI or control donor',11,True)
label(.055,.406,'Each row summarizes the comparisons with the full cohort for one perturbation analysis.',9.2)
positions=[.06,.303,.554,.821]
def table_row(y,vals,bold=False):
    for x,t in zip(positions,vals):
        label(x,y,t,8.7,bold,navy if bold else gray,'left' if x==.06 else 'center')
table_row(.353,['Donor group','Perturbation','Gene rank ρ','Top 100 shared'],True)
for i,a in enumerate(['rescue_delete','rescue_overexpress','induction_delete','induction_overexpress']):
    t=list(gene[a].values())
    rho=[float(r['spearman_vs_full']) for r in t]
    pct=[round(float(r['top100_overlap'])*100) for r in t]
    y=.309-.042*i
    fig.add_artist(plt.Line2D([.055,.94],[y+.022]*2,transform=fig.transFigure,lw=.7,color=line))
    table_row(y,['TBI (12)' if i<2 else 'Control (3)','Deletion' if i%2==0 else 'Overexpression',
        f'{median(rho):.3f} ({min(rho):.3f}–{max(rho):.3f})',f'{median(pct):g} ({min(pct)}–{max(pct)})'])
label(.055,.132,'Values are medians (range) for Spearman ρ and the number of genes shared between the top 100 lists.',8.35,False,gray)
label(.055,.083,'The excitatory-neuron model and state centroids were held fixed. Panel A measures candidate retention.',8.4)
label(.055,.055,'The order of the compounds and the effects of control exclusions on drug selection were not assessed.',8.4)
fig.savefig(out/'R2.14_donor_sensitivity.pdf')
plt.close(fig)
