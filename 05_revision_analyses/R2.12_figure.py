"""Audit the saved Geneformer and conventional nominations. Run with SciPy and Matplotlib."""
from pathlib import Path
import ast, csv
from scipy.stats import spearmanr
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out=rev_paths.OUT
gf=rev_paths.GF_DRUG
def rows(f):
    with f.open(encoding="utf-8-sig",newline="") as file:
        return list(csv.DictReader(file,delimiter="\t"))
def save(name,headers,values):
    with (out/name).open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(headers)
        writer.writerows(values)
code=ast.parse((rev_paths.HERE/"r2_12_compare.py").read_text(encoding="utf-8-sig"))
excluded=ast.literal_eval(next(t.value for t in code.body if isinstance(t,ast.Assign) and getattr(t.targets[0],"id","")=="ARTIFACTS"))
def keep(tab):
    return {r['drug']:r for r in tab if r['drug'] not in excluded}
ft,mt=[keep(rows(gf/k/'drug_candidates_ranked_union.tsv')) for k in ('FT','MT')]
cons=keep(rows(gf/'crossmodel_consensus.tsv'))
core=keep(rows(gf/'FT/drug_candidates_ranked_core.tsv'))
assert set(ft)&set(mt)==set(cons) and len(cons)==6
assert all('down/inhibit' in r['directions_FT'] and 'down/inhibit' in r['directions_MT'] for r in cons.values())
assert set(cons)&set(core)=={'resveratrol','diclofenac'}
ordered=sorted(cons,key=lambda d:(d in core,cons[d]['both_axes_either']=='True',float(cons[d]['combined_signal'])),reverse=True)
assert list(cons)==ordered and ordered[0]=='resveratrol'
print('Parsed entries after exclusions',len(ft),len(mt),'consensus',ordered)
donors=rows(out/'pseudobulk_donors.tsv')
assert len(donors)==15 and sum(int(d['n_nuclei']) for d in donors)==6025
assert sum(int(d['n_nuclei'])>=20 for d in donors)==13
comps=[]
for tag in ['all15donors','min20nuclei']:
    de=rows(out/('pseudobulk_DE_'+tag+'.tsv'))
    comp=keep(rows(out/('conventional_drug_candidates_'+tag+'.tsv')))
    comps.append(comp)
    assert all(v['artifact']=='False' for v in comp.values())
    assert len(set(comp)&set(cons))==4 and list(comp).index('resveratrol')==3
    keys=sorted(set(ft)&set(comp))
    print(tag,len(de),'nominal and adjusted',sum(float(r['p'])<.05 for r in de),sum(float(r['fdr'])<.05 for r in de),'entries',len(comp))
    print('Shared score comparison with FT',len(keys),spearmanr(*[[float(q[x]['sum_signal']) for x in keys] for q in (comp,ft)]))
    print('Top four',list(comp)[:4])
assert all('mg132' not in q and 'mg-132' not in q for q in [ft,mt,cons,*comps])
def rank(q,d):
    return list(q).index(d)+1 if d in q else ''
ranks=[[d,rank(cons,d),cons[d]['in_FT_core'],cons[d]['best_adjp_FT'],cons[d]['best_adjp_MT'],*[rank(q,d) for q in comps]] for d in cons]
save("R2.12_consensus.csv",["Compound","Consensus rank","FT bidirectional core","FT best adjusted p","MT best adjusted p","DE 15 donors rank","DE 13 donors rank"],ranks)
geneset=[r for r in rows(gf/'FT/all_sig_drug_terms.tsv') if r['drug']=='resveratrol' and r['direction']=='down/inhibit']
assert len(geneset)==1 and 'GSE62194' in geneset[0]['Term']
assert abs(float(geneset[0]['Adjusted P-value'])-float(core['resveratrol']['best_adjp']))<1e-14
genes=sorted(set(geneset[0]['Genes'].split(';')))
table={r['gene_symbol']:r for r in rows(out/'pseudobulk_DE_all15donors.tsv')}
assert len(genes)==38 and len(table)==7374
def classify(r):
    if float(r['p'])>=.05:return 'Outside nominal cutoff'
    return ('Higher' if float(r['log2FC_TBI_vs_ctrl'])>0 else 'Lower')+' in TBI'
evidence=[[g,table[g]['log2FC_TBI_vs_ctrl'],table[g]['p'],table[g]['fdr'],classify(table[g]),geneset[0]['Term']] for g in genes]
save('R2.12_resveratrol_genes.csv',['Gene','log2FC TBI vs control','Moderated p','BH adjusted p','DE group','GEO signature'],evidence)
categories=['Higher in TBI','Lower in TBI','Outside nominal cutoff']
counts=[sum(r[4]==label for r in evidence) for label in categories]
print('Gene categories',dict(zip(categories,counts)))
assert counts==[15,1,22]
sweep=rows(out/'r2_12_threshold_sweep.tsv')
assert len(sweep)==10 and sum(r['resveratrol']=='True' for r in sweep)==9
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(9.4,6.35))
ax=fig.add_axes([0,0,1,1])
ax.set_xlim(0,100);ax.set_ylim(0,100);ax.axis('off')
navy,teal,muted='#19364A','#006D63','#435C6D'
def write(x,y,t,size=9,color=navy,bold=False,align='left'):
    ax.text(x,y,t,fontsize=size,color=color,fontweight='bold' if bold else 'normal',ha=align,va='center')
write(4,94,"Compound prioritization in the TBI proof of concept",15,navy,True)
write(4,88.6,"Both Geneformer models supported six compounds after exclusions. Each conventional analysis recovered four.",9.2,muted)
write(4,81.4,"A    Compound ranks by screen",11,navy,True)
heads=[(4,'Compound'),(41,'Geneformer\nconsensus'),(62,'Differential expression\n15 donors'),(85,'Differential expression\n13 donors')]
for x,t in heads:write(x,74.9,t,8.6,muted,True,'left' if x==4 else 'center')
for j,(d,i,flag,_,__,c1,c2) in enumerate(ranks):
    y=68.2-5.22*j
    ax.add_patch(Rectangle((3,y-2.52),94,5.04,color='#DEF2EE' if j==0 else '#F0F5F7' if j%2==0 else '#FFFFFF',lw=0))
    write(4,y,d.capitalize()+(' *' if flag=='True' else ''),9.2,teal if j==0 else navy,j==0)
    for x,num in [(41,i),(62,c1),(85,c2)]:
        write(x,y,str(num) if num else '—',9.4,teal if j==0 else navy if num else muted,j==0,'center')
write(4,36.1,"* Supported by the excitatory-neuron model’s bidirectional target set. A dash indicates absence from the retained list.",8.2,muted)
write(4,32.1,"Ranks refer to separate lists of 6, 17 and 22 entries. Both conventional screens used a nominal gene cutoff of p < 0.05.",8.2,muted)
write(4,25.9,"B    Resveratrol and the 38 genes shared by its GEO signature and the bidirectional target set",10.35,navy,True)
x=4
for n,col,label in [(15,'#2B6694','15 higher in TBI'),(1,'#C77A2B',''),(22,teal,'22 outside the nominal cutoff')]:
    width=92*n/38
    ax.add_patch(Rectangle((x,16.3),width,5.8,facecolor=col,edgecolor='white',linewidth=.75))
    if label:write(x+width/2,19.2,label,8.6,'white',True,'center')
    else:write(x+width/2,19.2,"1",8.6,'white',True,'center')
    x+=width
write(4,12.2,"One gene was lower in TBI (orange). Differential expression was assessed in excitatory neurons from all 15 donors.",8.4,muted)
write(4,7.9,"The overlap uses the resveratrol downregulation signature from mouse dataset GSE62194. These genes are candidates",8.4,muted)
write(4,4.4,"for follow-up. Neither their role in organoids nor the accuracy of the compound rankings was established by this analysis.",8.4,muted)
fig.savefig(out/'R2.12_compound_comparison.pdf')
plt.close(fig)
