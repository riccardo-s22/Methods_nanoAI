"""Audit donor effects on archived excitatory-neuron Geneformer embeddings.
Run with NumPy, pandas, pyarrow and Matplotlib. Pass an alternate archive directory as argument 1.
"""
from pathlib import Path
import sys,pickletools
import pandas as pd
import numpy as np
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import rev_paths
out=rev_paths.OUT
root=Path(sys.argv[1]) if len(sys.argv)>1 else rev_paths.GF_WORK
data=pd.read_parquet(root/"results/umap/excit_ft_cellembs.parquet")
data.columns=data.columns.map(str)
data['donor']=data.donor.astype(str)
meta=pd.read_csv(root/"metadata/gse209552_sample_metadata_curated.tsv",sep="\t",dtype=str)
meta=meta.loc[meta.assay=="snRNAseq_10x"].set_index('sample')
assert len(meta)==data['sample'].nunique()==17 and len(data)==6025
for col in ['condition','donor','region']:
    assert (data[col].astype(str).to_numpy()==meta.loc[data['sample'],col].astype(str).to_numpy()).all()
for col in ['condition','sex','age','time_post_injury']:
    assert meta.groupby("donor")[col].nunique(dropna=False).max()==1
cols=[str(i) for i in range(768)]
emb=data[cols].to_numpy(float)
assert np.isfinite(emb).all()
don=data[cols].astype('float64').groupby(data.donor).mean()
md=meta.drop_duplicates('donor').set_index('donor').loc[don.index].copy()
md['nuclei']=data.groupby("donor").size()
md['libraries']=data.groupby("donor")["sample"].nunique()
age=md.age.to_numpy(float)
female=(md.sex=='F').to_numpy(bool)
tbi=(md.condition=='TBI').to_numpy(bool)
time=md.time_post_injury.to_numpy(float)
y=don.to_numpy(float)
assert len(y)==15 and sum(tbi)==12 and not female[~tbi].any()
assert set(age[~tbi])=={69,75,87} and np.isnan(time[~tbi]).all()
assert md.nuclei[tbi].sum()==2047 and md.nuclei[~tbi].sum()==3978
old=pd.read_csv(out/'donor_table.tsv',sep='\t',dtype={'donor':str}).set_index('donor').loc[don.index]
for k,col in [('age','age'),('sex','sex'),('nuclei','n'),('condition','condition'),('time_post_injury','tpi')]:
    if k in ['sex','condition']:assert all(md[k]==old[col])
    else:np.testing.assert_allclose(md[k].to_numpy(float),old[col],equal_nan=True)
def difference(y,tbi):
    return y[tbi].mean(0)-y[~tbi].mean(0)
def cosine(a,b):
    return (a@b)/(np.linalg.norm(a)*np.linalg.norm(b))
ct=(data.condition=='TBI').to_numpy(bool)
delta_cell=difference(emb,ct)
base=difference(y,tbi)
# Validate the actual stored group vectors without executing any serialized objects.
cache=root/"results/perturb_neurons_finetuned_control_to_tbi/state_embs/excitatory_finetuned_state_embs.pkl"
blocks=[]
for op,arg,pos in pickletools.genops(cache.read_bytes()):
    if isinstance(arg,str) and arg in ('control','TBI'):label=arg
    if op.name=='BINBYTES':
        assert b'FloatStorage' in arg and int.from_bytes(arg[-3080:-3072],"little")==768
        vec=np.frombuffer(arg[-3072:],dtype='<f4').astype(float)
        est=emb[data.condition.to_numpy()==label].mean(0)
        print('Archived centroid',label,'cosine',cosine(vec,est),'max error',abs(vec-est).max())
        blocks.append((label,vec))
assert len(blocks)==2
cache_delta=dict(blocks)['TBI']-dict(blocks)['control']
print('Cell-weighted vs cached direction',cosine(delta_cell,cache_delta))
def adjust(keep,sex=True):
    x=np.column_stack([np.ones(len(y)),tbi,(age-70)/10,female])[:,:4 if sex else 3][keep]
    assert np.linalg.matrix_rank(x)==x.shape[1]
    result=np.linalg.lstsq(x,y[keep],rcond=None)[0][1]
    # Check the regression by removing the covariates from the group indicator.
    cov=np.delete(x,1,axis=1)
    resid=x[:,1]-cov@np.linalg.lstsq(cov,x[:,1],rcond=None)[0]
    np.testing.assert_allclose(result,resid@y[keep]/(resid@resid),atol=1e-10)
    return result
all_d=np.ones(len(y),bool)
adj=adjust(all_d)
cases=[("Equal donor weights",all_d,base),("Age and sex",all_d,adj),
       ("Age and sex, at least 20 nuclei",md.nuclei.to_numpy()>=20,adjust(md.nuclei.to_numpy()>=20)),
       ("Men only, age adjusted",~female,adjust(~female,False))]
for age_cut in [62,69]:
    subset=~tbi|(age>=age_cut)
    cases.append((f"Age {age_cut} or older, unadjusted",subset,difference(y[subset],tbi[subset])))
def record(label,mask,v):
    return [label,sum(mask&tbi),sum(mask&~tbi),cosine(base,v),np.linalg.norm(v)/np.linalg.norm(base),cosine(cache_delta,v),np.linalg.norm(v)/np.linalg.norm(cache_delta)]
results=[record(*c) for c in cases]
for i in range(len(y)):
    mask=np.arange(len(y))!=i
    results.append(record('Age and sex, omitted donor '+don.index[i],mask,adjust(mask)))
tab=pd.DataFrame(results,columns=['Comparison','TBI donors','Control donors','Cosine vs equal donors','Norm ratio vs equal donors','Cosine vs stored contrast','Norm ratio vs stored contrast'])
print(tab.head(6).to_string(index=False))
print('Omissions ranges',tab.iloc[6:,3:5].agg(['min','max']))
tab.to_csv(out/'R2.13_embedding_sensitivity.csv',index=False)
for tag in ['acute_lt48h','chronic_ge48h','agematch_TBI_ge69','agematch_TBI_ge62','agematch_TBI_ge62_min20']:
    gene=pd.read_csv(out/f"r2_13_{tag}.tsv",sep="\t")
    assert len(gene)==7374
    print(tag,(gene.fdr<0.05).sum())
np.testing.assert_allclose(delta_cell,cache_delta,atol=2e-6,rtol=0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':9})
ink,teal,blue,muted='#16334A','#08776A','#23609D','#4C6276'
fig=plt.figure(figsize=(9.0,6.1))
def write(x,y,t,size=9,col=ink,bold=False,align='left'):
    fig.text(x,y,t,fontsize=size,color=col,fontweight='bold' if bold else 'normal',ha=align,va='center')
write(.04,.946,"Donor characteristics and the Geneformer TBI–control contrast",14,ink,True)
write(.04,.889,"A    Age and sex of the 15 donors",11,ink,True)
ax=fig.add_axes([.262,.637,.69,.195])
ax.axvspan(69,87,color='#E7EFF7',lw=0)
for k,(group,clr,yy) in enumerate([(~tbi,blue,2),(tbi&(time<48),teal,1),(tbi&(time>=48),teal,0)]):
    idx=np.flatnonzero(group)
    for j in idx:
        ax.scatter(age[j],yy,marker='^' if female[j] else 'o',s=57 if female[j] else 44,
                   c=clr,edgecolors='white',linewidth=.65,zorder=3)
ax.set_yticks([2,1,0],['Postmortem controls (3)','TBI, surgery <48 h (7)','TBI, surgery ≥48 h (5)'])
ax.set_xticks(np.arange(20,91,10))
ax.set(xlim=(18,92),ylim=(-.53,2.52))
ax.tick_params(axis='y',length=0,pad=10,labelcolor=ink)
ax.tick_params(axis='x',labelsize=8,colors=muted)
for side in ('left','right','top'):ax.spines[side].set_visible(False)
ax.spines['bottom'].set_color(muted)
ax.set_axisbelow(True)
ax.grid(axis='y',color='#d9e3ea',linewidth=.8)
ax.set_xlabel('Donor age (years)',labelpad=3,color=ink)
fig.legend(handles=[Line2D([],[],color=ink,marker=m,linestyle='none',markersize=5,label=t) for m,t in [('o','Male'),('^','Female')]],
           loc='center right',bbox_to_anchor=(.96,.89),ncol=2,frameon=False,handlelength=1)
write(.04,.531,"Each symbol is one donor. Shading marks the control age range (69–87 years). Only two TBI donors fall in this range.",8.6,muted)
write(.04,.465,"B    Sensitivity of the excitatory-neuron model to donor characteristics",11,ink,True)
for x,t in zip([.045,.56,.736,.905],['Donor-level analysis','TBI / control','Direction¹','Magnitude²']):
    write(x,.411,t,9,muted,True,'left' if x<.2 else 'center')
for j,(i,title) in enumerate([(0,'All donors, unadjusted'),(1,'All donors, adjusted for age and sex'),(3,'Men only, adjusted for age'),(2,'≥20 nuclei per donor, adjusted for age and sex'),(5,'Age ≥69 years, unadjusted')]):
    _,n,m,cs,ns,_,_=results[i]
    yy=.364-j*.0475
    fig.add_artist(plt.Rectangle((.04,yy-.021),.92,.043,facecolor='#DFF2EE' if j==1 else '#F2F6F8' if j%2==0 else 'white',lw=0,transform=fig.transFigure,zorder=-1))
    for x,t in zip([.045,.56,.736,.905],[title,f"{n} / {m}",f"{cs:.4f}",f"{ns:.3f}"]):
        write(x,yy,t,9,teal if j==1 else ink,j==1,'left' if x<.2 else 'center')
write(.04,.115,"¹ Cosine similarity to the unadjusted difference between donor means. A value of 1 indicates the same direction.",8.4,muted)
write(.04,.079,"² Length relative to the same reference. Each donor has equal weight. The model was held fixed throughout.",8.4,muted)
write(.04,.043,"Specimen collection differed by group. These comparisons cannot separate that effect from injury.",8.4,muted)
fig.savefig(out/'R2.13_cohort_and_contrast.pdf')
plt.close(fig)
