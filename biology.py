import pandas as p,numpy as np
from pathlib import Path
import statsmodels.formula.api as smf
from scipy.stats import spearmanr,t
P=Path('live_final'); s=p.read_csv('reconstruction/GSE202229_frozen_signature.csv',index_col=0)
def score(v):
 v=v.loc[v.std(axis=1)>0];g=v.index.intersection(s.index); z=v.loc[g].sub(v.loc[g].mean(axis=1),axis=0).div(v.loc[g].std(axis=1),axis=0);return z.T@np.sign(s.loc[g,'logFC'])/len(g),len(g)
x=p.read_csv(P/'myc.gz').dropna(subset=['gene_name']).groupby('gene_name').sum(numeric_only=True);v=np.log2(1+1e6*x/x.sum());v=v.loc[:,~v.columns.str.contains('_d10_')];sc,n=score(v);a=sc.rename('score').to_frame();a[['condition','day','rep']]=a.index.str.extract(r'doxee17_(\w+)_d(\d+)_rep(\d+)',expand=True).set_axis(a.index);a['induced']=a.condition.eq('dox').astype(int);a.to_csv(P/'myc_sample_scores.csv');f=smf.ols('score ~ C(day) + induced',a).fit(cov_type='HC3',use_t=True);c=f.conf_int().loc['induced'];b=v.loc[:,a.induced.eq(1)].to_numpy().reshape(len(v),5,2).mean(2)-v.loc[:,a.induced.eq(0)].to_numpy().reshape(len(v),5,2).mean(2);idx=v.index.intersection(s.index);r=spearmanr(b[v.index.get_indexer(idx)].mean(1),s.loc[idx,'logFC']).statistic;p.DataFrame([dict(samples=len(a),coverage=n,effect=f.params.induced,lcl=c.iloc[0],ucl=c.iloc[1],p=f.pvalues.induced,rho=r)]).to_csv(P/'myc_results.csv',index=False)
vectors={};rows=[]
for f in sorted(P.glob('*AML*-D0.anno.txt.gz')):
 donor=f.name.split('_',1)[1].split('-D0')[0]; fs=list(P.glob('*_'+donor+'-D0.dem.txt.gz'));assert len(fs)==1;m=p.read_csv(f,sep='\t',index_col='Cell'); sel=m[m.PredictionRefined.eq('malignant')];x=p.read_csv(fs[0],sep='\t',index_col=0,usecols=lambda col:col=='Gene' or col in sel.index);assert set(x.columns)==set(sel.index);x=x.groupby(level=0).sum();
 for k,ix in sel.groupby('CellType').groups.items():
  if len(ix)<20:continue
  k0=f'{donor}:{k}';v=x[list(ix)].sum(axis=1);vectors[k0]=np.log2(1+1e6*v/v.sum());rows.append([k0,donor,k,len(ix)])
v=p.DataFrame(vectors).fillna(0);sc,n=score(v);m=p.DataFrame(rows,columns=['key','donor','state','cells']).set_index('key');m['score']=sc;m.to_csv(P/'aml_donor_state.csv');w=m.pivot(index='donor',columns='state',values='score');out=[]
for k in ['HSC-like','Prog-like','GMP-like','ProMono-like','cDC-like']:
 if k not in w:continue
 z=(w[k]-w['Mono-like']).dropna();n0=len(z)
 if n0>1:
  lo,hi=t.interval(.95,n0-1,loc=z.mean(),scale=z.sem());out.append([k,n0,z.mean(),lo,hi,t.sf(abs(z.mean()/z.sem()),n0-1)*2])
p.DataFrame(out,columns=['state_vs_Mono_like','paired_donors','mean_diff','lcl','ucl','p_unadjusted']).to_csv(P/'aml_paired.csv',index=False);print(n,len(w));p.DataFrame([dict(coverage=n,eligible_donors=len(w))]).to_csv(P/'aml_summary.csv',index=False)
