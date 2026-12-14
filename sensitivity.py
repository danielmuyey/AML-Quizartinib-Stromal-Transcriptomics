import pandas as p,numpy as np,statsmodels.formula.api as smf
from pathlib import Path
P=Path('phase5b');rng=np.random.default_rng(20261213)
s=p.read_csv('reconstruction/GSE202229_frozen_signature.csv',index_col=0); x=p.read_csv('phase3/beataml_waves1to4_norm_exp_dbgap.txt',sep='\t').dropna(subset=['display_label']);x=x.loc[~x.display_label.duplicated(False)].set_index('display_label').iloc[:,3:];x=x.loc[x.std(axis=1)>0];x=x.loc[x.index.intersection(p.read_csv('reconstruction/GSE202229_Interaction_DE.csv',index_col=0).index)];ix=x.index.intersection(s.index);z=x.sub(x.mean(axis=1),axis=0).div(x.std(axis=1),axis=0);cov=p.read_csv('phase3/beat_scores.csv',index_col=0); keys=['dbgap_subject_id','dbgap_rnaseq_sample']; c=p.read_excel('phase3/beataml_wv1to4_clinical.xlsx');c=c[c.dxAtSpecimenAcquisition.str.startswith('ACUTE MYELOID LEUKAEMIA',na=False)][keys+['ageAtSpecimenAcquisition','FLT3-ITD','NPM1']].dropna(subset=keys).drop_duplicates();c=c[~c.duplicated(keys,False)].rename(columns={'FLT3-ITD':'ITD','ageAtSpecimenAcquisition':'Age'});d=p.read_csv('phase3/beataml_probit_curve_fits_v4_dbgap.txt',sep='\t');d=d[d.converged.eq(True)&d.auc.notna()].dropna(subset=keys).groupby(keys+['inhibitor'],as_index=False).auc.mean().merge(c,on=keys).merge(cov,left_on=keys[1],right_index=True);d['Age']=p.to_numeric(d.Age,errors='coerce');cols=list(cov.columns[5:]);form='auc ~ '+' + '.join(['Age','C(ITD)','C(NPM1)',*cols]);w=s.loc[ix,'logFC']; types={'unweighted_signed':np.sign(w),'interaction_weighted':w,'unsigned':w*0+1}; rows=[]
for drug,h in d.groupby('inhibitor'):
 if drug not in ['Quizartinib (AC220)','Gilteritinib','Midostaurin','Crenolanib','Cytarabine']:continue
 h=h.dropna(subset=['Age','ITD','NPM1',*cols]).copy();h['auc']=(h.auc-h.auc.mean())/h.auc.std();base=smf.ols(form,h).fit();
 for k,ww in types.items():
  v=z.loc[ix].mul(ww,axis=0).sum()/abs(ww).sum();v=h[keys[1]].map(v);h['Alt']=(v-v.mean())/v.std();f=smf.ols(form+' + Alt',h).fit(cov_type='cluster',cov_kwds={'groups':h[keys[0]]},use_t=True);lo,hi=f.conf_int().loc['Alt'];rows.append([drug,k,len(h),h[keys[0]].nunique(),f.params.Alt,lo,hi,f.pvalues.Alt,f.rsquared-base.rsquared]);
 if drug.startswith('Quiz'):
  # Match size and signed composition within joint expression mean/SD strata.
  strata=(p.qcut(x.mean(axis=1),5,labels=False,duplicates='drop').astype(str)+'_'+p.qcut(x.std(axis=1),5,labels=False,duplicates='drop').astype(str)); pools={k:np.flatnonzero(strata.to_numpy()==k) for k in strata.unique()}; groups={k:np.sign(w.loc[ix[strata.loc[ix].eq(k)]].to_numpy()) for k in strata.loc[ix].unique()}; a=z.loc[:,h[keys[1]]].to_numpy();u=np.linalg.qr(base.model.exog,mode='reduced')[0];yr=base.resid.to_numpy(); null=[]
  def part(v):
   v=v-u@(u.T@v);return (yr@v)**2/((yr@yr)*(v@v))
  obs=part(np.sign(w.to_numpy())@z.loc[ix,h[keys[1]]].to_numpy());
  for _ in range(1000):
   v=np.zeros(len(h));
   for k,sign in groups.items():v+=sign@a[rng.choice(pools[k],len(sign),replace=False)];
   null.append(part(v))
  p.DataFrame({'partial_R2':null}).to_csv(P/'matched_null.csv',index=False);p.DataFrame([dict(observed=obs,median=np.median(null),q95=np.quantile(null,.95),empirical_p=(1+sum(np.array(null)>=obs))/1001,draws=1000)]).to_csv(P/'matched_summary.csv',index=False)
p.DataFrame(rows,columns=['drug','scoring','specimens','patients','beta','LCL','UCL','p','delta_R2']).to_csv(P/'alternate_scoring.csv',index=False)
