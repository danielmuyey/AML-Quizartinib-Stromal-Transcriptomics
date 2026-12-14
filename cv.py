import pandas as pd,numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score,mean_absolute_error,mean_squared_error
from scipy.stats import rankdata
from pathlib import Path
P=Path('live_final');s=pd.read_csv('reconstruction/GSE202229_frozen_signature.csv',index_col=0); x=pd.read_csv('phase3/beataml_waves1to4_norm_exp_dbgap.txt',sep='\t').dropna(subset=['display_label']);x=x.loc[~x.display_label.duplicated(False)].set_index('display_label').iloc[:,3:];
sets={l.split('\t')[0].removeprefix('HALLMARK_'):l.strip().split('\t')[2:] for l in open('reconstruction/hallmark.gmt')};cols='MYC_TARGETS_V1 MYC_TARGETS_V2 E2F_TARGETS G2M_CHECKPOINT MTORC1_SIGNALING APOPTOSIS UNFOLDED_PROTEIN_RESPONSE OXIDATIVE_PHOSPHORYLATION GLYCOLYSIS REACTIVE_OXYGEN_SPECIES_PATHWAY Monocytic'.split();sets['Monocytic']='CD14 LYZ FCGR3A LST1 CTSS CSF1R S100A8 S100A9'.split()
keys=['dbgap_subject_id','dbgap_rnaseq_sample'];c=pd.read_excel('phase3/beataml_wv1to4_clinical.xlsx');c=c[c.dxAtSpecimenAcquisition.str.startswith('ACUTE MYELOID LEUKAEMIA',na=False)][keys+['ageAtSpecimenAcquisition','FLT3-ITD','NPM1']].dropna(subset=keys).drop_duplicates();c=c[~c.duplicated(keys,False)].rename(columns={'FLT3-ITD':'ITD','ageAtSpecimenAcquisition':'Age'});d=pd.read_csv('phase3/beataml_probit_curve_fits_v4_dbgap.txt',sep='\t');d=d[d.converged.eq(True)&d.auc.notna()].dropna(subset=keys).groupby(keys+['inhibitor'],as_index=False).auc.mean().merge(c,on=keys);d['Age']=pd.to_numeric(d.Age,errors='coerce');d=d[d[keys[1]].isin(x.columns)].dropna(subset=['Age','ITD','NPM1']);ix=x.index.intersection(s.index);w=s.loc[ix,'logFC'].to_numpy();kinds=['baseline','signed','weighted','rank'];alphas=np.logspace(-2,4,13)
rows=[];pr=[]
for name,h in d.groupby('inhibitor'):
 if name not in ['Quizartinib (AC220)','Gilteritinib','Midostaurin','Crenolanib','Cytarabine']:continue
 ids=h[keys[1]];y=h.auc.to_numpy();g=h[keys[0]].to_numpy();raw=x.loc[:,ids].to_numpy();loc=x.index.get_indexer(ix); ranks=rankdata(raw,axis=0)/len(raw)-.5;clin=np.c_[h.Age,h.ITD.eq('positive'),h.NPM1.eq('positive')]; lookup=[x.index.get_indexer(x.index.intersection(sets[k])) for k in cols]
 def features(tr,te):
  m=raw[:,tr].mean(1);sd=raw[:,tr].std(1);ok=sd>0;z=(raw[:,np.r_[tr,te]]-m[:,None])/np.where(ok,sd,1)[:,None];z[~ok]=0;good=ok[loc];zz=z[loc[good]];ww=w[good];base=np.column_stack([clin[np.r_[tr,te]],*[z[it[ok[it]]].mean(0) for it in lookup]]);extra=[zz.T@np.sign(ww)/len(ww),zz.T@ww/abs(ww).sum(),ranks[loc[good]][:,np.r_[tr,te]].T@np.sign(ww)/len(ww)]; arr=[base,*[np.column_stack([base,e]) for e in extra]];out=[]
  for a in arr:
   sc=StandardScaler().fit(a[:len(tr)]);out.append((sc.transform(a[:len(tr)]),sc.transform(a[len(tr):])))
  return out
 pred=np.empty((len(h),4));
 for fold,(tr,te) in enumerate(GroupKFold(5).split(y,y,g)):
  assert not set(g[tr])&set(g[te]);err=np.zeros((4,len(alphas)))
  for ti,vi in GroupKFold(4).split(tr,y[tr],g[tr]):
   for j,(u,v) in enumerate(features(tr[ti],tr[vi])):
    for l,alpha in enumerate(alphas):err[j,l]+=np.mean((y[tr[vi]]-Ridge(alpha=alpha).fit(u,y[tr[ti]]).predict(v))**2)
  for j,(u,v) in enumerate(features(tr,te)):
   alpha=alphas[err[j].argmin()];pred[te,j]=Ridge(alpha=alpha).fit(u,y[tr]).predict(v); pr.append([name,fold,kinds[j],len(te),len(set(g[te])),alpha])
 for j,k in enumerate(kinds):rows.append([name,k,len(h),len(set(g)),r2_score(y,pred[:,j]),mean_squared_error(y,pred[:,j])**.5,mean_absolute_error(y,pred[:,j])]);
r=pd.DataFrame(rows,columns=['drug','model','specimens','patients','R2','RMSE','MAE']);r['delta_R2']=r.R2-r.drug.map(r[r.model.eq('baseline')].set_index('drug').R2);r.to_csv(P/'nested_cv.csv',index=False);pd.DataFrame(pr,columns=['drug','fold','model','specimens','patients','alpha']).to_csv(P/'cv_fold_summary.csv',index=False)
