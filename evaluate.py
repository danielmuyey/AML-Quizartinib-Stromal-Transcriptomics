import pandas as pd,numpy as np,glob,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
s=pd.read_csv('../reconstruction/GSE202229_frozen_signature.csv',index_col=0);assert len(s)==2779 and s.pattern.value_counts().to_dict()=={'attenuation':2405,'other':214,'amplification':103,'reversal':57}
sets={}
for line in open('../reconstruction/hallmark.gmt'):
 k,_,*g=line.rstrip().split('\t');k=k.removeprefix('HALLMARK_');
 if k in 'MYC_TARGETS_V1 MYC_TARGETS_V2 E2F_TARGETS G2M_CHECKPOINT MTORC1_SIGNALING APOPTOSIS UNFOLDED_PROTEIN_RESPONSE OXIDATIVE_PHOSPHORYLATION GLYCOLYSIS REACTIVE_OXYGEN_SPECIES_PATHWAY'.split():sets[k]=g
sets['Monocytic']=['CD14','LYZ','FCGR3A','LST1','CTSS','CSF1R','S100A8','S100A9']
coverage=[]
def score(x,tag):
 x=x.loc[x.std(axis=1)>0]; z=x.sub(x.mean(axis=1),axis=0).div(x.std(axis=1),axis=0); out={}
 for k,g in [('Frozen',s.index),*[(v,s.index[s.pattern==v]) for v in sorted(s.pattern.unique())],*sets.items()]:
  ix=z.index.intersection(g);coverage.append([tag,k,len(ix),len(g)]);out[k]=z.loc[ix].mul(np.sign(s.loc[ix,'logFC']),axis=0).mean() if k not in sets else z.loc[ix].mean()
 return pd.DataFrame(out)
hgnc=pd.read_csv("hgnc.tsv",sep="\t",usecols=["ensembl_gene_id","symbol"]).dropna().drop_duplicates();hgnc=hgnc[~hgnc.ensembl_gene_id.duplicated(False)&~hgnc.symbol.duplicated(False)]; mapping=hgnc.set_index("ensembl_gene_id").symbol
res=[]
for f in sorted(glob.glob('*cell_info*')):
 m=pd.read_csv(f,sep='\t',index_col=0); x=pd.read_csv(f.replace('cell_info','UMIcounts'),sep='\t',index_col=0);assert x.columns.is_unique and set(m.index)==set(x.columns);lib=x.sum(axis=0); x.index=x.index.str.split(".",regex=False).str[0].map(mapping);x=x.loc[x.index.notna()].groupby(level=0).sum(); drug=f.split('_')[3];
 # Common across-arm scoring is computed below on paired labelled pseudobulks.
 for label in ['pre-sensitive','pre-resistant']:
  ids=m.index[m.drugSens==label]; bulk=x[ids].sum(axis=1);res.append((drug,label,len(ids),np.log2(1+1e6*bulk/lib[ids].sum())))
xx=pd.concat([r[3] for r in res],axis=1,join='inner');xx.columns=[f'{r[0]}_{r[1]}' for r in res];sc=score(xx,'ReSisTrace_common_gene_universe');sc.to_csv('resistrace_pseudobulk_scores.csv'); (sc.iloc[1::2].set_axis(["Control","Midostaurin","Quizartinib"])-sc.iloc[::2].set_axis(["Control","Midostaurin","Quizartinib"])).to_csv("resistrace_differences.csv");pd.DataFrame([(a,b,n) for a,b,n,_ in res],columns=['arm','label','cells']).to_csv('resistrace_counts.csv',index=False)
xx=pd.read_csv('beataml_waves1to4_norm_exp_dbgap.txt',sep='\t');xx=xx.dropna(subset=['display_label']);xx=xx.loc[~xx.display_label.duplicated(keep=False)].set_index('display_label').iloc[:,3:]; sc=score(xx,'BeatAML');sc.index.name='dbgap_rnaseq_sample';sc.to_csv('beat_scores.csv');pd.DataFrame(coverage,columns=['dataset','score','covered','total']).to_csv('coverage.csv',index=False)
c=pd.read_excel('beataml_wv1to4_clinical.xlsx');print(c.dxAtSpecimenAcquisition.value_counts().head(20));print(c['FLT3-ITD'].value_counts(dropna=False));print(c.NPM1.value_counts(dropna=False));print([k for k in c if 'FLT3' in k or 'RAS' in k]);
c=c[c.dxAtSpecimenAcquisition.str.startswith('ACUTE MYELOID LEUKAEMIA',na=False)].dropna(subset=['dbgap_rnaseq_sample','dbgap_subject_id']); keys=['dbgap_subject_id','dbgap_rnaseq_sample']; cov=['ageAtSpecimenAcquisition','FLT3-ITD','NPM1']; c=c[keys+cov].drop_duplicates();c=c[~c.duplicated(keys,keep=False)].rename(columns={'FLT3-ITD':'ITD','ageAtSpecimenAcquisition':'Age'});
d=pd.read_csv('beataml_probit_curve_fits_v4_dbgap.txt',sep='\t');d=d[d.converged.eq(True)&d.auc.notna()].dropna(subset=keys);d=d.groupby(keys+['inhibitor'],as_index=False).auc.mean();d=d.merge(c,on=keys,validate='many_to_one').merge(sc,left_on='dbgap_rnaseq_sample',right_index=True,validate='many_to_one');
rows=[]
for drug in ['Quizartinib (AC220)','Gilteritinib','Midostaurin','Crenolanib','Cytarabine']:
 h=d[d.inhibitor.eq(drug)].copy();h['Age']=pd.to_numeric(h.Age,errors='coerce'); n0=len(h); allcov=['Age','ITD','NPM1',*sets];h=h.dropna(subset=['auc','Frozen',*allcov]);
 for col in ['auc','Frozen','Age',*sets]:h[col]=(h[col]-h[col].mean())/h[col].std()
 form='auc ~ '+' + '.join(['Age','C(ITD)','C(NPM1)',*sets]);base=smf.ols(form,h).fit();fit=smf.ols(form+' + Frozen',h).fit(cov_type='cluster',cov_kwds={'groups':h.dbgap_subject_id},use_t=True);raw=smf.ols('auc ~ Frozen',h).fit(cov_type='cluster',cov_kwds={'groups':h.dbgap_subject_id},use_t=True);lo,hi=fit.conf_int().loc['Frozen'];rr=smf.ols('Frozen ~ '+form.split('~')[1],h).fit().rsquared;rows.append(dict(drug=drug,matched=n0,n=len(h),patients=h.dbgap_subject_id.nunique(),raw_beta=raw.params.Frozen,raw_p=raw.pvalues.Frozen,beta=fit.params.Frozen,lo=lo,hi=hi,p=fit.pvalues.Frozen,delta_R2=fit.rsquared-base.rsquared,partial_R2=1-fit.ssr/base.ssr,VIF=1/(1-rr),AUC_min=d[d.inhibitor.eq(drug)].auc.min(),AUC_max=d[d.inhibitor.eq(drug)].auc.max()));
r=pd.DataFrame(rows); r.loc[1:3,'secondary_BH']=multipletests(r.loc[1:3,'p'],method='fdr_bh')[1];r.to_csv('beat_models.csv',index=False);print(r.to_string(index=False))
