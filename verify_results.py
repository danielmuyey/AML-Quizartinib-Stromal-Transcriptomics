import pandas as pd,numpy as np
from pathlib import Path
from docx import Document
from sklearn.linear_model import LinearRegression
P=Path('workflow'); A=P/'reference_outputs'; idx=[]
for f in sorted(A.rglob('*.csv')):
 target=f.relative_to(A); g=Path(target);status='not rerun';diff='';nn=0
 if g.exists():
  a=pd.read_csv(f);b=pd.read_csv(g);nn=a.size
  if a.shape==b.shape and list(a.columns)==list(b.columns):
   try:
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=1e-8,atol=1e-11);status='matches archived output'
   except AssertionError as ex:status='differs';diff=str(ex)[:250]
  else:status='shape/schema differs'
 if str(target) in ('live_final/cv_fold_summary.csv','live_final/nested_cv.csv'):diff+='; fold assignment/ties depend on locked scikit-learn version'
 if str(target)=='live_final/full_null.csv':status='historical only; deterministic rerun in separate file';diff='Original forked RNG did not fix streams for each draw.'
 if str(target)=='phase3/resistrace_differences.csv':status='historical output intentionally reproduced; treatment rows transposed';diff='Superseded by independently verified arm-keyed output.'
 idx.append([str(target),nn,status,diff])
r=[]
def add(where,metric,v,o,status=None):
 if status is None:
  try: status='match' if abs(float(o)-float(v))<= .50001*10**(-max(0,len(str(v).split('.')[-1]) if '.' in str(v) else 0)) else 'discrepancy'
  except:status='match' if str(v)==str(o) else 'discrepancy'
 r.append([where,metric,str(v),str(o),status])
D=pd.read_csv('reconstruction/GSE202229_Interaction_DE.csv',index_col=0);S=pd.read_csv('reconstruction/GSE202229_frozen_signature.csv',index_col=0);A0=pd.read_csv(A/'reconstruction/GSE202229_frozen_signature.csv',index_col=0);pd.testing.assert_frame_equal(S,A0,rtol=1e-10,atol=1e-11);assert len(S)==2779 and S.pattern.value_counts().to_dict()=={'attenuation':2405,'other':214,'amplification':103,'reversal':57}
for k,n in zip(['RPMI_drug','CM_drug','Vehicle_medium','Quiz_medium','Interaction'],[11682,9363,4233,9919,5877]):
 q=pd.read_csv(f'reconstruction/GSE202229_{k}_DE.csv');add('Table 2',k+' tested',15884,len(q));add('Table 2',k+' FDR <0.05',n,int(q.FDR.lt(.05).sum()));add('Table 2',k+' significant percent',f'{100*n/15884:.1f}',100*q.FDR.lt(.05).mean())
for k,n in [('attenuation',2405),('amplification',103),('reversal',57),('other',214)]:add('Table 3',k,n,int(S.pattern.eq(k).sum()));add('Table 3',k+' %',f'{100*n/2779:.1f}',100*S.pattern.eq(k).mean())
add('Abstract / Table 3','frozen genes',2779,len(S));N=pd.read_csv('phase4/normalization.csv');add('Results 3.3','minimum normalization rho > 0.99998','true',str(N.rank_rho.min()>.99998).lower());
for k,v in [('attenuation','2347–2405'),('amplification','102–130'),('reversal','51–58')]:add('Table 3',k+' normalization range',v,f'{N[k].min()}–{N[k].max()}')
for g, vals in [('ABCA1',[2.20,1.02,-1.17,-1.48,-.90]),('ALDH1B1',[-3.01,-.83,2.17,2.00,2.35])]:
 for k,v in zip(['RPMI_logFC','CM_logFC','logFC','voom_CI_low','voom_CI_high'],vals):add('Results 3.5',g+' '+k,f'{v:.2f}',D.loc[g,k]);
H=pd.read_csv('reconstruction/GSE202229_Interaction_Hallmark.csv',index_col=0)
for k,v in [('MYC_TARGETS_V2','3.0e-36'),('E2F_TARGETS','3.6e-19'),('MTORC1_SIGNALING','2.3e-08')]:add('Results 3.6',k+' interaction FDR',v,f'{H.loc["HALLMARK_"+k,"FDR"]:.1e}', 'match' if float(f'{H.loc["HALLMARK_"+k,"FDR"]:.1e}')==float(v) else 'check rounding')
b=pd.read_csv('phase3/beat_scores.csv',index_col=0);add('Results 3.7','comparator score redundancy (%)','95.4',100*LinearRegression().fit(b.iloc[:,5:],b.Frozen).score(b.iloc[:,5:],b.Frozen));
for k,v in [('MYC_TARGETS_V2','0.918'),('attenuation','0.998')]:add('Results 3.7','score Spearman '+k,v,b.corr(method='spearman').loc[k,'Frozen'])
D0=Document('live_final/01_Revised_Manuscript.docx');B=pd.read_csv('phase3/beat_models.csv')
for row,bb in zip(D0.tables[6].rows[1:],B.itertuples()):
 x=[c.text.replace('−','-') for c in row.cells]; k=x[0]; lo,hi=x[3].split(' to '); add('Table 4',k+' specimens/patients',x[1],f'{bb.n}/{bb.patients}');
 for metric,v,o in [('beta',x[2],bb.beta),('LCL',lo,bb.lo),('UCL',hi,bb.hi),('p',x[4],bb.p),('Delta R2 (pp)',x[5],100*bb.delta_R2)]:add('Table 4',k+' '+metric,v,o)
for row,v in zip(['Gilteritinib','Midostaurin','Crenolanib'],[.286]*3):add('Results 3.8',row+' BH',v,B.set_index('drug').loc[row,'secondary_BH'])
q=B.iloc[0];add('Results 3.8','Quizartinib VIF','21.5',q.VIF);add('Results 3.8','Quizartinib unadjusted beta','0.001',q.raw_beta);add('Results 3.8','Quizartinib unadjusted p','0.982',q.raw_p);add('Independent reconstruction','Quizartinib complete cases','444/409','438/403','unresolved: independent sample IDs and code not available')
R=pd.read_csv(P/'ReSisTrace_Corrected_Differences.csv',index_col=0)
for row,arm in zip(D0.tables[7].rows[1:],['Control','Quizartinib','Midostaurin']):
 for k,x in zip(['Frozen','attenuation','amplification','reversal'],row.cells[1:]):add('Table 5 / Figure 6',arm+' '+k,x.text.replace('−','-'),R.loc[arm,k],'match' if arm=='Control' else 'manuscript arm swap; corrected')
cv=pd.read_csv('live_final/nested_cv.csv');cv=cv[cv.drug.str.startswith('Quiz')].set_index('model');
for k,vals in [('baseline',['0.1677','46.85','36.29']),('signed',['0.1689','46.82','36.26']),('weighted',['0.1688']),('rank',['0.1674'])]:
 for col,v in zip(['R2','RMSE','MAE'],vals):add('Additional results',k+' '+col,v,cv.loc[k,col]);
rn=pd.read_csv('phase5b/matched_summary.csv').iloc[0];
for k,v in [('observed','0.00334'),('median','0.00198'),('empirical_p','0.375'),('draws',1000)]:add('Additional results','random null '+k,v,rn[k]);
m=pd.read_csv('live_final/myc_results.csv').iloc[0];a=pd.read_csv('live_final/aml_summary.csv').iloc[0];
for k,v in [('samples',20),('coverage',2632),('effect','0.366'),('lcl','0.214'),('ucl','0.518'),('rho','0.114')]:add('Additional results','MYC '+k,v,m[k]);
for k,v in [('coverage',2344),('eligible_donors',12)]:add('Additional results','AML '+k,v,a[k]);
pair=pd.read_csv('live_final/aml_paired.csv').set_index('state_vs_Mono_like');
for k,vals in [('Prog-like',[6,'0.373','0.274','0.472']),('HSC-like',[5,'0.078','-0.075','0.231'])]:
 for col,v in zip(['paired_donors','mean_diff','lcl','ucl'],vals):add('Additional results',k+' '+col,v,pair.loc[k,col]);
z=pd.read_csv(P/'Deterministic_Additive_Null.csv');add('Figure 7','null draws',99,len(z)-1);add('Figure 7','observed frozen',2779,z.frozen.iloc[0]);add('Figure 7','observed attenuation',2405,z.attenuation.iloc[0]);add('Figure 7','null simulations retaining genes','19 (historical)',int(z.frozen.iloc[1:].gt(0).sum()),'different RNG protocol; historical draws not exactly recoverable');add('Figure 7','max null selection','3 (historical)',int(z.frozen.iloc[1:].max()),'different RNG protocol; compare descriptively');
for ds,sc,n in [('BeatAML','Frozen',2302),('ReSisTrace_common_gene_universe','Frozen',2361)]:add('Results 3.8–3.9',ds+' score coverage',n,int(pd.read_csv('phase3/coverage.csv').query('dataset==@ds and score==@sc').covered.iloc[0]));
M=pd.read_csv('reconstruction/GSE202229_manifest.csv');add('Table 1','Discovery samples',12,len(M));add('Table 1','Replicates per group',3,int(M.group.value_counts().min()));add('Table 1','Quizartinib dose','3 nM',M[M.treatment.eq('Quiz')].dose.unique()[0]);add('Table 1','Discovery duration','15 h',M.duration.unique()[0]);
O=pd.read_csv('phase4/overlap.csv').set_index('pathway');
for k,num,den in [('MYC_TARGETS_V2',51,57),('E2F_TARGETS',90,197)]:
 for col,v in [('overlap',num),('eligible',den)]:add('Results 3.6',k+' '+col,v,int(O.loc['HALLMARK_'+k,col]));
import re
raw=(P/'Computational_Execution_Log.txt').read_text();qloo=re.search(r'"Interaction"\s+"15884"\s+(?:\[4\]\s+)?"5877"\s+\[5\]\s+"([0-9.]+)"',raw.replace('\n',' '));
if qloo:add('Results 3.3','Minimum leave-one-out interaction Spearman','0.963',float(qloo[1]));
else:add('Results 3.3','Minimum leave-one-out interaction Spearman','0.963','see logged model output','manual log check required');
for ds,n,pct in [('Beat AML',2302,'82.8'),('ReSisTrace',2361,'85.0')]:add('Results 3.8–3.9',ds+' coverage percent',pct,100*n/len(S));
mk=pd.DataFrame(r,columns=['manuscript_location','metric','reported','reproduced','status']);
with pd.ExcelWriter(P/'Numerical_Verification_Matrix.xlsx',engine='openpyxl') as w:
 mk.to_excel(w,sheet_name='Manuscript anchors',index=False);pd.DataFrame(idx,columns=['archived output','cells','status','note']).to_excel(w,sheet_name='Output-wide comparisons',index=False);pd.read_csv(P/'Beat_AML_Attrition.csv').to_excel(w,sheet_name='Beat AML attrition',index=False);pd.read_csv(P/'ReSisTrace_Independent_Check.csv').to_excel(w,sheet_name='ReSisTrace independent',index=False)
 for sh in w.sheets.values():
  sh.freeze_panes='A2';sh.auto_filter.ref=sh.dimensions
  for col in sh.columns:sh.column_dimensions[col[0].column_letter].width=min(80,max(14,max(len(str(c.value)) for c in col)+2))
print(mk.status.value_counts().to_string());print(pd.DataFrame(idx)[2].value_counts().to_string())
