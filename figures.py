from pathlib import Path
import pandas as pd,numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from docx import Document
from docx.shared import Inches,Pt
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import zipfile
P=Path('workflow'); F=P/'figures'; F.mkdir(exist_ok=True)
D=pd.read_csv('reconstruction/GSE202229_Interaction_DE.csv',index_col=0); B=pd.read_csv('phase3/beat_models.csv'); N=pd.read_csv('phase4/normalization.csv'); R=pd.read_csv('workflow/ReSisTrace_Corrected_Differences.csv',index_col=0).loc[['Control','Quizartinib','Midostaurin']]; O=pd.read_csv('phase4/overlap.csv'); Q=pd.read_csv('reconstruction/GSE202229_QC.csv');
plt.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}); blue='#28678a'; orange='#ad5821'; teal='#267d71'; gray='#8b929a'
def save(fig,i):
 fig.tight_layout();
 for ext in ('png','svg','pdf','tiff'):fig.savefig(F/f'Figure_{i}.{ext}',dpi=600,bbox_inches='tight',facecolor='white');
 plt.close(fig)
f,a=plt.subplots(figsize=(8,5));a.set(xlim=(0,1),ylim=(0,1));a.axis('off')
def box(x,y,text,col=blue):a.text(x,y,text,ha='center',va='center',fontsize=9,bbox=dict(boxstyle='round,pad=.65',fc='#f3f7fa',ec=col,lw=1.1))
def arrow(x,y,X,Y):a.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='->',lw=1,color=gray))
a.text(.5,.97,'Discovery  |  MOLM-13 • 15 h • n = 3 per condition',ha='center',weight='bold')
for x,label in zip([.12,.37,.63,.88],['RPMI\nDMSO','RPMI\n3 nM quizartinib','HS-5 CM\nDMSO','HS-5 CM\n3 nM quizartinib']): box(x,.82,label);arrow(x,.73,.5,.64)
box(.5,.58,'Primary interaction = drug effect in CM − drug effect in RPMI');arrow(.5,.52,.5,.46);box(.5,.40,'Robustness: normalization and sample omission');arrow(.5,.34,.5,.28);box(.5,.22,'Frozen 2,779-gene signed signature',teal)
for x,label in [( .23,'Beat AML  |  ex vivo AUC'),(.77,'ReSisTrace  |  survival-state labels')]:arrow(.5,.16,x,.09);box(x,.04,label,teal)
save(f,1)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.5));h=D.FDR<.05
for mask,c,label in [(~h,gray,'FDR ≥ 0.05'),(h,blue,'FDR < 0.05')]:a.scatter(D.logFC[mask],-np.log10(D.FDR[mask]),s=3,c=c,alpha=.45,label=label,rasterized=True)
a.set(xlabel='Interaction log₂ fold change',ylabel='−log₁₀ adjusted P',title='A  |  Interaction evidence');a.legend(frameon=False,markerscale=2);b.hist(D.logFC,bins=85,color=blue);b.axvline(0,color='black',lw=.8);b.set(xlabel='Interaction log₂ fold change',ylabel='Genes',title='B  |  Effect distribution');save(f,2)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.8));S=D[D.stable_signature]; colors=[blue,orange,teal,gray]; groups=['attenuation','amplification','reversal','other'];
for g,c in zip(groups,colors):
 t=S[S.pattern.eq(g)];a.scatter(t.RPMI_logFC,t.CM_logFC,s=8,alpha=.5,c=c,label=g)
a.axhline(0,color=gray,lw=.6);a.axvline(0,color=gray,lw=.6);a.set(xlabel='Drug effect in RPMI (log₂)',ylabel='Drug effect in CM (log₂)',title='A  |  Frozen discovery genes');a.legend(frameon=False,fontsize=7)
for j,(g,row) in enumerate(D.loc[['ABCA1','ALDH1B1']].iterrows()):b.plot([0,1],[row.RPMI_logFC,row.CM_logFC],'o-',label=g,color=colors[j]);
b.axhline(0,color=gray,lw=.6);b.set(xticks=[0,1],xticklabels=['RPMI','CM'],ylabel='Drug effect (log₂)',title='B  |  Discovery examples');b.legend(frameon=False);save(f,3)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.7));a.barh(N.method,N.interaction,color=blue);a.set(xlabel='Interactions at FDR < 0.05',title='A  |  Normalization sensitivity');o=O.iloc[:5].iloc[::-1];b.barh(o.pathway.str.replace('HALLMARK_','',regex=False).str.replace('_',' '),o.overlap/o.eligible,color=teal);b.set(xlim=(0,1),xlabel='Fraction of eligible genes in signature',title='B  |  Top gene-set overlaps');save(f,4)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.6));y=np.arange(len(B));a.errorbar(B.beta,y,xerr=[B.beta-B.lo,B.hi-B.beta],fmt='o',color=blue,capsize=3);a.axvline(0,color=gray,lw=.7);a.set(yticks=y,yticklabels=B.drug,xlabel='Adjusted coefficient (95% CI)',title='A  |  Ex vivo AUC');a.invert_yaxis();b.barh(y,100*B.delta_R2,color=teal);b.set(yticks=y,yticklabels=[],xlabel='Incremental R² (percentage points)',title='B  |  In-sample gain');b.invert_yaxis();b.text(.02,.02,'Quizartinib VIF: 21.5',transform=b.transAxes);save(f,5)
f,a=plt.subplots(figsize=(7.2,3.6)); names=['Frozen','attenuation','amplification','reversal']; x=np.arange(len(names));
for j,(g,col) in enumerate(zip(R.index,[gray,blue,orange])):a.bar(x+(j-1)*.24,R.loc[g,names],.23,color=col,label='DMSO' if g=='Control' else g)
a.axhline(0,color='black',lw=.7);a.set(xticks=x,xticklabels=[x.title() for x in names],ylabel='Pre-resistant − pre-sensitive score');a.legend(frameon=False,ncol=3);save(f,6)

C=pd.read_csv('live_final/nested_cv.csv');M=pd.read_csv('live_final/myc_sample_scores.csv');S=pd.read_csv('live_final/aml_paired.csv');N=pd.read_csv(P/'Deterministic_Additive_Null.csv') if (P/'Deterministic_Additive_Null.csv').exists() else None
R=pd.read_csv('phase5b/matched_null.csv');B=pd.read_csv('phase5b/alternate_scoring.csv');
def figs(f,n):
 f.tight_layout();
 for ext in ['svg','pdf','tiff','png']:f.savefig(F/f'Figure_{n}.{ext}',dpi=600,facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(f)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.5));
if N is not None:
 v=N.iloc[1:].frozen;a.hist(v,bins=np.arange(-.5,max(1,v.max())+1.5),color=blue);a.set(xlabel='Genes retained under the additive null',ylabel='Simulations',title='a  Full selection pipeline');a.text(.97,.83,'Observed: 2,779\n(outside simulated range)',ha='right',transform=a.transAxes)
else:
 z=pd.read_csv('phase5b/attenuation_null.csv');a.hist(np.log10(1+z.iloc[1:].selected),bins=20,color=blue);a.axvline(np.log10(1+z.iloc[0].selected),color=orange);a.set(xlabel='log₁₀(1 + selected genes)',ylabel='Simulations',title='a  Exploratory log-expression null')
b.hist(R.partial_R2,bins=38,color=teal);b.axvline(.003338,color=orange,lw=2,label='Frozen score');b.set(xlabel='Partial R²',title='b  Matched random signatures');b.legend(frameon=False);figs(f,7)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.5));u=B[B.drug.str.startswith('Quiz')];y=np.arange(3);a.errorbar(u.beta,y,xerr=[u.beta-u.LCL,u.UCL-u.beta],fmt='o',color=blue,capsize=3);a.axvline(0,color='gray',lw=.7);a.set(yticks=y,yticklabels=['Signed','Weighted','Unsigned'],xlabel='Adjusted coefficient (95% CI)',title='a  Association sensitivity');a.invert_yaxis();v=C[C.drug.str.startswith('Quiz')];b.barh(np.arange(4),v.R2,color=[teal,blue,blue,blue]);b.set(yticks=np.arange(4),yticklabels=['Baseline','+ signed','+ weighted','+ rank'],xlabel='Out-of-sample R²',title='b  Patient-grouped prediction');b.invert_yaxis();figs(f,8)
f,(a,b)=plt.subplots(1,2,figsize=(8,3.6));
for k,g in M.groupby('condition'):
 t=g.groupby('day').score.mean();a.plot(t.index,t,'o-',color=blue if k=='dox' else teal,label='MYC induced' if k=='dox' else 'Untreated');a.scatter(g.day,g.score,s=12,alpha=.45,color=blue if k=='dox' else teal)
a.set(xlabel='Differentiation day',ylabel='Frozen score',title='a  Ectopic MYC context');a.legend(frameon=False);y=np.arange(len(S));b.errorbar(S.mean_diff,y,xerr=[S.mean_diff-S.lcl,S.ucl-S.mean_diff],fmt='o',color=blue,capsize=3);b.axvline(0,color='gray');b.set(yticks=y,yticklabels=[f'{k} (n={n})' for k,n in zip(S.state_vs_Mono_like,S.paired_donors)],xlabel='Paired score difference vs Mono-like',title='b  Primary AML pseudobulk');b.invert_yaxis();figs(f,9)
