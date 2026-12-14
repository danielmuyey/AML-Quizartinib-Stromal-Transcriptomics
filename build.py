from pathlib import Path
import pandas as pd,numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from docx import Document
from docx.shared import Inches,Pt
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import zipfile
P=Path('phase5b'); F=P/'figures'; F.mkdir(exist_ok=True)
D=pd.read_csv('reconstruction/GSE202229_Interaction_DE.csv',index_col=0); B=pd.read_csv('phase3/beat_models.csv'); N=pd.read_csv('phase4/normalization.csv'); R=pd.read_csv('phase3/resistrace_differences.csv',index_col=0).loc[['Control','Quizartinib','Midostaurin']]; O=pd.read_csv('phase4/overlap.csv'); Q=pd.read_csv('reconstruction/GSE202229_QC.csv');
plt.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}); blue='#28678a'; orange='#ad5821'; teal='#267d71'; gray='#8b929a'
def save(fig,i):
 fig.tight_layout();
 for ext in ('png','svg','pdf'):fig.savefig(F/f'Figure_{i}.{ext}',dpi=600,bbox_inches='tight',facecolor='white');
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
import re,json,html
refs=[r for r in json.load(open(P/'refs.json')) if r['first'] not in ('Huang','Goveia')]
for r in refs:r['title']=' '.join(html.unescape(re.sub('<[^>]+>','',r['title'])).split())
refs.sort(key=lambda r:(r['first'].lower(),r['year']))
rf=pd.DataFrame(refs);rf['DOI link']='https://doi.org/'+rf.doi
with pd.ExcelWriter(P/'07_Verified_References.xlsx',engine='openpyxl') as writer:
 rf.to_excel(writer,index=False); sheet=writer.sheets['Sheet1'];
 for c in list(sheet.columns)[-1][1:]:c.hyperlink=c.value;c.style='Hyperlink'
def doi_link(p,url):
 from docx.opc.constants import RELATIONSHIP_TYPE
 h=OxmlElement('w:hyperlink');h.set(qn('r:id'),p.part.relate_to(url,RELATIONSHIP_TYPE.HYPERLINK,is_external=True));r=OxmlElement('w:r');t=OxmlElement('w:t');t.text=url;r.append(t);h.append(r);p._p.append(h)
T='Stromal Context-Dependent Transcriptional Responses to Quizartinib in Acute Myeloid Leukemia: Internal Robustness and Limits of Cross-Cohort Generalization'
def doc():
 d=Document(); st=d.styles['Normal']; st.font.name='Times New Roman';st.font.size=Pt(11);st.paragraph_format.space_after=Pt(7);return d
def table(d,caption,headers,rows):
 d.add_heading(caption,2);t=d.add_table(rows=1,cols=len(headers));t.style='Light Shading Accent 1';
 for c,v in zip(t.rows[0].cells,headers):c.text=str(v)
 for row in rows:
  for c,v in zip(t.add_row().cells,row):c.text=str(v)
 return t
d=doc(); d.add_heading(T,0); orig=Document('Manuscript_newR.docx');
for i in range(3,9):
 v=orig.paragraphs[i].text
 if v:d.add_paragraph(v)
d.add_paragraph('Corresponding author ORCID: 0000-0001-6674-5513'); d.add_page_break(); sections={}; token=0
for l in (P/'article.txt').read_text().splitlines():
 if not l:continue
 token+=1
 if l.startswith('#'):
  n=len(l)-len(l.lstrip('#'));h=l[n:].strip();sections[h]=token;d.add_heading(h,n)
 else:
  z=d.add_paragraph();
  for i,s in enumerate(l.split('**')):z.add_run(s).bold=bool(i%2)
d.add_heading('References',1)
for rr in refs:
 p=d.add_paragraph(f"{rr['authors']} ({rr['year']}) {rr['title']}. {rr['journal']} {rr['volume']}:{rr['pages']}. ");doi_link(p,'https://doi.org/'+rr['doi'])
d.add_heading('Tables',1)
table(d,'Table 1. Dataset designs',['Dataset','Material and endpoint','Analysis unit'],[['GSE202229','MOLM-13; 3 nM quizartinib or DMSO × RPMI or HS-5 CM; 15 h','12 RNA-seq samples; 3 per group'],['Beat AML waves 1–4','Baseline RNA; ex vivo viability-curve AUC','Specimen; clustering by patient'],['GSE306484','Pretreatment MOLM-13 RNA; sister-lineage recovery at 72 h','One library pair per arm; descriptive pseudobulks']]);
table(d,'Table 2. Factorial differential expression',['Contrast','FDR <0.05','Genes tested'],[(name,int((pd.read_csv(f'reconstruction/GSE202229_{f}_DE.csv').FDR<.05).sum()),15884) for name,f in [('Quizartinib effect in RPMI','RPMI_drug'),('Quizartinib effect in CM','CM_drug'),('CM effect under vehicle','Vehicle_medium'),('CM effect under quizartinib','Quiz_medium'),('Medium × treatment','Interaction')]])
table(d,'Table 3. Frozen signature and normalization robustness',['Pattern','Frozen count','Range across normalization fits at interaction FDR <0.05'],[(g,int((S.pattern==g).sum()),'Not tabulated' if g=='other' else f'{N[g].min()}–{N[g].max()}') for g in groups]);
table(d,'Table 4. Beat AML complete-case evaluation',['Drug','Specimens / patients','β (95% CI)','P','ΔR² (pp)'],[(r.drug,f'{r.n} / {r.patients}',f'{r.beta:.3f} ({r.lo:.3f}, {r.hi:.3f})',f'{r.p:.3f}',f'{100*r.delta_R2:.2f}') for r in B.itertuples()]);
table(d,'Table 5. ReSisTrace pre-resistant minus pre-sensitive scores',['Arm','Frozen','Attenuation','Amplification','Reversal'],[(i,*[f'{r[k]:.3f}' for k in ['Frozen','attenuation','amplification','reversal']]) for i,r in R.iterrows()]);
d.add_heading('Figure legends',1)
legends=['Discovery factorial design and external evaluation endpoints. CM, conditioned medium.','Interaction evidence and estimated interaction effect-size distribution among expression-filtered genes.','Drug effect estimates by medium in the frozen set and for ABCA1 and ALDH1B1. Pattern labels are descriptive.','Significant interaction counts by normalization method and fractions of eligible genes in the five most enriched overlaps.','Beat AML standardized AUC associations with patient-clustered 95% intervals and in-sample incremental R². VIF, variance inflation factor.','ReSisTrace pretreatment pseudobulk score differences by survival label. DMSO is the vehicle control; bars are descriptive.']
for i,l in enumerate(legends,1):d.add_paragraph(f'Figure {i}. {l}');d.add_picture(str(F/f'Figure_{i}.png'),width=Inches(6.05))
d.add_heading('Supplementary materials',1);d.add_paragraph('Sample manifest; contrast-level gene tables; frozen signature; sample-level discovery QC; Hallmark results; external score coverage, descriptive and model tables; normalization and redundancy outputs.');
d.save(P/'01_Cytotechnology_Revised_Manuscript_Clean.docx');
for s in d.sections:
 n=OxmlElement('w:lnNumType');n.set(qn('w:countBy'),'1');n.set(qn('w:start'),'1');n.set(qn('w:restart'),'continuous');s._sectPr.append(n)
d.save(P/'02_Cytotechnology_Revised_Manuscript_Line_Numbered.docx');
r=doc();r.add_heading('Point-by-point response: proposed reframed manuscript',0);r.add_paragraph('The entries below paraphrase the numbered reviewer comments. The scientific claims have been narrowed; the functional requests have not been fulfilled. Locations are section anchors rather than unverified rendered line numbers.');
anchors=['Introduction; Discussion','Introduction; Study limitations','Conclusion; Study limitations','Materials and methods; Results','Discovery design and sample verification','Introduction; Study limitations','Attenuation predominates across normalization schemes','Factorial modeling and response classifications','Introduction','Introduction; Discussion','Introduction','Attenuation predominates across normalization schemes','Discovery design and sample verification; Beat AML pharmacogenomic evaluation','Discussion; Conclusion','Study limitations','Study limitations; Beat AML pharmacogenomic evaluation','Study limitations; Conclusion'];
details={0:'The interaction was detected for 5,877 of 15,884 tested genes and was stable across normalization approaches. The external results do not establish a new resistance mechanism; this limits the novelty claim.',2:'The legacy expression panel is not presented as validation. There are no new functional experiments, and the requested functional demonstration is not fulfilled.',4:'All 12 count columns now map to quizartinib or DMSO under RPMI or HS-5 conditioned medium. None maps to ATM treatment. The historical 239-gene result is replaced, not relabeled.',5:'The public stromal series consists of disease-group comparisons. We do not infer an SD-208 effect and have excluded this series from the reconstructed article.',6:'In the corrected analysis, ABCA1 drug effects were +2.20 and +1.02 log₂ units in RPMI and conditioned medium, respectively; ALDH1B1 effects were −3.01 and −0.83. This does not reconcile the legacy Table S1 contrast or verify qPCR provenance.',7:'We now report the five explicit contrast vectors and robust edgeR quasi-likelihood results with contrast-level BH correction. Separate voom intervals are labeled. The former omnibus and Wald output provenance remains unresolved.',11:'ABCA1 and ALDH1B1 are illustrative expression results only. Neither metabolic flux nor causal contributions to sensitivity were measured.',12:'The observed exposure was 3 nM quizartinib for 15 hours. The gilteritinib AUC analysis is an external association test; it cannot establish on-target causality.',13:'There is no three-target treatment arm or direct AML–MSC crosstalk experiment in the reconstructed analysis. The therapeutic hypothesis and mechanistic graphical claims are withdrawn.',14:'The data do not provide a matched measure of viability or apoptosis at RNA harvest. Population selection or damage cannot be excluded.',15:'Beat AML is patient-derived but uses ex vivo response rather than clinical outcomes. We do not draw conclusions about normal hematopoiesis or ATM inhibitor safety.'}
for i,row in pd.read_csv('phase4/review.csv').iterrows():
 r.add_heading(str(row.iloc[0]),2);r.add_paragraph('Concern: '+row.iloc[1]);r.add_paragraph('Thank you for raising this issue. '+details.get(i,'We narrowed this part of the analysis to what the verified sample design can support; the revised paper no longer relies on the previous mechanistic interpretation.'));r.add_paragraph('Response and correction: '+row.iloc[2]+'.');r.add_paragraph('Location: '+anchors[i]+'.');r.add_paragraph('Remaining limitation: '+row.iloc[3]+'.')
 r.add_paragraph('The prior result is not carried forward as evidence for the removed mechanism.' if i in [2,4,5,6,8,9,10,11,13] else 'The revised scope does not imply that the original functional claim was verified.')
r.save(P/'03_Cytotechnology_Point_by_Point_Response.docx');
c=doc();c.add_heading('Editorial inquiry and cover email — draft, not sent',0); text=Path('phase4/editor_inquiry.txt').read_text().replace('Would Cytotechnology consider','A complete proposed revised manuscript is attached for preliminary editorial assessment. Would Cytotechnology consider');[c.add_paragraph(x) for x in text.split('\n\n')];c.save(P/'04_Editorial_Inquiry_and_Cover_Letter.docx')
for fn,title,paras in [('09_Final_Scientific_Integrity_Audit.docx','Scientific integrity audit',['GSE202229: 12 annotated vehicle/quizartinib samples, 3 nM, two media, no ATM arms. All manuscript counts and estimates use the corrected analysis.','GSE107490 and legacy qPCR removed from the article. The reviewer response distinguishes source-study functional findings from this study. No causal, metabolic-flux, therapeutic efficacy, or clinical efficacy claims remain.','Frozen gene membership unchanged. External estimates include negative findings; ReSisTrace has no independent within-arm replicate inference.','Outstanding: author approval and declarations, current journal-specific layout confirmation, verbatim reviewer text and verified printed line spans, permanent deposit and editor decision.']),('10_Manuscript_Readiness_Report.docx','Readiness for preliminary editorial assessment',['Suitable as a clearly marked proposed computational draft, not an approved resubmission. No manuscript was sent or submitted.','The originality case is limited to interaction decomposition, robustness, and limits of external transfer. No direct factorial replication or functional validation.','Completed: expression-matched random scores, exploratory additive-null analysis and alternative scoring. Pending: MYC perturbation and primary AML donor-level single-cell analyses.','Before formal submission: verify editorial requirements, confirm author details and declarations, resolve citation and formatting checks, deposit code, and insert exact review quotations and rendered line ranges.'])]:
 z=doc();z.add_heading(title,0);[z.add_paragraph(p) for p in paras];z.save(P/fn)
def archive(fn,files):
 with zipfile.ZipFile(P/fn,'w',zipfile.ZIP_DEFLATED) as z:
  for f in files:z.write(f,str(f))
archive('05_Publication_Quality_Figures.zip',F.glob('*'))
archive('06_Supplementary_Materials.zip',[*Path('reconstruction').glob('GSE202229*.csv'),*Path('reconstruction').glob('GSE202229*.pdf'),*[Path('phase3')/f for f in ['beat_models.csv','coverage.csv','resistrace_counts.csv','resistrace_differences.csv']],*Path('phase4').glob('*.csv'),*P.glob('*.csv')]);
archive('08_Complete_Reproducibility_Package.zip',[Path(k) for k in ['reconstruction.zip','phase3_results.zip','phase4_results.zip','phase5b/build.py','phase5b/article.txt','phase5b/expand.py','phase5b/refs.json','phase5b/sensitivity.py','phase5b/attenuation_null.py','phase5b/matched_summary.csv','phase5b/matched_null.csv','phase5b/attenuation_null.csv','phase5b/alternate_scoring.csv']]);
