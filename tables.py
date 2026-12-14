from docx import Document
from docx.shared import Inches
from pathlib import Path
import pandas as pd
P=Path('workflow');d=Document('live_final/01_Revised_Manuscript.docx');M=pd.read_csv('reconstruction/GSE202229_manifest.csv');B=pd.read_csv('phase3/beat_models.csv');S=pd.read_csv('reconstruction/GSE202229_frozen_signature.csv');N=pd.read_csv('phase4/normalization.csv');R=pd.read_csv(P/'ReSisTrace_Corrected_Differences.csv',index_col=0)
def fill(i,rows):
 t=d.tables[i+2];hdr=[c.text for c in t.rows[0].cells];assert len(rows)==len(t.rows)-1
 for row,vals in zip(t.rows[1:],rows):
  for c,v in zip(row.cells,vals):
   if c.text!=str(v):c.text=str(v)
 pd.DataFrame(rows,columns=hdr).to_csv(P/f'Table_{i}.csv',index=False)
# Table 1 narrative fields remain as approved; numerical content is checked against sample manifest.
assert len(M)==12 and set(M.group.value_counts())=={3} and set(M.duration)=={'15 h'} and '3 nM' in set(M.dose)
fill(1,[[c.text for c in rr.cells] for rr in d.tables[3].rows[1:]])
r=[]
for t,k in zip(d.tables[4].rows[1:],['RPMI_drug','CM_drug','Vehicle_medium','Quiz_medium','Interaction']):
 z=pd.read_csv(f'reconstruction/GSE202229_{k}_DE.csv');n=int((z.FDR<.05).sum());r.append([t.cells[0].text,f'{len(z):,}',f'{n:,}',f'{100*n/len(z):.1f}%'])
fill(2,r);r=[]
for k,label in [('attenuation','Attenuation'),('amplification','Amplification'),('reversal','Directional reversal'),('other','Other')]:
 n=int(S.pattern.eq(k).sum());r.append([label,f'{n:,}',f'{100*n/len(S):.1f}%','Not tabulated' if k=='other' else f'{N[k].min():,}–{N[k].max():,}'])
fill(3,r+[['Total frozen signature',f'{len(S):,}','100.0%','—']]);mn=lambda x:f'{x:.3f}'.replace('-','−');fill(4,[[b.drug.replace(' (AC220)',''),f'{b.n}/{b.patients}',mn(b.beta),f'{mn(b.lo)} to {mn(b.hi)}',mn(b.p),f'{100*b.delta_R2:.2f}'] for b in B.itertuples()]);fill(5,[[lab,*[mn(R.loc[token,k]) for k in ['Frozen','attenuation','amplification','reversal']]] for token,lab in [('Control','DMSO vehicle'),('Quizartinib','Quizartinib'),('Midostaurin','Midostaurin')]])
# Generate correction draft explicitly; never overwrite the supplied authority.
for p in d.paragraphs:
 t=p.text
 if t.startswith('The estimated pre-resistant minus pre-sensitive score difference'):
  p.text=f'The estimated pre-resistant minus pre-sensitive score difference was +{R.loc["Quizartinib","Frozen"]:.3f} for quizartinib and +{R.loc["Midostaurin","Frozen"]:.3f} for midostaurin.'
 if t.startswith('The attenuation-associated subset exhibited corresponding differences'):
  p.text=f'The attenuation-associated subset exhibited corresponding differences of +{R.loc["Quizartinib","attenuation"]:.3f}, +{R.loc["Midostaurin","attenuation"]:.3f}, and +{R.loc["Control","attenuation"]:.3f} for quizartinib, midostaurin, and vehicle, respectively.'
 if '19 of 99 simulations retained any genes (maximum 3)' in t:
  q=pd.read_csv(P/'Deterministic_Additive_Null.csv').iloc[1:];p.text=t.replace('19 of 99 simulations retained any genes (maximum 3)',f'{int(q.frozen.gt(0).sum())} of 99 simulations retained any genes (maximum {int(q.frozen.max())}; deterministically seeded rerun)')
 if p._p.xpath('.//w:drawing'):
  all_fig=[x for x in d.paragraphs if x._p.xpath('.//w:drawing')];num=next(i+1 for i,x in enumerate(all_fig) if x._p is p._p) if any(x._p is p._p for x in all_fig) else 0
  if num in (6,7):
   caption=p.text.strip();p.clear();
   if caption:p.add_run(caption).add_break()
   p.add_run().add_picture(str(P/'figures'/f'Figure_{num}.png'),width=Inches(6.1))
d.save(P/'Manuscript_Corrections_For_Author_Review.docx')
