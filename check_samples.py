import re,csv,gzip,glob,tarfile
from pathlib import Path
import pandas as pd
rows=[]
for name,ds in [('reconstruction/GSE202229.soft','GSE202229'),('phase3/geo.soft','GSE306484'),('live_final/myc.soft','GSE293056'),('live_final/aml.soft','GSE116256')]:
 text=Path(name).read_text();n=0
 for b in text.split('\n^SAMPLE = ')[1:]:
  gsm=b.splitlines()[0]; title=re.findall(r'^!Sample_title = (.*)$',b,re.M)[0];c=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)$',b,re.M));d=re.findall(r'^!Sample_description = (.*)$',b,re.M); rows.append([ds,gsm,title,c.get('cell line',''),c.get('medium',''),c.get('treatment',''),c.get('time',''),' | '.join(d)]);n+=1
 assert n=={'GSE202229':12,'GSE306484':6,'GSE293056':22,'GSE116256':83}.get(ds,n) or (ds=='GSE116256' and n>=70),(ds,n)
 if ds=='GSE293056':
  def key(t):
   z=re.fullmatch(r'doxee17_d(\d+)(ut|dox)?_Rep(\d+)',t);assert z,t;d,k,r=z.groups();return f'doxee17_{k or "ut"}_d{d}_rep{r}'
  got=set(pd.read_csv('live_final/myc.gz',nrows=0).columns[2:]);assert got=={key(r[2]) for r in rows if r[0]==ds}
 if ds=='GSE116256':
  titles={r[1]:r[2] for r in rows if r[0]==ds};
  for f in glob.glob('live_final/*AML*-D0.*.txt.gz'):
   a,b=Path(f).name.split('_',1);title=b.split('.')[0]+('-anno' if '.anno.' in b else ''); assert titles[a]==title,(a,titles[a],title)
 if ds=='GSE306484':
  for f in glob.glob('phase3/*cell_info*'):
   a=Path(f).name.split('_')[0]; label=Path(f).name.split('_')[3]+' pre-treatment';assert any(r[1:3]==[a,label] for r in rows)
with open('workflow/Sample_Verification.csv','w') as f:w=csv.writer(f);w.writerow(['dataset','GSM','title','cell_line','medium','treatment','time','GEO_description']);w.writerows(rows)
print('Recorded',len(rows),'GEO sample records; matrix and eligibility joins also checked by analysis scripts')
