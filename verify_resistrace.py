import pathlib,gzip,csv,collections,numpy as np,pandas as pd
P=pathlib.Path('phase3'); maps=collections.defaultdict(set); symbols=collections.defaultdict(set)
with open(P/'hgnc.tsv') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  i,g=r['ensembl_gene_id'],r['symbol'];
  if i and g:maps[i].add(g);symbols[g].add(i)
mapper={i:next(iter(gs)) for i,gs in maps.items() if len(gs)==1 and len(symbols[next(iter(gs))])==1}; bulk={}; counts={}
for f in sorted(P.glob('*cell_info*')):
 arm=f.name.split('_')[3];with_labels={}
 with gzip.open(f,'rt') as a:
  for row in csv.DictReader(a,delimiter='\t'):
   if row['drugSens'] in ('pre-sensitive','pre-resistant'):with_labels[row['']]=row['drugSens']
 with gzip.open(str(f).replace('cell_info','UMIcounts'),'rt') as a:
  lines=csv.reader(a,delimiter='\t'); ids=next(lines)[1:]; assert set(with_labels)<=set(ids) and len(ids)==len(set(ids));sels=[[i for i,c in enumerate(ids) if with_labels.get(c)==label] for label in ('pre-sensitive','pre-resistant')];gene=collections.defaultdict(lambda:np.zeros(2));total=np.zeros(2)
  for row in lines:
   v=np.fromiter(map(int,row[1:]),dtype=np.int64); yy=np.array([v[i].sum() for i in sels]);total+=yy;g=mapper.get(row[0].split('.')[0]);
   if g:gene[g]+=yy
 for j,label in enumerate(('pre-sensitive','pre-resistant')):bulk[f'{arm}_{label}']={g:np.log2(1+1e6*v[j]/total[j]) for g,v in gene.items()};counts[(arm,label)]=len(sels[j])
z=pd.DataFrame(bulk).dropna();z=z.loc[z.std(axis=1)>0];z=z.sub(z.mean(axis=1),axis=0).div(z.std(axis=1),axis=0);s=pd.read_csv('reconstruction/GSE202229_frozen_signature.csv',index_col=0)
expected=pd.read_csv(P/'resistrace_pseudobulk_scores.csv',index_col=0);rows=[]
for k,a in [('Frozen',s),*[(j,s[s.pattern.eq(j)]) for j in sorted(s.pattern.unique())]]:
 idx=z.index.intersection(a.index);sc=z.loc[idx].T@np.sign(a.loc[idx,'logFC'])/len(idx)
 for arm in ('Control','Quizartinib','Midostaurin'):
  dif=sc[f'{arm}_pre-resistant']-sc[f'{arm}_pre-sensitive'];dif0=expected.loc[f'{arm}_pre-resistant',k]-expected.loc[f'{arm}_pre-sensitive',k];assert abs(dif-dif0)<1e-10;rows.append([arm,k,len(idx),counts[arm,'pre-sensitive'],counts[arm,'pre-resistant'],dif,dif0])
pd.DataFrame(rows,columns=['arm','score','genes','sensitive_cells','resistant_cells','independent_difference','original_difference']).to_csv('workflow/ReSisTrace_Independent_Check.csv',index=False)
r=pd.DataFrame(rows,columns=['arm','score','genes','sensitive_cells','resistant_cells','independent_difference','original_difference']);r.pivot(index='arm',columns='score',values='independent_difference').to_csv('workflow/ReSisTrace_Corrected_Differences.csv')
