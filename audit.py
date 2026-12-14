import pandas as p,numpy as np
from scipy.stats import fisher_exact,spearmanr
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import LinearRegression
d=p.read_csv('reconstruction/GSE202229_Interaction_DE.csv',index_col=0); s=set(d.index[d.stable_signature]);u=set(d.index); rows=[]
for l in open('reconstruction/hallmark.gmt'):
 k,_,*g=l.rstrip().split('\t'); g=set(g)&u;a=len(g&s); odds,pv=fisher_exact([[a,len(s)-a],[len(g)-a,len(u)-len(s)-len(g)+a]],alternative='greater');rows.append([k,len(g),a,odds,pv]);
r=p.DataFrame(rows,columns=['pathway','eligible','overlap','odds_ratio','p']);r['BH']=multipletests(r.p,method='fdr_bh')[1];r.sort_values('p').to_csv('phase4/overlap.csv',index=False);print(r.nsmallest(12,'p').to_string(index=False));
b=p.read_csv('phase3/beat_scores.csv',index_col=0); cols=list(b.columns[5:]); x=b[cols];y=b.Frozen;z=LinearRegression().fit(x,y).score(x,y);print('Score redundancy in all expression specimens:',len(b),z,1/(1-z)); print(b.corr(method='spearman').Frozen.sort_values().to_string()); b.corr(method='spearman').to_csv('phase4/beat_score_correlations.csv');
for name,m in [('all',d.FDR.notna()),('interaction_FDR',d.FDR<.05),('frozen',d.stable_signature)]: print(name,d[m].pattern.value_counts().to_dict())
