import pandas as p,numpy as np
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
x=p.read_csv('reconstruction/GSE202229_logCPM.csv',index_col=0);m=p.read_csv('reconstruction/GSE202229_manifest.csv');x=x[m.column].to_numpy().T; a=m.medium.eq('CM').to_numpy(dtype=float); b=m.treatment.eq('Quiz').to_numpy(dtype=float);D=np.array([np.ones(len(a)),a,b,a*b]).T; A=D[:,:3];fit=A@np.linalg.lstsq(A,x,rcond=None)[0];res=(x-fit)/np.sqrt(1-np.diag(A@np.linalg.pinv(A)))[:,None];i=np.linalg.pinv(D);v=np.linalg.inv(D.T@D)[3,3];rng=np.random.default_rng(42)
def run(y):
 coef=i@y;r=coef[2];c=r+coef[3];err=((y-D@coef)**2).sum(axis=0)/8; pv=2*t.sf(np.divide(abs(coef[3]),np.sqrt(err*v),out=np.zeros_like(r),where=err>0),8); hit=multipletests(pv,method='fdr_bh')[1]<.05; rev=(np.sign(r)!=np.sign(c))&(np.minimum(abs(r),abs(c))>=.5); at=(abs(r)-abs(c)>=.5)&~rev; am=(abs(c)-abs(r)>=.5)&~rev;return [hit.sum(),(hit&at).sum(),(hit&am).sum(),(hit&rev).sum()]
p.DataFrame([run(x)]+[run(fit+res*rng.choice([-1,1],size=(len(a),1))) for _ in range(999)],columns=['selected','attenuation','amplification','reversal']).assign(draw=np.arange(1000)).to_csv('phase5b/attenuation_null.csv',index=False)
