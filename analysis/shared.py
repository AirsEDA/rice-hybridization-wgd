from pathlib import Path
import sys,os,json,hashlib,math,datetime,io,statistics,shutil
W=Path(__file__).resolve().parent
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, pandas as pd
from scipy import stats,special,optimize
M=DSS=W/'DNA'
METH=W/'results'/'CHH'
METH.mkdir(exist_ok=True,parents=True)
AUD=W/'results'
def read(path,**kwargs):return pd.read_csv(path,sep='\t',**kwargs)
def equal_u(a,b,f=1e-7):
    np.testing.assert_allclose(a,b,rtol=f,atol=f,equal_nan=True)
def bh(v):
    a=np.asarray(v,float);ok=np.isfinite(a);z=a.copy()
    if ok.any():z[ok]=stats.false_discovery_control(a[ok])
    return z
def write(v,file):
    z=pd.DataFrame(v) if not isinstance(v,pd.DataFrame) else v.copy()
    z.to_csv(file,sep='\t',index=False,lineterminator='\n',compression={'method':'gzip','mtime':1} if str(file).endswith('.gz') else None)
    return z
def hashed(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def keyed(d):
    v=d.copy()
    if 'pair_id' not in v:v['pair_id']=d.WK21_geneid+'||'+d.NB_geneid
    assert v.pair_id.is_unique
    return v.set_index('pair_id')
def se(x):return x.std(ddof=1)/np.sqrt(len(x))
def one2x2(a,b,c,d):
    OR,p=stats.fisher_exact([[int(a),int(b)],[int(c),int(d)]])
    return dict(exposed_hits=int(a),unexposed_hits=int(b),exposed_else=int(c),unexposed_else=int(d),n=int(a+b+c+d),OR=OR,p=p)
def hc_logit(X,y,term=1):
    """Logit MLE and HC1 sandwich. Never convert nonconvergence or separation into a finite result."""
    X=np.asarray(X,dtype=float); y=np.asarray(y,dtype=float)
    n,k=X.shape
    assert np.isfinite(X).all() and np.isfinite(y).all()
    bad=dict(n=n,hits=int(y.sum()),coef=np.nan,se=np.nan,odds=np.nan,lcl=np.nan,ucl=np.nan,p=np.nan,converged=False)
    if n<=k or y.max()==y.min() or np.linalg.matrix_rank(X)<k:return bad
    b=np.zeros(k);b[0]=special.logit(y.mean())
    def nll(b):return np.logaddexp(0,X@b).sum()-y@(X@b)
    for it in range(100):
        pr=special.expit(X@b); score=X.T@(y-pr);H=X.T@((pr*(1-pr))[:,None]*X)
        if np.linalg.cond(H)>1e11:return bad
        if max(abs(score))<1e-6:break
        diff=np.linalg.solve(H,score)
        step=1.
        while step>1e-6 and nll(b+step*diff)>nll(b)+1e-9:step/=2
        b+=step*diff
    if max(abs(score))>1e-5 or max(abs(b))>35:return bad
    inv=np.linalg.inv(H);rr=y-pr
    cov=inv@(X.T@((rr*rr)[:,None]*X))@inv*n/(n-k)
    e=np.sqrt(cov[term,term]);bet=b[term]
    return dict(n=n,hits=int(y.sum()),coef=bet,se=e,odds=np.exp(bet),lcl=np.exp(bet-1.96*e),ucl=np.exp(bet+1.96*e),p=2*stats.norm.sf(abs(bet/e)),converged=True)
def per_gene_methyl(side,context,region):
    meta=read(M/f'coordinates_{side}_{region}.tsv.gz')
    with np.load(DSS/f'{side}_{context}.npz') as z:
        n=z[region+'_n'].astype('float64');s=z[region+'_s'].copy();m=z[region+'_m'].astype('float64')
    assert len(meta)==len(n) and n.shape[1]==12
    assert (m<=n).all() and (m>=0).all()
    x=np.divide(100*m,n,out=np.full_like(n,np.nan),where=n>0)
    return meta,n,s,m,x
