"""Promoter-level analyses for methylation changes and TE proximity.
Input calls use the fixed-region DSS results.
"""
from shared import *
import lzma
from functools import lru_cache
directions=[(1,'higher'),(-1,'lower')]
comp={'H':(0,2),'H4':(1,3),'WP':(0,1),'WF':(2,3)}
basecut={'CG':10,'CHG':5,'CHH':2}
def decode_pack(path,src):
    info=json.loads((path/'metadata.json').read_text(encoding='utf8'))[src]
    u=lzma.decompress((path/(src+'.i8.xz')).read_bytes())
    assert hashlib.sha256(u).hexdigest()==info['decoded_SHA256']
    mat=np.frombuffer(u,dtype='i1').reshape((len(info['columns']),info['n']))
    assert np.isin(mat,[-2,-1,0,1]).all()
    names=read(M/f'coordinates_{src}_promoter_2kb.tsv.gz').region_id
    assert hashlib.sha256(('\n'.join(names)+'\n').encode()).hexdigest()==info['BED_SHA256']
    return pd.DataFrame(mat.T,index=names,columns=info['columns'])
@lru_cache(maxsize=2)
def tagger(side):
    x=read(W/'inputs/TE_annotated_RNA.tsv.gz')
    return x[x.unit==side].set_index('gene_id').prox_TE.astype(float)
@lru_cache(maxsize=5000)
def hp(n,f,k):
    lo=max(0,k-(n-f)); hi=min(f,k)
    a=stats.hypergeom.pmf(np.arange(lo,hi+1),n,f,k)
    return lo,a/a.sum()
def stratified(x,y,s):
    x=np.asarray(x,int);y=np.asarray(y,int);s=pd.factorize(s)[0]
    assert min(s)>=0
    freq=np.bincount(4*s+2*x+y,minlength=4*(max(s)+1)).reshape(-1,4)
    D,C,Ba,Aa=freq.T
    eligible=((Aa+Ba)>0)&((C+D)>0)&((Aa+C)>0)&((Ba+D)>0)
    a,b,c,d=[o[eligible].astype(float) for o in [Aa,Ba,C,D]]
    n=a+b+c+d
    R=a*d/n;Sx=b*c/n
    r=R.sum();s=Sx.sum()
    k=int(a.sum());f=np.array([1.]);low=0
    for i in range(len(n)):
        lo,z=hp(int(n[i]),int(a[i]+b[i]),int(a[i]+c[i]));low+=lo;f=np.convolve(f,z)
    f=f/f.sum()
    pv=float(min(1,f[f<=f[k-low]*(1+1e-8)].sum())) if n.size else np.nan
    # RBG variance, no artificial cell corrections
    orci=[np.nan]*3
    if r>0 and s>0:
        p=(a+d)/n;q=(b+c)/n
        var=.5*((p*R).sum()/r**2+(p*Sx+q*R).sum()/(r*s)+(q*Sx).sum()/s**2)
        orci=[r/s,r/s*np.exp(-1.95996398454*np.sqrt(var)),r/s*np.exp(1.95996398454*np.sqrt(var))]
    dev=(a-(a+b)*(a+c)/n).sum()
    va=((a+b)*(c+d)*(a+c)*(b+d)/(n*n*(n-1))).sum()
    return dict(strata=len(freq),informative_strata=len(a),n_informative=int(n.sum()),hits_informative=int((a+c).sum()),MH_OR=orci[0],MH_lower=orci[1],MH_upper=orci[2],exact_p=pv,MH_asym_p=stats.chi2.sf(dev*dev/va,1) if va>0 else np.nan)
def quintile(v,q):
    x=pd.qcut(v,q,labels=False,duplicates='drop')
    return np.nan_to_num(np.asarray(x),nan=0).astype(int)
def zscore(x):
    return (x-x.mean())/x.std()
def harmonic(x,y):return np.divide(2.*x*y,x+y,out=np.zeros_like(x,dtype=float),where=(x+y)>0)
def age(meta,n,s,m,p,src,a,b,ok,alt=False):
    num=n[ok].reshape(-1,4,3).sum(axis=2);site=s[ok].reshape(-1,4,3).sum(axis=2)
    val=p[ok].reshape(-1,4,3).mean(axis=2)
    return val[:,0 if alt else a],val[:,b]-val[:,a],num[:,a],num[:,b],site[:,a],site[:,b]
def balance(te,v):
    ref,gap,u,t,s,q=v;xp=te.astype(int)
    h=harmonic(u,t);j=harmonic(s,q)
    group=quintile(ref,10)*9+quintile(h,3)*3+quintile(j,3)
    coarse=quintile(ref,5)*6+quintile(h,3)*2+quintile(j,2)
    X=np.column_stack([np.ones(len(xp)),xp]+[zscore(np.log1p(k)) for k in [ref,u,t,s,q]])
    return group,coarse,X
def continuous(data,te):
    group,coarse,X=balance(te,data)
    y=data[1]
    terms=[]
    for lab,x in [('unadjusted',X[:,:2]),('covariate_adjusted',X)]:
        inv=np.linalg.inv(x.T@x);b=inv@x.T@y
        err=y-x@b
        vc=inv@(x.T@((err**2)[:,None]*x))@inv*len(y)/(len(y)-x.shape[1])
        se=math.sqrt(vc[1,1])
        terms.append(dict(model=lab,TE_plus_mean_pp=y[te==1].mean(),TE_minus_mean_pp=y[te==0].mean(),estimate_pp=b[1],HC1=se,lcl=b[1]-1.96*se,ucl=b[1]+1.96*se))
    return terms
def expanded(analysis_name,side,ct,comparison,delt,code,te,table,alt=None):
    selected=code!=-2;ok=selected&np.isfinite(te)
    x=te[ok].astype(int)
    core=dict(run=analysis_name,origin=side,context=ct,contrast=comparison,delta_pp=delt,
        tested=selected.sum(),eligible=ok.sum(),te_positive=x.sum(),te_negative=(1-x).sum())
    extra=[]
    if table is not None:
        strata,coarse,X=balance(x,table)
        if alt is not None: extras,xs,ax=balance(x,alt)
    for sgn,direction in directions:
        y=(code[ok]==sgn).astype(int)
        r=one2x2((x*y).sum(),((1-x)*y).sum(),(x*(1-y)).sum(),((1-x)*(1-y)).sum())
        z=dict(**core,direction=direction,n_hit=y.sum(),**r)
        if table is not None:
            z.update(stratified(x,y,strata))
            u=stratified(x,y,coarse)
            z.update(coarse_MH_OR=u['MH_OR'],coarse_p=u['exact_p'])
            cells=[r[q] for q in ['exposed_hits','unexposed_hits','exposed_else','unexposed_else']]
            u=hc_logit(X,y) if min(cells)>0 else dict(odds=np.nan,lcl=np.nan,ucl=np.nan,p=np.nan,converged=False)
            z['logit_screen']='empty_cell' if min(cells)==0 else ('sparse' if y.sum()<10*(X.shape[1]-1) or min(cells)<5 else 'regular')
            z.update(logit_OR=u['odds'],logit_low=u['lcl'],logit_high=u['ucl'],logit_p=u['p'],logit_ok=u['converged'],hits_per_slope=y.sum()/(X.shape[1]-1))
            if alt is not None:
                u=stratified(x,y,extras)
                z.update(diploid_MH_OR=u['MH_OR'],diploid_p=u['exact_p'],diploid_n=u['n_informative'])
        extra.append(z)
    return extra
def adjust(t,pgroups=['run']):
    total=[]
    for _,z in t.groupby(pgroups):
        for cutoff in [2,3,5]:
            w=z[(z.context!='CHH')|(z.delta_pp==cutoff)].copy()
            if len(w)!=48:raise ValueError((len(w),cutoff))
            w['CHH_family_pp']=cutoff
            for k in ['p','exact_p','coarse_p','logit_p','diploid_p']:
                if k not in w:continue
                y=bh(w[k].fillna(1))
                y[w[k].isna()]=np.nan;w[k.replace('p','q') if k=='p' else k[:-1]+'q']=y
            total.append(w)
    return pd.concat(total,ignore_index=True)
def run():
    all_rows=[];counts=[];ranges=[];continuous_stats=[];fixed_joint=[]
    for side in ['S','G']:
        ids=read(M/f'coordinates_{side}_promoter_2kb.tsv.gz').region_id
        full=pd.DataFrame(index=pd.Index(ids,name='region_id'))
        te=tagger(side).reindex(full.index).to_numpy()
        for ct in ['CG','CHG','CHH']:
            meta,n,s,m,p=per_gene_methyl(side,ct,'promoter_2kb')
            assert np.array_equal(meta.region_id,full.index)
            benchmark=((n>=10)&(s>=5)).all(1)
            ok=benchmark&np.isfinite(te)
            for compid,(a,b) in comp.items():
                dat=age(meta,n,s,m,p,side,a,b,ok)
                alt=age(meta,n,s,m,p,side,a,b,ok,True) if compid in ['WF','H4'] else None
                key=dict(origin=side,context=ct,contrast=compid)
                scores=te[ok].astype(int)
                if ct=='CHH':
                    for flag in [1,0]:
                        sub=scores==flag
                        ranges.append(dict(**key,TE=flag,N=sub.sum(),base_mean=dat[0][sub].mean(),base_med=np.median(dat[0][sub]),mean_difference=dat[1][sub].mean(),ref_calls_med=np.median(dat[2][sub]),ref_sites_med=np.median(dat[4][sub]),target_calls_med=np.median(dat[3][sub]),target_sites_med=np.median(dat[5][sub])))
                    for label,v in [('baseline',dat),('diploid',alt)]:
                        if v is not None:
                            for q in continuous(v,scores):continuous_stats.append(dict(**key,anchor=label,N=len(scores),**q))
                    if compid=='WF':
                        for j in range(3):
                            r=np.arange(6,9);idx=r[r!=6+j]
                            u=(p[ok][:,6+j],p[ok][:,9:12].mean(1)-p[ok][:,idx].mean(1),n[ok][:,idx].sum(1),n[ok][:,9:12].sum(1),s[ok][:,idx].sum(1),s[ok][:,9:12].sum(1))
                            for q in continuous(u,scores):continuous_stats.append(dict(**key,anchor='held_SG_'+str(16+j),N=len(scores),**q))
                for delt in ([2,3,5] if ct=='CHH' else [basecut[ct]]):
                    col=f'{ct}_{compid}_{delt:02d}'
                    calls=np.where(benchmark,0,-2).astype(np.int8)
                    hits=read(AUD/'DSS'/f'{side}_{ct}_promoter_2kb_{compid}_{delt:02d}.tsv')
                    loc=full.index.get_indexer(hits.region_id)
                    assert (loc>=0).all() and benchmark[loc].all()
                    calls[loc]=np.sign(hits.diff_target_minus_reference_pp).astype(np.int8)
                    full[col]=calls
                    up=(calls==1).sum()
                    dn=(calls==-1).sum()
                    if delt!=basecut[ct]:
                        std=full[f'{ct}_{compid}_02'].to_numpy()
                        assert (calls[abs(calls)==1]==std[abs(calls)==1]).all()
                    counts.append(dict(**key,delta_pp=delt,tested=benchmark.sum(),up=up,down=dn,p_binom=stats.binomtest(int(up),int(up+dn)).pvalue if up+dn else np.nan))
                    all_rows.extend(expanded('full',side,ct,compid,delt,calls,te,dat,alt))
        zg=full.loc[np.isfinite(te)].copy()
        zg['prox_TE']=te[np.isfinite(te)].astype(int)
        write(zg.reset_index(),METH/f'full_DSS_{side}_promoter_members.tsv.gz')
    adjusted=adjust(pd.DataFrame(all_rows))
    write(adjusted,METH/'TE_DSS_balanced_full.tsv')
    write(counts,METH/'DSS_promoter_calls.tsv')
    write(ranges,METH/'TE_baseline_and_coverage.tsv')
    write(continuous_stats,METH/'TE_continuous_splits.tsv')
    focus=adjusted.query("context=='CHH' and direction=='higher' and ((contrast=='WF' and origin=='G') or (contrast=='H4' and origin=='S'))")
    print(focus[['origin','contrast','delta_pp','eligible','n_hit','OR','q','MH_OR','exact_q','logit_OR','logit_q','diploid_MH_OR','diploid_q']].round(5).to_string(index=False))
    print(pd.DataFrame(counts).query("contrast=='WF' and context=='CHH'").to_string(index=False))
if __name__=='__main__':run()
