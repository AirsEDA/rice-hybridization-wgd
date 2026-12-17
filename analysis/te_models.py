"""Recompute the 504 local TE tests and 12 methylation-anchored RNA contrasts.
Input response coefficients and annotations are fixed at the original full-data fit.
"""
from shared import *
def refit(d,models,design='HC1'):
    y=d[['H','C','H_at_4x','W','W_in_F1','I']].to_numpy(float)
    u=[np.log1p(d['baseMean'])]
    if design=='HC1':
        u.append(d.length_covariate)
        if 'intron' in d.region.iloc[0]:u.append(np.log1p(d.region_bp))
    c=np.column_stack(u)
    c=(c-c.mean(0))/c.std(0)
    rows=[]
    for m in models:
        x=d[m].to_numpy(float)
        if m=='coverage':x=x*10.
        A=np.column_stack([np.ones(len(y)),c,x]);n,k=A.shape
        z=np.linalg.solve(A.T@A,A.T)
        estimate=z@y
        residual=y-A@estimate
        if design=='HC1':
            factor=n/(n-k);df=n-1
        else:
            factor=1;df=n-k
            residual=residual/(1-(A*z.T).sum(1))[:,None]
        se=np.sqrt(np.square(residual*z[-1][:,None]).sum(axis=0)*factor)
        p=2*stats.t.sf(abs(estimate[-1]/se),df)
        for j,contrast in enumerate(['H2','C','H4','WP','WF','I']):
            rows.append(dict(branch=d.unit.iloc[0],region=d.region.iloc[0],metric=m,n=n,context=contrast,study='Fig4' if design=='HC1' else 'Fig6F',beta=estimate[-1,j],se=se[j],p=p[j],ratio=2**estimate[-1,j]))
    return rows
def main():
    e=read(W/'inputs/TE_expression.tsv.gz')
    f=read(W/'inputs/TE_features.tsv.gz')
    te=read(W/'inputs/TE_annotated_RNA.tsv.gz',usecols=['unit','gene_id','prox_TE'])
    rows=[]
    x=f.merge(e,on=['unit','gene_id'],validate='many_to_one')
    for (u,r),d in x.groupby(['unit','region']):
        ms=['coverage','count_per_kb','has_TE']
        if 'intron' in r:ms+=['TE_count']
        rows.extend(refit(d,ms))
    y=te.merge(e,on=['unit','gene_id'],validate='one_to_one')
    y['has_TE']=y.prox_TE;y['region']='up_0_200'
    for u,d in y.groupby('unit'):
        rows.extend(refit(d,['has_TE'],'HC3'))
    result=pd.DataFrame(rows)
    result['q']=result.groupby('study').p.transform(bh)
    write(result,AUD/'TE_regressions.tsv')
    print('Computed',len(result),'tests')
if __name__=='__main__':main()
