"""Matched-depth promoter proximity tests, including backgrounds restricted to common DSS eligibility.
Use the original TE and RNA background. All seeds are technical checks only.
"""
from te_balance import *
def loadvec(folder,side):
    obj=json.loads((folder/'metadata.json').read_text(encoding='utf8'))
    u=obj[side];t,b,n=u['shape']
    x=np.frombuffer(lzma.decompress((folder/f'{side}.eligibility.xz').read_bytes()),dtype='u1')
    ok=np.unpackbits(x,count=3*t*n).reshape(3,n,t).transpose(2,0,1)
    calls=np.frombuffer(lzma.decompress((folder/f'{side}.calls.xz').read_bytes()),dtype='i1').reshape(n,b,t).transpose(2,1,0)
    z=np.where(np.repeat(ok,[4,4,12],axis=1),calls,np.int8(-2)).astype('i1')
    assert set(np.unique(z))=={-2,-1,0,1} and hashlib.sha256(z.tobytes()).hexdigest()==u['decoded_SHA256']
    coords=read(M/f'coordinates_{side}_promoter_2kb.tsv.gz')
    assert hashlib.sha256(('\n'.join(coords.region_id)+'\n').encode()).hexdigest()==u['BED_SHA256']
    return z,obj['seeds'],u['columns']
def build():
    counts=read(W/'reference/read_subsampling/DSS_hybrid_per_seed.tsv').query("region=='promoter_2kb'").set_index(['source','context','comparison','delta_pp','seed'])
    results=[];ach=[];cases=[]
    for side in 'SG':
        mat,seeds,cols=loadvec(W/'DNA/matched_DSS',side)
        full=decode_pack(W/'DNA/full_DSS',side)
        te=tagger(side).reindex(full.index).to_numpy()
        assert set(c for c in cols)==set(full.columns)
        for j,col in enumerate(cols):
            ctx,compid,delta=col.split('_');delta=int(delta)
            ref=full[col].to_numpy()
            for i,seed in enumerate(seeds):
                t=mat[i,j,:];c=counts.loc[side,ctx,compid,delta,seed]
                tested=(t!=-2);same=(ref!=-2)&tested
                assert tuple([int(tested.sum()),int((t>0).sum()),int((t==-1).sum()),int(same.sum())])==tuple(c[q] for q in ['matched_tested','matched_up','matched_down','shared_tested'])
                both=same&(abs(t)==1)&(abs(ref)==1)
                assert int(both.sum())==c.original_overlap and int((t[both]!=ref[both]).sum())==c.original_reversed
                for label,valid,calls in [('matched',tested,t),('restricted_full',same,ref),('shared_matched',same,t)]:
                    z=valid&np.isfinite(te);a1=te[z];vals=calls[z]
                    for num,dr in directions:
                        hit=vals==num
                        r=one2x2(int(a1[hit].sum()),int((1-a1[hit]).sum()),int(a1[~hit].sum()),int((1-a1[~hit]).sum()))
                        results.append(dict(run=seed,view=label,origin=side,context=ctx,contrast=compid,delta_pp=delta,direction=dr,eligible=int(z.sum()),n_hit=int(hit.sum()),**r))
                if ctx=='CHH' and compid=='WF':
                    m=(te==1)&same
                    ach.append(dict(origin=side,seed=seed,delta_pp=delta,original_higher_TE_common=int((m&(ref==1)).sum()),matched_higher_TE_common=int((m&(t==1)).sum()),shared_TE_higher=int((m&(ref==1)&(t==1)).sum()),shared_TE_opposite=int((m&(ref*t==-1)).sum())))
        # For WF the SG baseline does not change with SSGG subsampling. Repeat baseline-only stratification
        # on each seed's eligible set. Values for matched SSGG site-wise coverage are not used as SG controls.
        for ctx in ['CG','CHG','CHH']:
            meta,n,s,m,p=per_gene_methyl(side,ctx,'promoter_2kb')
            for cmpid,(a,b) in comp.items():
                col=f'{ctx}_{cmpid}_{basecut[ctx]:02d}'
                sl=slice(3*a,3*a+3)
                baseP=p[:,sl].mean(1)
                count=n[:,sl].sum(1);site=s[:,sl].astype(float).sum(1)
                for i,seed in enumerate([0]+seeds):
                    y=full[col].to_numpy() if i==0 else mat[i-1,cols.index(col)]
                    bg=(y!=-2)&np.isfinite(te)
                    assert np.isfinite(baseP[bg]).all()
                    gr=quintile(baseP[bg],10)*9+quintile(count[bg],3)*3+quintile(site[bg],3)
                    for code,dr in directions:
                        h=(y[bg]==code).astype(int)
                        ans=stratified(te[bg],h,gr)
                        cases.append(dict(seed=seed,origin=side,context=ctx,contrast=cmpid,delta_pp=basecut[ctx],direction=dr,n=bg.sum(),n_hit=h.sum(),**ans))
    z=adjust(pd.DataFrame(results),['run','view'])
    assert len(z)==20*3*48*3
    tab=write(z[z.view=='matched'],METH/'depth_TE_by_seed.tsv.gz')
    write(z[z.view!='matched'],METH/'depth_TE_on_common.tsv.gz')
    write(ach,METH/'DSS_overlap_annotated.tsv')
    c=pd.DataFrame(cases);c['q']=c.groupby('seed').exact_p.transform(lambda v:bh(v.fillna(1)))
    c.loc[c.exact_p.isna(),'q']=np.nan
    assert c.groupby('seed').size().eq(48).all()
    write(c,METH/'depth_TE_reference_only.tsv.gz')
    d=c[(c.seed>0)&(c.context=='CHH')&(c.direction=='higher')]
    print('baseline-only strata')
    print(d.groupby(['origin','contrast']).q.agg(['min','median','max',lambda t:(t<.05).sum()]).round(5).to_string())
    sr=[]
    for tags,r in z[z.context=='CHH'].groupby(['origin','view','contrast','delta_pp','direction']):
        assert len(r)==20
        row=dict(zip(['origin','view','contrast','delta_pp','direction'],tags));row.update(runs=len(r),q05=int((r.q<.05).sum()),over1=int((r.OR>1).sum()),finite_or=int(np.isfinite(r.OR).sum()))
        for k in ['eligible','n_hit','exposed_hits','OR','q']:
            vals=r[k].replace([np.inf,-np.inf],np.nan).dropna()
            row.update({k+'_min':vals.min(),k+'_med':vals.median(),k+'_max':vals.max()})
        sr.append(row)
    u=write(sr,METH/'depth_TE_summary.tsv')
    print(u.query("view=='matched' and direction=='higher' and ((origin=='G' and contrast=='WF') or (origin=='S' and contrast=='H4') or (origin=='S' and contrast=='WF'))")[['origin','contrast','delta_pp','n_hit_med','OR_min','OR_med','OR_max','q_min','q_med','q_max','q05','over1','finite_or']].round(4).to_string(index=0))
if __name__=='__main__':build()
