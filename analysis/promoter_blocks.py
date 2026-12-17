"""Post hoc spatial checks for existing CHH promoter calls (SSGG minus SG).
The existing fitted calls are kept fixed. No new p values and no chromosome/seed is a new plant.
Hold out each chromosome in turn, also hold out S04 and S11 together. To avoid counting
overlapping significant intervals multiple times, merge strictly overlapping intervals into
components on either strand. Preserve mixed-sign components as a separate category.
"""
from matched_te import loadvec
from te_balance import *
def components(z,code,keep):
    idx=np.flatnonzero(keep & (np.abs(code)==1))
    hits=sorted(zip(z.chr.to_numpy()[idx],z.start.to_numpy()[idx],z.end.to_numpy()[idx],code[idx]))
    a=[]
    for ch,st,en,sign in hits:
        if not a or a[-1][0]!=ch or st>=a[-1][1]:
            a.append([ch,en,int(sign),1])
        else:
            h=a[-1];h[1]=max(h[1],en);h[3]+=1
            if h[2]!=sign:h[2]=0
    assert len(idx)==sum(x[3] for x in a)
    return dict(higher_only_components=sum(v[2]==1 for v in a),
                lower_only_components=sum(v[2]==-1 for v in a),
                mixed_components=sum(v[2]==0 for v in a),max_cluster_n_calls=max([v[3] for v in a]+[0]))
def main():
    ps=[]
    stats=read(W/'reference/read_subsampling/DSS_hybrid_per_seed.tsv')
    stats=stats[(stats.region=='promoter_2kb') & (stats.context=='CHH') & (stats.comparison=='WF')]
    assert len(stats)==120
    for origin in 'SG':
        full=decode_pack(W/'DNA/full_DSS',origin)
        ar,seeds,cols=loadvec(W/'DNA/matched_DSS',origin)
        z=read(W/f'DNA/coordinates_{origin}_promoter_2kb.tsv.gz')
        assert full.index.equals(pd.Index(z.region_id)) and (z.end>z.start).all()
        chrom=z.chr.str[-2:].astype(int).to_numpy()
        assert set(chrom)==set(range(1,13))
        omit={'all':(),**{f'omit_{k:02d}':(k,) for k in range(1,13)}}
        if origin=='S':omit['omit_04_11']=(4,11)
        masks={k:~np.isin(chrom,t) for k,t in omit.items()}
        for pp in (2,3,5):
            col=f'CHH_WF_{pp:02d}'
            a=full[col].to_numpy()
            pack=[(0,a)]+[(seed,ar[k,cols.index(col)]) for k,seed in enumerate(seeds)]
            for seed,v in pack:
                source=stats[(stats.source==origin)&(stats.delta_pp==pp)]
                if seed:source=source[source.seed==seed]
                assert len(source)==(1 if seed else 20)
                pre='matched_' if seed else 'full_'
                for label,keep in masks.items():
                    n=(keep & (v!=-2)).sum()
                    u=(keep & (v==1)).sum();d=(keep & (v==-1)).sum()
                    if label=='all':
                        for key,val in zip(('tested','up','down'),(n,u,d)):assert (source[pre+key]==val).all()
                    comp=components(z,v,keep)
                    assert comp['higher_only_components']+comp['mixed_components']<=u
                    assert comp['lower_only_components']+comp['mixed_components']<=d
                    ps.append(dict(origin=origin,depth='matched' if seed else 'full',seed=seed,delta_pp=pp,
                                   set_name=label,n_tested=n,higher=u,lower=d,**comp))
    q=write(ps,METH/'promoter_spatial_checks.tsv.gz')
    assert len(q)==27*21*3
    q['view']=np.where(q.set_name.eq('all'),'all',np.where(q.set_name.eq('omit_04_11'),'omit_S04_S11','omit_single'))
    items=[]
    for k,m in q.groupby(['origin','depth','delta_pp','view']):
        a,b=m.higher_only_components,m.lower_only_components
        row=dict(zip(['origin','depth','delta_pp','view'],k))
        row.update(rows=len(m),seeds=m.seed.nunique() if k[1]=='matched' else 0,
                   rows_more_up=int((m.higher>m.lower).sum()),rows_more_up_components=int((a>b).sum()),
                   rows_more_up_all_mixed_as_down=int((a>b+m.mixed_components).sum()))
        for c in ['n_tested','higher','lower','higher_only_components','lower_only_components','mixed_components','max_cluster_n_calls']:
            row[c+'_min']=m[c].min();row[c+'_max']=m[c].max()
        items.append(row)
    result=write(items,METH/'promoter_spatial_ranges.tsv')
    print(result.query("depth=='matched'")[['origin','delta_pp','view','rows','rows_more_up','rows_more_up_components','rows_more_up_all_mixed_as_down','higher_min','higher_max','lower_min','lower_max','higher_only_components_min','lower_only_components_max']].to_string(index=False))
if __name__=='__main__':main()
