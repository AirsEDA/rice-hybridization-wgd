"""Summarize matched-depth comparisons and read-level subsampling checks.
All variability across seeds is technical. A complete seed is the unit of the range.
"""
from shared import *
keys=['source','context','region','comparison','delta_pp']
def find_tsv(nm,optional=False):
    hits=list((W/'reference/read_subsampling').glob(nm))
    if not hits and optional:return None
    if not hits:raise FileNotFoundError(nm)
    if len(hits)>1:assert len({hashed(f) for f in hits})==1
    return read(hits[0])
def verify_dss(z,parent=False):
    assert not z.duplicated(keys+['seed']).any()
    expected=set(range(20261030,20261050))
    assert set(z.seed)==expected
    assert z.groupby(keys).size().eq(20).all()
    assert (z.full_tested-z.lost==z.shared_tested).all()
    assert (z.matched_tested-z.gained==z.shared_tested).all()
    assert (z.same_direction+z.reversed==z.overlap).all()
    assert (z.overlap<=z.shared_full_up+z.shared_full_down).all()
    assert (z.overlap<=z.shared_matched_up+z.shared_matched_down).all()
    if not parent:
        if 'full_hits_lost_by_coverage' in z:
            assert (z.original_full_up_on_shared+z.original_full_down_on_shared+z.full_hits_lost_by_coverage==z.full_up+z.full_down).all()
        chk=read(W/'reference/read_subsampling/native_160_comparisons.tsv')
        pair=z[z.seed==20261030].merge(chk,on=keys,validate='one_to_one')
        assert len(pair)==z.groupby(keys).ngroups
        for a,b in [('native_n','matched_tested'),('native_up','matched_up'),('native_down','matched_down')]:
            assert pair[a].eq(pair[b]).all(),(a,b)
    for d in [read(W/'DNA/full_DSS/full_promoter.tsv'),read(W/'reference/DSS_region_counts.tsv').rename(columns=dict(origin='source',contrast='comparison',n_tested='tested',n_higher='up',n_lower='down'))]:
        chk=z.merge(d,on=keys,validate='many_to_one')
        assert len(chk)>0
        for a,b in [('full_tested','tested'),('full_up','up'),('full_down','down')]:assert (chk[a]==chk[b]).all(),(a,b)
    print('DSS arm', 'parent' if parent else 'hybrid','n rows',len(z),'families',z.groupby(keys).ngroups,'different direction',z.reversed.sum())
def ranges(z,g,cols):
    agg=[]
    for key,v in z.groupby(g):
        row=dict(zip(g,key if isinstance(key,tuple) else [key]))
        row['replicates']=len(v)
        for c in cols:
            if c not in v:continue
            row[c+'_min']=v[c].min();row[c+'_med']=v[c].median();row[c+'_max']=v[c].max()
        agg.append(row)
    return pd.DataFrame(agg)
def sumdss(z,label):
    z=z.copy()
    for k in ['full','matched','shared_full','shared_matched']:
        tot=z[k+'_up']+z[k+'_down']
        z[k+'_p']=np.array([stats.binomtest(int(a),int(n)).pvalue if n>0 else np.nan for a,n in zip(z[k+'_up'],tot)])
    z['coverage_fraction']=z.shared_tested/z.full_tested
    z['recovered_common_fraction']=z.same_direction/(z.shared_full_up+z.shared_full_down).replace(0,np.nan)
    z['Jaccard']=z.overlap/(z.shared_matched_up+z.shared_matched_down+z.shared_full_up+z.shared_full_down-z.overlap).replace(0,np.nan)
    if 'original_overlap' in z:z['recovered_original_fraction']=z.original_overlap/(z.full_up+z.full_down).replace(0,np.nan)
    z['more_up']=z.matched_up>z.matched_down
    z['more_up_common']=z.shared_matched_up>z.shared_matched_down
    if len(z)==3200 and label=='hybrid':
        # Repeat the original 96-test direction family within each seed and threshold choice.
        grid=[]
        for threshold in [2,3,5]:
            v=z[(z.context!='CHH')|(z.delta_pp==threshold)].copy()
            assert (v.groupby('seed').size()==96).all()
            for k in ['full','matched','shared_full','shared_matched']:
                v[k+'_q']=v.groupby('seed')[k+'_p'].transform(bh)
            v['family_CHH_threshold']=threshold
            grid.append(v)
        data=pd.concat(grid,ignore_index=True)
        write(data,METH/'matched_direction_families.tsv.gz')
        z=data[(data.context=='CHH')|(data.family_CHH_threshold==2)].copy()
    write(z,METH/f'DSS_{label}_checks.tsv')
    nums=[c for c in z if c not in keys+['seed','more_up','more_up_common','family_CHH_threshold']]
    r=ranges(z,keys,nums)
    r=r.merge(z.groupby(keys)[['more_up','more_up_common']].sum().reset_index(),on=keys)
    write(r,METH/f'DSS_{label}_ranges.tsv')
    print(r.query("context=='CHH' and comparison==@focus and region=='promoter_2kb'",local_dict={'focus':'WF' if label=='hybrid' else 'WP'})[['source','delta_pp','matched_tested_med','matched_up_min','matched_up_med','matched_up_max','matched_down_min','matched_down_med','matched_down_max','same_direction_med','reversed_max','more_up']].to_string(index=False))
    return r
def cont(t,label):
    t=t.copy()
    for k,x,y in [('WF','SSGG','SG'),('WP','P4','P2')]:
        t[k]=t[x]-t[y]
        t[k+'_shared_full']=t[x+'_shared_full']-t[y+'_shared_full']
        t[k+'_error']=t[k]-t[k+'_shared_full']
    t=t[t.seed>0]
    g=['source','context','region','scenario']
    check=t.groupby(g).size()
    assert check.eq(20).all()
    m=t.query("context=='CHH' and scenario=='matched'")
    if label=='hybrid':
        assert len(m)==160
        print('Positive hybrid shifts',int((m.WF>0).sum()),'of',len(m))
    write(t,METH/f'{label}_region_effects.tsv')
    out=ranges(t,g,['n_tested','WF','WP','WF_shared_full','WP_shared_full','WF_error','WP_error'])
    write(out,METH/f'{label}_region_effects_ranges.tsv')
    print(out.query("context=='CHH' and scenario=='matched'")[['source','region','WF_min','WF_med','WF_max','WP_med']].round(4).to_string(index=0))
    return out
def run():
    for label in ['hybrid','parent']:
        d=find_tsv('DSS_'+label+'_per_seed.tsv',True)
        if d is None:
            d=find_tsv(label+'_CHH_promoter_DSS.tsv',True)
            if d is None:continue
            d=d.assign(context='CHH',region='promoter_2kb',comparison='WF' if label=='hybrid' else 'WP')
        verify_dss(d,parent=label=='parent')
        sumdss(d,label)
        x=find_tsv(label+'_trajectories.tsv',True)
        if x is not None:cont(x,label)
    tmp=find_tsv('hybrid_WF_Fig5D.tsv',True)
    if tmp is not None:
        t=tmp[tmp.seed>0].copy()
        t['prop']=t.n_up/t.n_tested
        r=ranges(t,['source','scenario','minimum_group_pct'],['n_tested','n_up','median_fold_back','mean_difference_pp','prop'])
        write(r,METH/'Fig5D_matched_shared_ranges.tsv')
        orig=read(W/'reference/read_subsampling/WF_CHH.tsv')
        z=orig[orig.seed>0].merge(t[t.scenario=='matched'],on=['source','minimum_group_pct','seed'],validate='one_to_one')
        assert len(z)==160
        for val in ['n_tested','n_up','median_fold_back']:equal_u(z[val+'_x'],z[val+'_y'],1e-5)
    print('Complete available checks')
if __name__=='__main__':run()
