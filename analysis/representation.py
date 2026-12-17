"""Descriptive read representation in both nuclear references, including off-source
alignments of nonhybrid libraries. No karyotypes or absolute copy numbers are inferred."""
from shared import *
def material():
    intro=read(W/'DNA/libraries.tsv')
    ch=read(W/'DNA/chromosome_full.tsv')
    assert len(intro)==18 and intro.barcode.nunique()==18
    assert sorted(intro.genotype.value_counts().tolist())==[3]*6
    assert len(ch)==432 and not ch.duplicated(['barcode','chrom']).any()
    assert set(ch.chrom)=={f'{prefix}{k:02d}' for prefix in ['chr','Chr'] for k in range(1,13)}
    assert ch.groupby('chrom').ref_bp.nunique().eq(1).all()
    ch=ch.merge(intro,on='barcode',validate='many_to_one')
    ch['source']=np.where(ch.chrom.str.startswith('chr'),'S','G')
    assert ((ch.breadth_ge1_bp<=ch.ref_bp)&(ch.breadth_ge1_bp>=ch.breadth_ge2_bp)&(ch.breadth_ge2_bp>=ch.breadth_ge5_bp)&(ch.breadth_ge5_bp>=ch.breadth_ge10_bp)).all()
    parts=ch.groupby(['barcode','source'])
    assert parts.size().eq(12).all()
    s=parts[['primary_reads','aligned_match_bp','ref_bp','breadth_ge1_bp','breadth_ge2_bp','breadth_ge5_bp']].sum().reset_index()
    for k,total in [('S',373245519),('G',343573322)]:assert (s.loc[s.source==k,'ref_bp']==total).all()
    s['depth']=s.aligned_match_bp/s.ref_bp
    s['share_aligned_bp_pct']=100*s.aligned_match_bp/s.groupby('barcode').aligned_match_bp.transform('sum')
    s['share_records_pct']=100*s.primary_reads/s.groupby('barcode').primary_reads.transform('sum')
    for k in [1,2,5]:s[f'breadth_{k}x_pct']=100*s[f'breadth_ge{k}_bp']/s.ref_bp
    for k in ['share_aligned_bp_pct','share_records_pct']:
        assert np.allclose(s.groupby('barcode')[k].sum(),100)
    raw=s.drop(columns=['source']).columns[1:]
    t=s.pivot(index='barcode',columns='source',values=raw).copy()
    t.columns=[side+'_'+col for col,side in t.columns]
    t=intro.merge(t.reset_index(),on='barcode',validate='one_to_one')
    isf=t.genotype.isin(['SG','SSGG'])
    t['S_over_G_depth_hybrids_only']=(t.S_depth/t.G_depth).where(isf)
    t['S_minus_G_breadth_1x_pp_hybrids_only']=(t.S_breadth_1x_pct-t.G_breadth_1x_pct).where(isf)
    nonS=t.genotype.isin(['GG','GGGG'])
    t['off_reference_aligned_bp_pct_nonhybrids_only']=t.G_share_aligned_bp_pct.where(~nonS,t.S_share_aligned_bp_pct).where(~isf)
    t['off_reference_breadth_1x_pct_nonhybrids_only']=t.G_breadth_1x_pct.where(~nonS,t.S_breadth_1x_pct).where(~isf)
    for col in t.columns:
        if col.endswith(('_bp','_reads')):t[col]=t[col].astype('int64')
    vg=ch.loc[[k in g for k,g in zip(ch.source,ch.genotype)]].copy()
    target=vg[vg.genotype.isin(['SG','SSGG'])].copy()
    by=target.groupby(['barcode','source'])
    x=target.aligned_match_bp/target.ref_bp
    target['r']=x/((by.aligned_match_bp.transform('sum')-target.aligned_match_bp)/(by.ref_bp.transform('sum')-target.ref_bp))
    target['rel']=2*target.r/(target.groupby(['genotype','chrom']).r.transform('sum')-target.r)
    assert len(target)==144
    limits=target.groupby('barcode').rel.agg(['min','max']).rename(columns={'min':'within_genotype_chr_min_hybrids_only','max':'within_genotype_chr_max_hybrids_only'})
    t=t.merge(limits,on='barcode',how='left',validate='one_to_one')
    write(t,AUD/'representation_all_18.tsv')
    write(t.groupby('genotype').agg(n=('barcode','size'),S_depth_mean=('S_depth','mean'),G_depth_mean=('G_depth','mean'),
          S_share_min=('S_share_aligned_bp_pct','min'),S_share_max=('S_share_aligned_bp_pct','max'),
          S_1x_min=('S_breadth_1x_pct','min'),S_1x_max=('S_breadth_1x_pct','max'),
          G_1x_min=('G_breadth_1x_pct','min'),G_1x_max=('G_breadth_1x_pct','max'),
          S_to_G_min=('S_over_G_depth_hybrids_only','min'),S_to_G_max=('S_over_G_depth_hybrids_only','max'),
          relative_chr_min=('within_genotype_chr_min_hybrids_only','min'),relative_chr_max=('within_genotype_chr_max_hybrids_only','max')).reset_index(),AUD/'representation_by_group.tsv')
    print('Verified both references in 18 libraries, including 144 expected hybrid chromosome profiles.')
    return t
if __name__=='__main__':material()
