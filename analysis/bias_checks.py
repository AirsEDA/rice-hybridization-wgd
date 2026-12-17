"""Recompute the common-fit sets, absolute-bias categories, threshold sweep, CG-retention and TE direction.
Run refit_bias.R for the selected methods before this script. Usage: python bias_checks.py
"""
from shared import *
import argparse
from te_balance import tagger
def load(v,n):return keyed(read(AUD/'fits'/f'{v}_{n}.tsv.gz'))
def st(x,p,k=1):
    return pd.Series(np.select([x.isna()|p.isna(),(p<.05)&(x>=k)&(x>0),(p<.05)&(x<=-k)&(x<0)],['missing','G','S'],default='N'),index=p.index)
def classify(d,k=1,t=0):
    p=st(d.parent_lfc,d.parent_padj,k);h=st(d.hybrid_lfc,d.hybrid_padj,k)
    P=p.isin(['G','S']);H=h.isin(['G','S']);T=(d.change_padj<.05)&(abs(d.change_lfc)>=t)
    ok=(p!='missing')&(h!='missing')&d.change_padj.notna()&d.change_lfc.notna()
    eq=np.sign(d.hybrid_lfc)==-np.sign(d.change_lfc)
    labels=np.select([~ok,~P&~H&~T,P&H&~T,P&~H&T,~P&H&T,P&H&T&eq,P&H&T&~eq],
                      ['missing','conserved','cis_only','trans_only','compensatory','cis_plus_trans','cis_x_trans'],default='ambiguous')
    return pd.Series(labels,index=d.index)
def get_cg():
    r={}
    for o in 'SG':
        c,n,s,m,x=per_gene_methyl(o,'CG','gene_body')
        r[o]=pd.Series(x[:,:3].mean(axis=1),index=c.region_id)
    return r
def main():
    results=[];cross=[];cutoffs=[];cg=[];te=[];allele=[]
    lookup=get_cg()
    order=[('N','N'),('S','S'),('G','G'),('S','N'),('G','N'),('N','S'),('N','G'),('S','G'),('G','S')]
    labels=['ambiguous','cis_only','trans_only','cis_plus_trans','cis_x_trans','compensatory','conserved']
    use_te=(W/'inputs/TE_annotated_RNA.tsv.gz').is_file()
    for f in sorted((AUD/'fits').glob('*_delta.tsv.gz')):
        v=f.name[:-len('_delta.tsv.gz')]
        a=load(v,'input')
        se={k:load(v,'single_'+k) for k in ['parents','SG','SSGG']}
        singles=pd.DataFrame({k:st(t.log2FC,t.padj) for k,t in se.items()})
        common=singles.loc[singles.isin(['S','G','N']).all(axis=1)]
        within=singles.loc[singles[['SG','SSGG']].isin(['S','G','N']).all(axis=1)]
        joint={k:load(v,'joint_'+k) for k in ['SG','SSGG']}
        L=pd.DataFrame({k:classify(t) for k,t in joint.items()}).dropna()
        L=L[(L!='missing').all(axis=1)]
        ix=common.index.intersection(L.index)
        delta=load(v,'delta')
        results.append(dict(scenario=v,Table2=len(common),joint=len(L),intersection=len(ix),dGS_tested=delta.padj.notna().sum(),dGS_q05=delta.padj.lt(.05).sum()))
        if use_te:
            a['prox_S']=a.NB_geneid.map(tagger('S'))
            a['prox_G']=a.WK21_geneid.map(tagger('G'))
        a['CG_difference']=abs(a.NB_geneid.map(lookup['S'])-a.WK21_geneid.map(lookup['G']))
        P=common.join(a[[c for c in ['prox_S','prox_G','CG_difference'] if c in a]]).dropna()
        P=P[P.parents!='N']
        for h in ['SG','SSGG']:
            for kk,tt in [(.9,0),(1,0),(1.1,0),(1,1)]:
                z=classify(joint[h].loc[L.index],kk,tt)
                cutoffs.append(dict(scenario=v,hybrid=h,PH_abs=kk,T_abs=tt,**z.value_counts().reindex(labels,fill_value=0).to_dict()))
            for idx,(x,y) in enumerate(order,1):
                matched=(common.loc[ix,'parents']==x)&(common.loc[ix,h]==y)
                cross.append(dict(scenario=v,hybrid=h,type=idx,parents=x,F1=y,**L.loc[ix[matched],h].value_counts().reindex(labels,fill_value=0).to_dict()))
            if use_te:
                fit=hc_logit(np.column_stack([np.ones(len(P)),np.log2(1+P.CG_difference)]),P.parents.eq(P[h]).astype(int))
                cg.append(dict(scenario=v,hybrid=h,**fit))
    if not results:
        raise ValueError('Run refit_bias.R first')
    write(results,AUD/'SBE_denominators_and_DGS.tsv')
    write(cross,AUD/'Table2_x_Fig3CD.tsv')
    write(cutoffs,AUD/'Fig3CD_thresholds.tsv')
    if use_te:
        write(cg,AUD/'Fig6C_logistic.tsv')
if __name__=='__main__':main()
