"""Exploratory precision check on the G/S shift, not an a priori equivalence endpoint.
The twofold margin echoes the paper's amplitude cut for single-background SBE only.
Use 1.5x and 1.25x bounds as additional sensitivity checks, always show all margins.
Apply BH across every fitted pair with a finite Wald estimate/SE and unfiltered p value,
before displaying any restricted subset. Intervals are marginal, not simultaneous.
"""
from shared import *
EXP=AUD
def ft(v,tag):return keyed(read(AUD/'fits'/f'{v}_{tag}.tsv.gz'))

base=ft('original_raw','delta')
a=keyed(read(W/'reference/analysis_set_membership.tsv.gz'))
fixed=a.index[a.DGS_total.eq(1)]
rows=[];ex=[]
for v in ['original_raw','original_length_project','original_length_fixed_factors','diploid_raw','diploid_length_project']:
    if not (AUD/'fits'/f'{v}_delta.tsv.gz').exists():continue
    d=ft(v,'delta')
    pre=(d.se>0)&np.isfinite(d.se)&np.isfinite(d.delta)&np.isfinite(d.p)
    t=d[pre].copy()
    assert np.isfinite(t.se).all()
    for margin in [2,1.5,1.25]:
        bd=np.log2(margin)
        z=(abs(t.delta)-bd)/t.se
        pv=stats.norm.cdf(z)
        qt=bh(pv)
        xt=t.delta+1.95996398454*t.se;xb=t.delta-1.95996398454*t.se
        t['interval_within']=(xb>-bd)&(xt<bd)
        t['interval_out']=(xt<-bd)|(xb>bd)
        t['ex_margin']=qt<.05
        if v=='original_raw':
            ex.append(pd.DataFrame(dict(pair_id=t.index,margin=margin,beta=t.delta.values,se=t.se.values,p_tost=pv,q_tost=qt,in_fig3f=t.index.isin(fixed),inside_95=t.interval_within.values)))
        for scope,cond in [('all_fit',np.ones(len(t),bool)),('Fig3F_common',t.index.isin(fixed)),('not_shifted_Fig3F',t.index.isin(fixed)&base.padj.reindex(t.index).ge(.05).to_numpy())]:
            e=t.loc[cond]
            rows.append(dict(scenario=v,margin=margin,scope=scope,n=len(e),n_multiplicity=len(t),CI95_inside=e.interval_within.sum(),CI95_outside=e.interval_out.sum(),CI95_inconclusive=(~(e.interval_within|e.interval_out)).sum(),TOST_q05=e.ex_margin.sum(),TOST_pct=100*e.ex_margin.mean(),calls_in_both=(e.ex_margin & e.padj.lt(.05)).sum()))
out=write(rows,EXP/'GS_shift_precision.tsv');write(pd.concat(ex),EXP/'GS_shift_TOST_exploratory.tsv.gz')
print(out.query("scenario=='original_raw'").round(2).to_string(index=False))
