"""Contrast CHH filters without treating promoters as independent plants. Descriptive checks only."""
from shared import *
from te_balance import tagger
import itertools
grid=[];plant=[];effects=[];pairwise=[]
for side in ('S','G'):
  for region in ['promoter_2kb','gene_body','te_long','win10kb']:
    coord,n,s,m,v=per_gene_methyl(side,'CHH',region)
    keep=np.isfinite(v).all(axis=1)
    # In the main estimand each region has equal weight, after the per-plant aggregation.
    raw=v[keep];group=raw.reshape(-1,4,3).mean(axis=2)
    bcs=['S2-1','S2-2','S2-3','S4-1','S4-2','S4-3'] if side=='S' else ['G2-1','G2-2','G2-3','G4-1','G4-2','G4-3']
    bcs+=['barcode16','barcode17','barcode18','barcode13','barcode14','barcode15']
    if region=='promoter_2kb':
        for pop in ['all_measured','all_four','baseline_SG','independent_P2','both_hybrids']:
          for lim in ([0] if pop=='all_measured' else [1,1.5,2,3,5]):
            z=np.ones(len(group),bool)
            if pop=='all_four':z=(group>=lim).all(axis=1)
            if pop=='baseline_SG':z=group[:,2]>=lim
            if pop=='independent_P2':z=group[:,0]>=lim
            if pop=='both_hybrids':z=(group[:,2:]>=lim).all(axis=1)
            for contrast,a,b in [('WF',2,3),('WP',0,1),('H',0,2)]:
                if contrast!='WF' and pop not in ['all_four','all_measured']:continue
                x=group[z,a];y=group[z,b];ok=x>0;diff=y-x
                with np.errstate(divide='ignore',invalid='ignore'):
                    ratio=2**np.median(np.log2(y[ok]/x[ok]))
                grid.append(dict(origin=side,filter=pop,threshold=lim,contrast=contrast,n=len(x),zero_denom=(~ok).sum(),zero_num_with_positive_denom=((y==0)&ok).sum(),median_ratio=ratio,up=(diff>0).sum(),down=(diff<0).sum(),equal=(diff==0).sum(),percent_up_all=100*(diff>0).mean(),mean_diff_pp=diff.mean(),median_diff_pp=np.median(diff)))
    groups={'covered':np.ones(len(group),bool)}
    if region=='promoter_2kb':
        groups['all_four_1pct']=(group>=1).all(axis=1)
        if (W/'inputs/TE_annotated_RNA.tsv.gz').is_file():
            t=tagger(side).reindex(coord.region_id[keep]).to_numpy()
            for k in [0,1]:groups['TE'+str(k)]=t==k
    for name,use in groups.items():
        u=raw[use]
        for i,b in enumerate(bcs):
            plant.append(dict(origin=side,region=region,filter=name,library=b,n=len(u),mean_pct=np.mean(u[:,i]),median_pct=np.median(u[:,i])))
        if len(u)==0:raise ValueError('empty')
        parent=u.mean(0)
        for i,j in itertools.product(range(6,9),range(9,12)):
            pairwise.append(dict(origin=side,region=region,filter=name,SG=bcs[i],SSGG=bcs[j],difference_pp=parent[j]-parent[i]))
        for i,j in itertools.product([-1,6,7,8],[-1,9,10,11]):
            isg=[k for k in [6,7,8] if k!=i];issgg=[k for k in [9,10,11] if k!=j]
            a=u[:,isg].mean(1);b=u[:,issgg].mean(1)
            ok=(a>0)
            with np.errstate(divide='ignore',invalid='ignore'):
                rr=2**np.median(np.log2(b[ok]/a[ok]))
            effects.append(dict(origin=side,region=region,filter=name,omit_SG=bcs[i] if i!=-1 else 'none',omit_SSGG=bcs[j] if j!=-1 else 'none',n=len(a),mean_diff_pp=(b-a).mean(),median_diff_pp=np.median(b-a),percent_up_all=100*(b>a).mean(),zero_denom=(~ok).sum(),median_ratio=rr))
q=write(grid,METH/'CHH_selection.tsv')
write(plant,METH/'CHH_individual_means.tsv')
ef=write(effects,METH/'CHH_leave_hybrids.tsv')
pa=write(pairwise,METH/'CHH_cross_plant_pairs.tsv')
print('Written region and threshold summaries')
