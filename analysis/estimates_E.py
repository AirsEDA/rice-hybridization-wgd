"""Recalculate each of the 45 original and length-aware tests using plant components.
SS and GG are independent. Each hybrid observation is a within-plant S-minus-G contrast.
"""
from shared import *
EXP=W/'reference'
x=read(EXP/'Fig6A_DNA_72.tsv')
assert len(x)==72 and not x.duplicated(['model','context','barcode']).any()
assert x.groupby(['model','context','material']).size().eq(3).all()
rows=[]
for (model,ctx),a in x.groupby(['model','context']):
    for seg in ['upstream_2kb','body','downstream_2kb']:
        terms={k:a[a.material==k][seg].to_numpy() for k in ['SS','GG','SG','SSGG']}
        for kind,g,weights in [('parent_E','SS_minus_GG',{'SS':1,'GG':-1}),('F1_E','SG',{'SG':1}),('F1_E','SSGG',{'SSGG':1}),('F1_minus_parent_E','SG',{'SG':1,'SS':-1,'GG':1}),('F1_minus_parent_E','SSGG',{'SSGG':1,'SS':-1,'GG':1})]:
            mean=sum(terms[k].mean()*v for k,v in weights.items())
            var=np.array([terms[k].var(ddof=1)*v**2/len(terms[k]) for k,v in weights.items()])
            df=var.sum()**2/np.sum(var**2/2)
            se=var.sum()**.5;tp=2*stats.t.sf(abs(mean/se),df)
            dx=stats.t.ppf(.975,df)*se
            rows.append(dict(model=model,context=ctx,segment=seg,record_type=kind,material=g,effect_pp=mean,SE=se,df=df,p=tp,low=mean-dx,high=mean+dx))
z=pd.DataFrame(rows)
g=z.groupby(['model','record_type','material'])
assert g.size().eq(9).all()
z['q']=g.p.transform(bh)
write(z,AUD/'Fig6A_90_tests.tsv')
print(z.query("context=='CG' and record_type!='F1_minus_parent_E'")[['model','material','segment','effect_pp','p','q']].round(6).to_string(index=False))
print(z.query("context=='CG' and record_type=='F1_minus_parent_E' and model=='paired_length'")[['material','segment','effect_pp','q']].round(5).to_string(index=False))
