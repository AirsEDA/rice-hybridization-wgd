"""Convert exact matrix/region order to portable, tab-delimited DSS inputs.
All labels are internal to an assay. Do not join individual RNA and DNA codes by suffix.
"""
from shared import *
import argparse
def dump(side,ctx,reg):
    c,n,s,m,v=per_gene_methyl(side,ctx,reg)
    cols=read(M/'matrix_columns.tsv').query('origin==@side').sort_values('column_0based')
    assert c.region_id.is_unique and len(cols)==12
    z=c[['region_id']].copy()
    for f,mat in [('n',n),('m',m),('s',s)]:
        for j,key in enumerate(cols.barcode):
            assert np.isfinite(mat[:,j]).all()
            z[f+'_'+key]=mat[:,j].astype('int64')
    h=AUD/'DSS_input'
    h.mkdir(exist_ok=True)
    fn=h/f'{side}_{ctx}_{reg}.tsv.gz';write(z,fn)
    xx=read(fn)
    assert xx.equals(z)
    print(fn.name,len(xx))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--all',action='store_true',help='All 24 matrices. The default exports S and G CHH promoters only.')
    ar=p.parse_args()
    for side in ['S','G']:
        for ctx in ['CG','CHG','CHH'] if ar.all else ['CHH']:
            for reg in ['promoter_2kb','gene_body','te_long','win10kb'] if ar.all else ['promoter_2kb']:
                dump(side,ctx,reg)
