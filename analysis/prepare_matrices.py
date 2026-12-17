"""Read the two public matrices and restore local input layouts for the analysis scripts."""
import argparse
import gzip
import re
import shutil
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / "data"
REGIONS = ("promoter_2kb", "gene_body", "te_long", "win10kb")
CONTEXTS = ("CG", "CHG", "CHH")
RNA_GROUPS = {
    "F1_2X": ["F1-16", "F1-21", "F1-3"],
    "F1_4X": ["F1-19", "F1-23", "F1-26"],
    **{g: [f"{g}-{i}" for i in range(1, 4)] for g in ("SS","SSSS","GG","GGGG")}
}
DNA_GROUPS = ("SS", "SSSS", "GG", "GGGG", "SSGG", "SG")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def write_frame(df, path):
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")


def prepare_rna(work):
    folder = work / "inputs" / "matrices"
    folder.mkdir(exist_ok=True, parents=True)
    with gzip.open(DATA / "gene_expression.tsv.gz", "rb") as src, \
            (folder / "counts_gene_newUTR.tsv").open("wb") as dest:
        shutil.copyfileobj(src, dest)
    counts = pd.read_csv(folder / "counts_gene_newUTR.tsv", sep="\t")
    groups = {sample: g for g, samples in RNA_GROUPS.items() for sample in samples}
    require(set(counts.columns) == set(groups) | {"Geneid"}, "Unexpected RNA sample IDs")
    require(counts.Geneid.is_unique and len(counts)==155046, "Unexpected RNA row IDs")
    meta = []
    for sample in counts.columns[1:]:
        g = groups[sample]
        meta.append((sample, g, "hybrid" if g.startswith("F1") else "parent",
                     2 if g in ("SS", "GG", "F1_2X") else 4, 0 if sample in ("F1-16", "GGGG-2", "GGGG-3") else 1))
    write_frame(pd.DataFrame(meta, columns=["sample","group","context","ploidy","lane"]), work / "inputs" / "samples.tsv")
    def location(gene):
        s = re.match(r"(?:LOC_)?Os(0[1-9]|1[012])g", gene)
        g = re.match(r"Ogla-WK21_(0[1-9]|1[012])G", gene)
        if s:
            return gene, "chr"+s[1], "S"
        if g:
            return gene, "Chr"+g[1], "G"
        return gene, "", "other_or_ambiguous"
    labels = pd.DataFrame([location(k) for k in counts.Geneid],columns=["gene","chromosome","source"])
    write_frame(labels,work/"inputs"/"gene_annotation.tsv")
    print(f"RNA  {len(counts):,} rows, {len(meta)} libraries", flush=True)


def prepare_dna(work):
    folder = work / "DNA"
    folder.mkdir(exist_ok=True,parents=True)
    bcs = [f"barcode{i:02}" for i in range(1,19)]
    groups = {b: DNA_GROUPS[i//3] for i,b in enumerate(bcs)}
    libraries = [(b, f"{groups[b]}-{i%3+1}",groups[b]) for i,b in enumerate(bcs)]
    write_frame(pd.DataFrame(libraries, columns=["barcode","assay_label","genotype"]),folder/"libraries.tsv")
    order = {}
    columns = []
    for side in ("S","G"):
        order[side] = [b for group in (side*2,side*4,"SG","SSGG") for b in bcs if groups[b]==group]
        columns.extend((side,i,b,groups[b]) for i,b in enumerate(order[side]))
    write_frame(pd.DataFrame(columns, columns=["origin","column_0based","barcode","group"]),folder/"matrix_columns.tsv")
    fields = ["chr","start","end","region_id","region_type","strand"]
    totals = 0
    # Rows are ordered by reference, sequence context and region class.
    sizes = {"S":(54404,54404,39052,37331), "G":(78556,78556,24753,34363)}
    with pd.read_csv(DATA/"DNA_methylation.tsv.gz",sep="\t",iterator=True) as reader:
        for side in ("S","G"):
            for ctx in CONTEXTS:
                bundle = {}
                for region,size in zip(REGIONS, sizes[side]):
                    block = reader.get_chunk(size)
                    require(len(block)==size and (block.origin==side).all() and
                            (block.context==ctx).all() and (block.region_type==region).all(),
                            f"Unexpected block {side} {ctx} {region}")
                    coord=block[fields].reset_index(drop=True)
                    path=folder/f"coordinates_{side}_{region}.tsv.gz"
                    if ctx=="CG":
                        write_frame(coord,path)
                    else:
                        require(coord.equals(pd.read_csv(path,sep="\t")), "Inconsistent regional coordinates")
                    for field in ("m","n","s"):
                        skip=[b+"_"+field for b in bcs if b not in order[side]]
                        require(block[skip].isna().all().all(),"Unexpected reference assignment")
                        arr=block[[b+"_"+field for b in order[side]]].to_numpy()
                        require(arr.dtype.kind in "iu" and np.all(arr>=0),"Invalid counts")
                        bundle[region+"_"+field]=arr.astype("int64",copy=True)
                    require(np.all(bundle[region+"_m"]<=bundle[region+"_n"]), "Invalid denominator")
                    totals+=size
                np.savez(folder/f"{side}_{ctx}.npz",**bundle)
                print(side,ctx,"OK",flush=True)
        require(next(reader,None) is None,"Unexpected extra rows")
    print(f"DNA  {totals:,} region-context rows, {len(bcs)} libraries")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=ROOT,help="Working directory for derived inputs")
    args=parser.parse_args()
    prepare_rna(args.out)
    prepare_dna(args.out)
