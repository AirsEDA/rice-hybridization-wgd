# Expression and DNA methylation in rice hybrids

Analysis scripts and two processed matrices for **Transcriptional and epigenetic signatures of interspecific hybridization and whole-genome duplication in Asian and African rice**.

**Manuscript authors**  
Hongrui Mu, Tomoyuki Furuta, Kazunari Kashihara, Wongsakorn Wongla, Takashi Okamoto, Koichiro Ushijima, Yuji Kishima and Toshio Yamamoto

**Archive creator**  
Hongrui Mu, Institute of Plant Science and Resources, Okayama University, Japan

The study compares Asian rice (*Oryza sativa* cv. Nipponbare, S), African rice (*O. glaberrima* accession WK21, G), their autotetraploids and their diploid and tetraploid F₁ hybrids. Each of the six groups comprises three plants. Sequencing reads are registered in DDBJ under [PRJDB46254](https://ddbj.nig.ac.jp/resource/bioproject/PRJDB46254).

## Files

| File | Contents |
| --- | --- |
| [gene_expression.tsv.gz](data/gene_expression.tsv.gz) | RNA-seq fragment counts for 155,046 gene features across 18 libraries |
| [DNA_methylation.tsv.gz](data/DNA_methylation.tsv.gz) | Modified calls, valid calls and covered sites for 401,419 region entries in each of three sequence contexts |
| [analysis](analysis/) | Python, R and C++ analysis scripts and [instructions](analysis/README.md) |

Both matrices are gzip-compressed, tab-separated text with a header. Download the full release or clone the repository. Run the following from its root with Python 3.12, NumPy and pandas to unpack the matrices into local working files.

```sh
cd analysis
python prepare_matrices.py
```

The [analysis guide](analysis/README.md) distinguishes the analyses that run from these matrices from those that require additional annotations, fitted quantities or alignments.

## Sample key

| Group | RNA-seq columns | DNA columns |
| --- | --- | --- |
| Nipponbare, diploid (SS) | SS-1, SS-2, SS-3 | barcode01–03 |
| Nipponbare, autotetraploid (SSSS) | SSSS-1, SSSS-2, SSSS-3 | barcode04–06 |
| WK21, diploid (GG) | GG-1, GG-2, GG-3 | barcode07–09 |
| WK21, autotetraploid (GGGG) | GGGG-1, GGGG-2, GGGG-3 | barcode10–12 |
| Diploid hybrid (SG) | F1-16, F1-21, F1-3 | barcode16–18 |
| Tetraploid hybrid (SSGG) | F1-19, F1-23, F1-26 | barcode13–15 |

RNA and DNA libraries were numbered independently. The table identifies groups only. Column order does not establish individual matches across assays.

## Reading the matrices

The first column of the expression matrix, `Geneid`, identifies the counted feature. The other 18 columns contain integer counts before normalization. The matrix retains the full set of features before analysis-specific filtering.

Each row of the DNA matrix refers to one region on one reference genome in one of the CG, CHG and CHH contexts. The first eight columns give the reference (`origin`), sequence context, chromosome, start, end, region ID, region type and strand. Coordinates are zero-based, with an exclusive end. Region types are 2-kb upstream promoters, gene bodies, long transposable elements (at least 1 kb) and 10-kb genomic windows.

For each DNA library, the suffixes `_m`, `_n` and `_s` denote modified calls, valid calls and covered sites, respectively. Methylation percentage is `100 × m / n` when `n > 0`. A zero denominator gives no estimate. `NA` means that a sample does not contribute to that reference-specific matrix. For each reference, the 12 relevant libraries comprise the corresponding diploids, autotetraploids and both groups of hybrids. The two reference-specific contributions of a hybrid library come from the same plant.

## Reuse

The analysis code is distributed under the [MIT License](LICENSE). The two matrices in `data/` are distributed under [CC BY 4.0](DATA_LICENSE.md). Please cite the archived version used in your analysis and the associated study.
