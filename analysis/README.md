# Analysis guide

Run commands in this directory in a fresh checkout. The scripts create working files in `DNA/`, `inputs/` and `results/`. Do not mix results from different input sets in one directory.

## Matrix-based analyses

Python 3.12 with NumPy, pandas and SciPy is used for count preparation and summary analyses. The R analyses use DESeq2 1.46.0, apeglm 1.28.0, tximport 1.34.0, emmeans 1.10.4, DSS 2.54.0 and bsseq 1.42.0 in R 4.4.x. Only the packages imported by each script are needed for that step.

```sh
python prepare_matrices.py
Rscript --vanilla gene_expression.R
python prepare_DSS.py --all
Rscript --vanilla run_regions.R
Rscript --vanilla hybrid_CHH.R
python thresholds.py
```

- `prepare_matrices.py` reads both compressed tables, reconstructs the sample metadata and checks region identifiers, dimensions, library assignments and count ranges. In its local DNA arrays the group order is diploid parent, autotetraploid parent, SG and SSGG. It restores reference-specific sample order using the barcode labels.
- `gene_expression.R` fits separate S and G gene-level models, writes the within-reference contrasts, and computes principal components from variance-stabilized counts. Check the numerator and denominator columns for contrast direction.
- `prepare_DSS.py --all` writes 24 input tables covering both reference genomes, three contexts and four region types. The default without `--all` prepares only the CHH promoter tables.
- `run_regions.R` fits fixed-region differential methylation tests. It applies the coverage filter before fitting. Effects are target minus reference in percentage points. H compares SG with the diploid parent, H4 compares SSGG with the autotetraploid parent, WP compares the two parental ploidies and WF compares SSGG with SG.
- `hybrid_CHH.R` restricts the CHH analysis to the six hybrids. `check_dss_order.R` checks count and sample order after data conversion.
- `thresholds.py` summarizes CHH under alternative inclusion thresholds. It also reports TE strata when proximal TE labels are available.

## Analyses with additional inputs

These scripts document the corresponding analysis steps. Their inputs beyond the two public matrices must be prepared separately.

| Scripts | Inputs and use |
| --- | --- |
| `pair_input.R`, `refit_bias.R`, `bias_checks.py` | Supply the feature IDs and exon-union lengths described in `pair_input.R` for the two-reference comparison. The scripts obtain both counts from the gene matrix, screen assignment errors and classify regulatory divergence. The CG regression also uses TE annotation coverage. |
| `gene_expression.R --pairs`, `rna_refit.R` | The same design is used for factorial models, total expression, and analyses omitting an SSSS library. The index 0 keeps all libraries and 1–3 omit the corresponding SSSS library. |
| `midparent_helpers.R`, `mp_original.R`, `mp_collect.R` | Use the total expression model checkpoints from `rna_refit.R`. Run two chunks per omission index before collecting the arithmetic midparent tests. |
| `te_models.py`, `te_balance.py` | Use gene-level TE annotations, expression effects and regional DSS calls. The regression inputs and column names are specified in the scripts. |
| `estimates_E.py`, `intervals.py` | Use plant-specific methylation profiles or analysis-set membership for the corresponding supplementary calculations. |
| `read_tools/`, `representation.py`, `matched_check.py`, `matched_te.py`, `promoter_blocks.py` | Use alignments, reference sequences, chromosome summaries or outputs from repeated depth matching. See [the read-level notes](read_tools/README.md). Repeated depth matches are technical checks. |

For example, after preparing the feature design, run the length-adjusted models with the following commands.

```sh
Rscript --vanilla refit_bias.R original length_project
python bias_checks.py
Rscript --vanilla gene_expression.R --pairs
Rscript --vanilla rna_refit.R 0
```

The RNA ratio models use G/S. The regional methylation contrasts and RNA expression ratios use separate sample keys.
