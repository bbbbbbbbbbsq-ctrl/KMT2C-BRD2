# Processed data

Paths are relative to `data/`. Files listed together within a row share the indicated directory.

| Panel | Files | Contents |
| --- | --- | --- |
| 1C | F1/1C.csv | KMT2C mutant line counts and LOF fractions by cancer type. |
| 1D | F1/1D.csv | TCGA KMT2C expression in FPKM by sample, cancer and tissue type. |
| 1E | F1/protein.csv | Normalized KMT2C protein abundance by model. The merged lineage and mutation table required by FIG1E.R is external. |
| 1F–H | F1/1F.tsv, 1G.tsv, 1H.tsv | Promoter methylation, mutation-stratified beta values and correlation statistics. The upstream script also requires probe-level data. |
| 3 | F3/CRC/ and F3/UCEC/ | Differential expression for TCGA and DepMap in MSI, MSS and pooled (All) strata. DepMap and TCGA CRC files contain nominal P < 0.05 rows only. TCGA UCEC files include nonsignificant results. Full unfiltered rankings are needed for enrichment. |
| 3 | F3/groups/ and F3/CRC.csv | Four TCGA input lists before matching to expression matrices, plus DepMap CRC model flags for MSI and LOF. The lists do not establish the final membership of all contrasts. |
| 4A–B | F4/4A.csv, 4B.csv | Standardized feature summaries for UCEC and CRC. |
| 4C–J, S3 (table) | F4/CRC_distributions.csv.gz, UCEC_distributions.csv.gz, panels.csv, CRC_flow.csv | Within each MSI and KMT2C group, values are sorted separately for each feature. Rows do not link features for the same patient. The other files map features to panels and summarize CRC inclusion. |
| 4K–L, S10 (table) | F4/Samstein.csv, MSK-CHORD.csv, cox.csv, logrank.csv | Individual event indicators, time ranks and covariates without patient identifiers, plus model definitions. Time ranks preserve ties for survival tests. They cannot reproduce plots in months. |
| 5H, 5K, S5B, S5I–J | F5/cells.csv, reference.csv, 5H.csv, 5K.csv, pooled.csv, genes.csv | Coded epithelial cell counts by specimen, DepMap reference IDs, CD8 scores and proportions, pooled sensitivity analysis and scoring genes. Patient IDs link specimens and MMR status. |
| 6A–C, S11 (table) | F6/CRC_GRETTA.csv.gz, UCEC_GRETTA.csv.gz, CRC_dependency.csv.gz, UCEC_dependency.csv.gz | Gene-level GRETTA interaction scores and dependency probability contrasts by cancer type. |
| 6, S11 (table) | F6/effects.csv.gz, models.csv, variants.csv | Gene effects, model groups, MSI status and variant classifications for sensitivity analyses. |
| 6G–H | F6/6G.csv, 6H.csv, CRC.csv | GDSC responses and cohort assignments. Panel G uses mutation-list membership. Panel H uses the CRC LOF and WT groups. |
| 7H | F7/RNA.xlsx | HCT116 si-BRD2 versus si-NC differential expression workbook, including sample FPKM, fold changes and reported p and q values. The heatmap shows a subset of genes from this comparison. |

## Additional inputs

The repository includes selected processed inputs. Other routines expect separately maintained files. The `tcga()` function reads the mutation summary in `data/F1/1A.csv` and clinical tables under `data/F2/`. The experimental analyses use colony, apoptosis, EdU and qPCR measurements that are outside this distribution. Reproducing the full Figure 9 analysis also requires the factorial assay tables under `data/F9/`.

## Supplementary Figure S7C

To run the colony formation comparison independently, supply a local CSV with these columns.

| Column | Meaning |
| --- | --- |
| `cell` | Cell line |
| `Group` | `si-NC` or `si-BRD2-1` |
| `observation` | Independent experiment identifier, unique within each cell line and group |
| `colonies` | Raw colony count before normalization |

The panel includes HCT116, HT-29, LS411N, RL95-2 and SW480 with three independent experiments per group per cell line. Confirm group identities against the experimental records before analysis. Unexpected treatment labels are rejected.

From the repository root, replace the example path with the path to your local file.

```sh
python -c "from analysis.experiments import s7c; s7c('path/to/S7C.csv')"
```

The default input path is `data/F7/S7C.csv`. The output `results/S7C.csv` gives the two raw means, their ratio (si-BRD2-1 divided by si-NC), the Welch t statistic (si-BRD2-1 minus si-NC), degrees of freedom and two-sided unadjusted P value for each cell line.

## Sources for additional inputs

The study used TCGA VarScan2 calls for mutation frequencies, the PanCancer Atlas via [cBioPortal](https://www.cbioportal.org/) for co-mutations, [UCSC Xena](https://xenabrowser.net/) for clinical and molecular annotations, and TCGA-CDR for survival. The original single-cell series are [GSE178341](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178341) for colorectal cancer and [GSE173682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173682) for the endometrial cancer subset. The Samstein and MSK-CHORD cohorts are available through cBioPortal.

Cell-line inputs include [DepMap Public 24Q4](https://depmap.org/portal/download/all/), CCLE proteomics and [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/). See Methods, Section 2.1, for cohort definitions and references. The source datasets require processing before use with scripts that expect project-specific tables. Some plotting routines require local annotation files such as `data/annotations/selection.csv` that are outside this distribution.
