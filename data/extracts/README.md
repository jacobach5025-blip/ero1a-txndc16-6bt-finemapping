# Compact data extracts

**업데이트: 2026-12-26 13:52 KST** · Preprint v1.0.0

These files are the minimal regional extracts required for `scripts/reproduce_results.py` and
`scripts/make_figures.py`. Full genome-wide summary statistics and raw VCFs are **not** redistributed.

| File | Source | Content |
|---|---|---|
| `bromotryptophan_studies.json`, `bromotryptophan_associations.json` | GWAS Catalog REST v2 | 9 `EFO_0800099` studies + urine 6-BT curated associations |
| `loc_GCST90200201.tsv.gz` | GWAS Catalog FTP harmonised | CLSA 6-BT, chr14:52.0–53.0 Mb (152 KB) |
| `loc_GCST90264725.tsv.gz` | GWAS Catalog FTP harmonised | GCKD plasma 6-BT, chr14:52.38–52.72 Mb (19 KB) |
| `loc52_GCST90264725.tsv.gz` | GWAS Catalog FTP harmonised | GCKD plasma 6-BT, chr14:52.3–52.9 Mb (34 KB) |
| `loc52_GCST90264678.tsv.gz` | GWAS Catalog FTP harmonised | GCKD paired urine 5-BT, chr14:52.3–52.9 Mb (33 KB) |
| `loc_GCST90616200.tsv.gz` | GWAS Catalog FTP harmonised | Yang 2025 EUR 6-BT, chr14:52.0–53.0 Mb (31 KB) |
| `loc_GCST90607828.tsv.gz` | GWAS Catalog FTP harmonised | Yang 2025 African American 6-BT (23 KB) |
| `loc_GCST90203629.tsv.gz` | GWAS Catalog FTP harmonised | CLSA South Asian 6-BT (8.6 KB) |
| `key_variants_summary14.csv` | curated from the above + Ensembl | key variant summary table used as an index |
| `eqtl_part1.csv` | eQTL Catalogue r8 | INTERVAL whole blood + GTEx v10 key-variant eQTL |
| `eqtl_region_QTD001000.csv` | eQTL Catalogue r8 | INTERVAL whole blood ERO1A/TXNDC16, chr14:52.4–52.72 Mb |
| `metsim_manhattan_C100020414.json` | METSIM PheWeb | 6-BT Manhattan JSON including unbinned variants |
| `ot_study_crediblesets.json`, `ot_credibleset_details.json`, `ot_coloc.json` | Open Targets Platform GraphQL | credible sets, L2G, colocalisation |
| `ensembl_variants_pops.json`, `ensembl_variants_extra.json` | Ensembl REST | variant coordinates, gnomADg/1000G frequencies |
| `string_network.json` | STRING v12 API | four interaction records used in the text |
| `kg_chr14_52.38-52.72.npz` | 1000 Genomes 30× | ALT dosages for 8,266 variants × unrelated samples in the window |
| `unrel_sup.npy` | 1000 Genomes panel | superpopulation label for each column of the genotype matrix |

## Notes on 1000 Genomes LD

`kg_chr14_52.38-52.72.npz` stores ALT allele dosages (`-1` = missing). `scripts/reproduce_results.py`
aligns ALT dosage to the effect allele before calculating Pearson r. In the EUR subset (n = 525),
`rs117463339`–`rs145600547` r = 0.8677 (r² = 0.7529); Ensembl 1000 Genomes Phase 3 gives r² = 0.721.
The bootstrap 95% CI for r (0.761–0.943) is reported in the source analysis; exact limits vary slightly
with the random seed.

## Re-download

See the `Reproducing the results` section of the top-level `README.md` for REST/FTP endpoints and file
names. Full summary statistics are typically tens to hundreds of MB per study and are intentionally omitted.
