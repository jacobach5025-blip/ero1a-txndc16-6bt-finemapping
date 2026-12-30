# ERO1A–TXNDC16 6-bromotryptophan fine-mapping (14q22.1) — open-science preprint package

[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data%20%26%20manuscript-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](scripts/requirements.txt)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0007--7658--6561-A6CE39.svg)](https://orcid.org/0009-0007-7658-6561)

**Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan: Conditional Regression, eQTL Colocalization, and Trans-Ancestry Design**

**Author:** Gilboda (@gilboda1), **Ph.D.** · **ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561) · **Version 1.1.0 · 업데이트: 2026-12-30 22:35 KST** · **Status:** computational preprint (not peer reviewed; no new wet-lab data)

**Builds on (prior work):** Gilboda (@gilboda1), *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292*, v1.3.0, Zenodo. **DOI: [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247)** · **Concept DOI:** [`10.5281/zenodo.25646246`](https://doi.org/10.5281/zenodo.25646246). The prior work established the ERFAD–ERp90 holoprotein context and the European LD between `ERO1A` `rs145600547` and `TXNDC16` `rs117463339`; this repository adds direct regional summary-statistic reanalysis, approximate conditional/stepwise regression, blood eQTL/coloc, L2G, gnomAD and trans-ancestry design.

**This record (v1.0.0 → v1.1.0):** v1.0.0 **DOI: [`10.5281/zenodo.25647942`](https://doi.org/10.5281/zenodo.25647942)** · **Concept DOI:** [`10.5281/zenodo.25647941`](https://doi.org/10.5281/zenodo.25647941) · **Zenodo record:** [`https://zenodo.org/records/25647942`](https://zenodo.org/records/25647942). **v1.1.0 (업데이트: 2026-12-30 22:35 KST)** is an errata/correction build on top of v1.0.0 and is the live GitHub `main` build (pushed 2026-12-30); its Zenodo version DOI is not yet minted, so the v1.0.0 Version DOI stays the archive identifier until v1.1.0 is archived on Zenodo.

> **Zenodo archive (v1.0.0).** This package is archived on Zenodo under version DOI [`10.5281/zenodo.25647942`](https://doi.org/10.5281/zenodo.25647942) (Concept DOI [`10.5281/zenodo.25647941`](https://doi.org/10.5281/zenodo.25647941), record [`https://zenodo.org/records/25647942`](https://zenodo.org/records/25647942)). `CITATION.cff` carries the same DOI.

---

## Errata / Version history

### v1.1.0 — 2026-12-30 22:35 KST (errata / correction build)

Six corrections, each verified against the primary records before editing (live Ensembl release 116, GRCh38.p14, MANE Select `ENST00000281741.9`, executed 2026-12-30; gnomAD v4 via Ensembl; PheWeb JSON; the repository's own `data/extracts/`), cross-referenced to **Paper 3 §3.2 (Table 1, nomenclature corrections)**. Each row states the exact **전 → 후 값** and whether the interpretive conclusion statement changed (**결론 변경 여부 (없음 / 있음)**). No association statistic, LD value or P value changed, and the overall hypothesis verdict (A > B ≫ C) is unchanged.

| # | Item | 전 → 후 값 (v1.0.0 → v1.1.0) | 결론 변경 여부 (없음 / 있음) | Basis |
|---|---|---|---|---|
| 1 | `rs141268117-G` (6-BT effect allele) | p.Thr186Ser (T/S) → **p.Thr186Pro** (T/P; codon Aca→Cca) | 없음 | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30** (live Ensembl VEP). The separate **A** allele (gnomAD exome 3 alleles, 2.1×10⁻⁶) is p.Thr186Ser (Aca→Tca) and is not the 6-BT signal allele. Paper 3 §3.2 Table 1. |
| 2 | `rs7155490-T` (common allele, 16.2 % NFE / 32.5 % EAS) | p.Glu486Ter (stop_gained) → **p.Glu486Lys** (Gaa→Aaa) | 없음 | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30** (live Ensembl VEP): T = missense E/K; the stop-gained allele is the separate ultra-rare **A** (gnomAD exome 9 alleles, 6.2×10⁻⁶). A 16–33 % allele cannot be a stop-gain. Paper 3 §3.2 Table 1. |
| 3 | Colocalisation H3 = 1.00 / H4 ≈ 0 (headline 4; MANUSCRIPT Table 6) | "supporting evidence for hypothesis A" → **distinct causal variants; non-informative for distinguishing direct coding causality** (consistent with, not proof of, hypothesis A); H3/H4 values unchanged | **있음** (coloc 해석; 전체 가설 A 우위 판정은 유지) | coloc.abf under a single-causal-variant prior (`results/coloc.csv`: H3 = 1.000, H4 = 5.9×10⁻⁸⁰ / 2.3×10⁻⁶⁷). |
| 4 | `z = +2.35` (P = 0.019, "sign reversal") headline | "sign reversal" headline → **conditional-z sign undetermined** across the EUR LD bootstrap CI (r 0.761–0.943, includes r = 0.809 where z = 0; z ranges ≈ −1.5 to +8.0); the residual never supports a same-direction independent ERO1A effect; z/P values unchanged | **있음** (해석·표현; 전체 판정은 유지) | `results/verified_numbers.json → conditional.sensitivity_r_zero_CLSA = 0.809`; `sensitivity_z_at_r_078 = −0.94`. |
| 5 | METSIM PheWeb β = −1.0 | unqualified β = −1.0 → β = −1.0 **with PheWeb display-rounding footnote** (rounded 1–2 decimals; `rs117463339`, `rs145600547`, `rs74520652` all read −1.0 although SEs 0.049 / 0.048 / 0.048 and P values differ) | 없음 | `data/extracts/metsim_manhattan_C100020414.json`. |
| 6 | Summary framing | implied a single causal variant (`rs117463339`) → **four independent signals at the TXNDC16 locus** in CLSA (`rs117463339`, `rs61744423`, `rs113569986`, `rs141268117`), not "`rs117463339` sole causal" | **있음** (요약 결론 표현; 전체 가설 A 우위 판정은 유지) | `results/verified_numbers.json → stepwise.CLSA`. |

Also updated in the same build: `scripts/reproduce_results.py` and `data/extracts/key_variants_summary14.csv` (variant annotations), `scripts/make_figures.py` and Figures 1–3 (labels T186P / E486K), `results/*` and `results/summary_tables.md` (regenerated), `MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `CITATION.cff`. No association statistic, LD value or P value changed; the overall hypothesis verdict is unchanged, while the interpretive statements in rows 3, 4 and 6 are explicitly corrected (flagged 있음). **Version history:** v1.0.0 (2026-12-26 13:52 KST, first public build); **v1.1.0 (2026-12-30 22:35 KST, this errata build)**.

---

## Headline findings

1. **The 14q22.1 plasma 6-BT peak is always `TXNDC16` in adequately powered European cohorts.** Lead `rs117463339` p.Ala180Gly: CLSA β = −0.902 (P = 7.9×10⁻⁸⁹); GCKD plasma β = −0.433 (P = 1.7×10⁻⁵⁸); METSIM β = −1.0† (P = 6.8×10⁻¹⁰⁰); Yang EUR P = 1.6×10⁻¹⁷; Feofanova P = 3×10⁻²¹; Hysi 5-BT P = 6×10⁻⁵⁸. No EAS 6-BT GWAS exists (GWAS Catalog `EFO_0800099` = 9 studies; EAS = 0).
2. **The `ERO1A` signal collapses after conditioning on `rs117463339`.** In CLSA, `rs145600547`: z = −16.17 → **+2.35** (P = 0.019); `rs74520652`: −16.47 → +2.35; `rs1570255`: −9.14 → −0.73. GCKD plasma `rs74520652`: −13.87 → +0.69. Yang EUR `rs145600547`: −6.24 → +2.44; reverse conditioning retains `rs117463339` (z = −11.97, P = 5.2×10⁻³³). **Caveat (v1.1.0):** the nominal positive conditional z is not a determined sign reversal — across the EUR LD bootstrap CI (r 0.761–0.943, which includes r = 0.809 where z = 0) the conditional z ranges from about −1.5 to +8.0; what holds across the range is that the residual **never supports a same-direction independent ERO1A effect**.
3. **Stepwise independent signals are all `TXNDC16`-side — four independent signals at the TXNDC16 locus.** CLSA: `rs117463339` (Ala180Gly) → `rs61744423` (Asp564Gly) → `rs113569986` (GPR137C intron; TXNDC16 eQTL lead) → `rs141268117` (Thr186Pro). GCKD: `rs117463339` → `rs61744423` → chr14:52,431,949. No `ERO1A` variant appears. These are four independent signals at the locus, not a single sole causal variant (`rs141268117` is rare, CLSA EAF 0.18 %).
4. **eQTLs split by gene.** INTERVAL blood: `rs117463339` / `rs145600547` / `rs74520652` are ERO1A eQTLs, not TXNDC16 eQTLs; the strongest ERO1A eQTL variant `rs4901294` is unrelated to 6-BT (CLSA P = 0.084); `rs113569986` is the TXNDC16 eQTL lead and a 6-BT signal. Colocalization: **H3 = 1.00 / H4 ≈ 0** for both genes → **distinct causal variants**; under the single-causal-variant prior coloc is **non-informative for distinguishing direct coding causality** from an LD shadow (consistent with, not proof of, hypothesis A).
5. **Gene prioritisation and interaction data agree.** Open Targets L2G for plasma 6-BT credible sets: TXNDC16 0.90–0.97; max ERO1A 0.057. STRING: TXNDC16–FOXRED2 0.989 (experimental 0.975) vs TXNDC16–ERO1A 0.402 (experimental 0.064).
6. **EAS is the natural experiment.** gnomAD v4 EAS frequencies: `rs117463339` 0.35%, `rs61744423` 0%, `rs141268117` 0%, `rs145600547` 2.33%. 1000G LD r² (`rs117463339`–`rs145600547`): **EUR 0.721–0.753** (Phase 3 / 30×; r bootstrap 95% CI 0.761–0.943) vs **EAS 0.098** (Phase 3) / 0.160 (30×).

† **METSIM PheWeb rounding.** PheWeb displays β rounded (1–2 decimals): `rs117463339`, `rs145600547` and `rs74520652` all show β = −1.0 although their SEs (0.049 / 0.048 / 0.048) and P values (6.8×10⁻¹⁰⁰ / 8.9×10⁻⁹⁶ / 8.5×10⁻⁹⁶) differ — the identical −1.0 is a rounding artefact, not an equal effect size.

**Verdict.** Hypothesis A (`TXNDC16` causal; `ERO1A` largely an LD shadow) is favoured; hypothesis B (independent ERO1A activity/H₂O₂ contribution) is not supported by available genetics but is **not excluded** by expression eQTLs; hypothesis C is near-refuted. Four independent signals at the `TXNDC16` locus are retained (not a single causal variant), the residual never supports a same-direction independent `ERO1A` effect, and the coloc result (H3 = 1.00) is non-informative on shared coding causality. See `MANUSCRIPT.md` §3.9.

**Explicit limitations.** No public EAS 6-BT GWAS; 1000G reference-panel LD approximation; GCKD/CLSA/METSIM individual genotypes unavailable; GCKD plasma/urine summary files have no indel; coloc single-causal-variant assumption; ERO1A enzyme activity cannot be excluded by eQTL alone; 3D chromatin contact (Hi-C/ABC/PCHi-C) not verified; pQTL not available; urine 6-BT has no summary statistics and an inconsistent analyte label (Metabolon COMP 53242).

---

## Repository contents

| Path | Content |
|---|---|
| [`MANUSCRIPT.md`](MANUSCRIPT.md) | English formal preprint (Abstract, Introduction, Methods, Results, Discussion, Limitations, Data & code, References) |
| [`MANUSCRIPT_KO.pdf`](MANUSCRIPT_KO.pdf) | Korean research-paper edition (A4, ReportLab/Noto Sans KR, 3 high-resolution figures, tables) — same PDF as `reports/2026-292-ERO1A-TXNDC16-6BT-미세매핑-분석논문.pdf` |
| [`figures/fig1_locus_comparison.png`](figures/fig1_locus_comparison.png) | Chr14:52.38–52.72 Mb CLSA + METSIM regional signals and gene track (300 dpi) |
| [`figures/fig2_conditional_collapse.png`](figures/fig2_conditional_collapse.png) | Conditional collapse, reverse conditioning, and stepwise 4-signal dissection (300 dpi) |
| [`figures/fig3_eqtl_coloc_and_eas.png`](figures/fig3_eqtl_coloc_and_eas.png) | INTERVAL eQTL, coloc H3/H4, gnomAD EAS/NFE/AFR frequencies, 1000G EUR vs EAS LD (300 dpi) |
| [`scripts/reproduce_results.py`](scripts/reproduce_results.py) | Rebuilds summary tables, conditional/stepwise results, LD, eQTL/coloc, gnomAD and `verified_numbers.json` from `data/extracts/` |
| [`scripts/make_figures.py`](scripts/make_figures.py) | Rebuilds Figures 1–3 (matplotlib, 300 dpi) |
| [`scripts/requirements.txt`](scripts/requirements.txt) | `numpy`, `matplotlib` (no pandas dependency) |
| [`results/verified_numbers.json`](results/verified_numbers.json) | Machine-readable key values |
| [`results/summary_tables.md`](results/summary_tables.md) | Curated result tables (Tables 1–11) |
| [`results/gwas_catalog_studies.csv`](results/gwas_catalog_studies.csv) | 9 EFO_0800099 studies + urine 6-BT/5-BT studies |
| [`results/ld_pairs.csv`](results/ld_pairs.csv) | 1000G 30× pairwise r / r² / n by superpopulation |
| [`results/conditional_results.csv`](results/conditional_results.csv) | Approximate conditional regression (forward and reverse) |
| [`results/stepwise_clsa.csv`](results/stepwise_clsa.csv), [`stepwise_gckd_plasma.csv`](results/stepwise_gckd_plasma.csv), [`stepwise_yang_eur.csv`](results/stepwise_yang_eur.csv) | Stepwise independent signals |
| [`results/eqtl_interval_key_variants.csv`](results/eqtl_interval_key_variants.csv), [`coloc.csv`](results/coloc.csv), [`gnomad_frequencies.csv`](results/gnomad_frequencies.csv), [`credible_sets_l2g.csv`](results/credible_sets_l2g.csv), [`string_interactions.csv`](results/string_interactions.csv) | Supporting verified tables |
| [`data/extracts/`](data/extracts/) | Compact regional extracts used for reproduction (≤ 1 Mb windows; 3.0 MB total) |
| [`CITATION.cff`](CITATION.cff) | Citation metadata (v1.0.0; DOI 10.5281/zenodo.25647942; prior-work DOI included) |
| [`LICENSE`](LICENSE), [`LICENSE-DATA`](LICENSE-DATA), [`NOTICE.md`](NOTICE.md) | MIT code; CC BY 4.0 manuscript/tables/figures; attribution and data-source notice |
| [`.gitignore`](.gitignore) | Excludes full summary-statistics archives, raw genotypes and caches |

**Not included on purpose:** full genome-wide GWAS summary statistics (hundreds of MB–GB), full 1000G VCFs, individual-level cohort genotypes, GTEx/eQTL Catalogue bulk downloads, and large API caches. Only compact regional slices needed to reproduce the reported 14q results are shipped.

---

## Reproducing the results

```bash
pip install -r scripts/requirements.txt   # numpy + matplotlib
python3 scripts/reproduce_results.py       # rebuilds results/*.csv, verified_numbers.json, summary_tables.md
python3 scripts/make_figures.py            # rebuilds figures/*.png at 300 dpi
```

The reproduction script uses only NumPy and the Python standard library. Full genome-wide statistics can be re-downloaded from:

- GWAS Catalog REST v2: `https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_trait=6-bromotryptophan measurement` (9 studies under `EFO_0800099`); regional slices from the harmonised FTP files (`GCST90200201`, `GCST90264725`, `GCST90264678`, `GCST90616200`, `GCST90607828`, `GCST90203629`).
- METSIM PheWeb: `https://pheweb.org/metsim-metab/api/manhattan/pheno/C100020414.json`.
- 1000 Genomes 30× high-coverage chr14 VCF: `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/` (plus `20130606_g1k_3202_samples_ped_population.txt`).
- eQTL Catalogue r8 parquet (INTERVAL `QTS000053/QTD001000`, GTEx v10 `QTS000015/QTD000356`): `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/`.
- Open Targets Platform GraphQL: `https://api.platform.opentargets.org/api/v4/graphql`.
- GTEx Portal API v2: `https://gtexportal.org/api/v2/association/singleTissueEqtl` (v8/v10).
- STRING v12: `https://string-db.org/api/json/network`.
- Ensembl REST: `https://rest.ensembl.org/variation/human/{rsid}` and `/ld/human/pairwise/...`.
- UCSC Genome API: `https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined`.

Coordinates are GRCh38. Effect alleles and other alleles follow the source analyses; see `results/summary_tables.md` for definitions.

---

## Citation

```bibtex
@misc{gilboda2026ero1atxndc16,
  author       = {Gilboda (@gilboda1)},
  title        = {Genetic Dissection of the 14q22.1 (TXNDC16--ERO1A) Locus for Human
                  6-Bromotryptophan: Conditional Regression, eQTL Colocalization,
                  and Trans-Ancestry Design},
  year         = {2026},
  month        = dec,
  version      = {1.1.0},
  note         = {Computational preprint; not peer reviewed. Builds on the prior
                  ERFAD--ERp90 holo audit, doi:10.5281/zenodo.25646247. v1.1.0 errata build;
                  v1.0.0 record DOI 10.5281/zenodo.25647942},
  doi          = {10.5281/zenodo.25647942}
}
```

**Version DOI:** [`10.5281/zenodo.25647942`](https://doi.org/10.5281/zenodo.25647942) (v1.0.0; v1.1.0 Zenodo DOI pending) · **Concept DOI:** [`10.5281/zenodo.25647941`](https://doi.org/10.5281/zenodo.25647941) · **Zenodo record:** [`https://zenodo.org/records/25647942`](https://zenodo.org/records/25647942). **Prior work DOI:** [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247) (v1.3.0) · **Concept DOI:** [`10.5281/zenodo.25646246`](https://doi.org/10.5281/zenodo.25646246).

**Author ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561)

---

## Licence and data attribution

- **Code (`scripts/`):** MIT — see [`LICENSE`](LICENSE).
- **Manuscript, tables, figures, derived results (`MANUSCRIPT.md`, `results/`, `figures/`):** CC BY 4.0 — see [`LICENSE-DATA`](LICENSE-DATA).
- **Source data:** GWAS Catalog, 1000 Genomes Project, eQTL Catalogue/INTERVAL, GTEx, Open Targets Platform, gnomAD, STRING, Ensembl, UniProt, UCSC/ENCODE and Europe PMC; see [`NOTICE.md`](NOTICE.md) for attribution and terms. No individual-level genotype data are redistributed.

---

## 국문 요약

**「14q22.1(TXNDC16–ERO1A) 6-브로모트립토판 유전신호의 미세해부: 조건부 회귀·eQTL 공동위치·범인종 설계」** — Gilboda (@gilboda1), **Ph.D.** · ORCID 0009-0007-7658-6561 · v1.1.0 · **업데이트: 2026-12-30 22:35 KST** · 제2편 공식 DOI **`10.5281/zenodo.25647942`**(v1.0.0; Concept `10.5281/zenodo.25647941`, Zenodo record `https://zenodo.org/records/25647942`; v1.1.0 정정 빌드 — Zenodo 버전 DOI는 아직 발급 전) · 제1편 공식 DOI **`10.5281/zenodo.25646247`**(v1.3.0, Concept `10.5281/zenodo.25646246`)의 후속 독립 프리프린트.

### 핵심 결론

1. **14q 혈장 6-BT 신호는 언제나 TXNDC16이 리드한다.** `rs117463339`(Ala180Gly): CLSA β=−0.902(P=7.9×10⁻⁸⁹), GCKD 혈장 β=−0.433(P=1.7×10⁻⁵⁸), METSIM β=−1.0†(P=6.8×10⁻¹⁰⁰, PheWeb 반올림값), Yang EUR P=1.6×10⁻¹⁷.
2. **ERO1A 신호는 `rs117463339` 조건부 보정 후 붕괴한다.** CLSA `rs145600547` z=−16.17→**+2.35**(P=0.019), `rs74520652` −16.47→+2.35, `rs1570255` −9.14→−0.73; 역조건부 `rs117463339` z=−11.97(P=5.2×10⁻³³) 생존. **주의(v1.1.0):** 조건부 z의 부호는 EUR LD 부트스트랩 CI(r 0.761–0.943; r=0.809에서 z=0) 안에서 −1.5~+8.0으로 미결정이며, 잔차는 동일 방향의 독립 ERO1A 효과를 지지하지 않는다.
3. **Stepwise 독립신호 4개는 모두 TXNDC16 쪽 — TXNDC16 좌위의 독립신호이며 단일 인과 변이는 아니다.** `rs117463339` → `rs61744423` → `rs113569986` → `rs141268117`(Thr186Pro; CLSA EAF 0.18%). ERO1A 변이는 어느 단계에도 진입하지 않는다.
4. **eQTL 방향 분리.** INTERVAL 전혈에서 6-BT 리드 변이들은 ERO1A eQTL이지만, ERO1A eQTL 1차 변이 `rs4901294`는 6-BT와 무관(CLSA P=0.084). `rs113569986`은 TXNDC16 eQTL 리드이자 독립 6-BT 신호. coloc은 두 유전자 모두 **H3=1.00 / H4≈0** — 별개 인과 변이를 뜻하며, 단일 인과 변이 가정 아래 직접 코딩 인과성을 가리는 데는 정보가 없다(일관적일 뿐 증거 아님).
5. **L2G·상호작용.** Open Targets 혈장 6-BT credible set L2G는 TXNDC16 0.90–0.97(ERO1A 최고 0.057). STRING TXNDC16–FOXRED2 0.989(실험 0.975) vs TXNDC16–ERO1A 0.402(실험 0.064).
6. **EAS가 자연실험.** gnomAD v4 EAS에서 `rs117463339` 0.35%, `rs61744423`·`rs141268117` 0%, `rs145600547` 2.33%; 1000G LD r² EUR 0.721–0.753 vs EAS 0.098. 공개 EAS 6-BT GWAS는 0건(`[미확인=부재 확인]`).

† **METSIM PheWeb 반올림.** PheWeb β는 1–2자리로 반올림 표시되어 `rs117463339`·`rs145600547`·`rs74520652`가 모두 β=−1.0으로 보이지만 SE(0.049/0.048/0.048)와 P값은 다르다 — 동일한 −1.0은 반올림 때문이다.

### 정직한 한계

- 1000G EUR LD 근사 오차(r 95% CI 0.761–0.943) — in-sample 조건부 회귀 필요.
- GCKD/CLSA/METSIM 개별 유전형 비공개; GCKD 혈장·소변 요약통계는 SNP-only(인델 없음).
- `ERO1A` 효소 활성/H₂O₂ 자체 기여는 발현 eQTL만으로 배제 불가.
- 3D 염색질 접촉(Hi-C/ABC/PCHi-C) `[미확인]`; pQTL credible set 없음.
- 공개 EAS 6-BT GWAS 0건; 아프리카계는 최대 417명으로 검정력 ≈ 0.
- 요 6-BT(GCST010559)는 요약통계 없음·화합물 라벨(COMP 53242) 불일치.

### 판정

**가설 A(TXNDC16 인과, ERO1A는 LD 그림자) 지지 > 가설 B(독립 ERO1A 활성 기여)는 유전학적 근거 없음·배제는 불가 ≫ 가설 C(ERO1A 주 인과) 기각에 가까움.** 자세한 표·그림·참고문헌은 `MANUSCRIPT.md`와 `MANUSCRIPT_KO.pdf`, 재현 명령은 위 §Reproducing the results 참조.
