# Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan: Conditional Regression, eQTL Colocalization, and Trans-Ancestry Design

**Author:** Gilboda (@gilboda1), Ph.D.  
**Affiliation:** Independent researcher (open-science computational study)  
**Version:** 1.1.0 · **업데이트: 2026-12-30 22:35 KST**  
**Preprint status:** Not peer reviewed; computational reanalysis of public data, no new wet-lab experiments  
**Prior work:** Gilboda (@gilboda1). *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292*, v1.3.0, Zenodo. **DOI: 10.5281/zenodo.25646247** (Concept DOI: 10.5281/zenodo.25646246)  
**Repository package:** `publish/ero1a-txndc16-6bt-finemapping/` · **Licence:** manuscript, tables and figures CC BY 4.0; code MIT

> **Errata — v1.1.0 (업데이트: 2026-12-30 22:35 KST).** Correction build on v1.0.0 (six corrections, full table in §8 Errata and version history; cross-referenced to Paper 3 §3.2 Table 1): (1) `rs141268117-G` = **p.Thr186Pro**, not Thr186Ser (Ensembl release 116 · MANE Select `ENST00000281741.9` · dated 2026-12-30) (the ultra-rare A allele, gnomAD exome 3 alleles, 2.1×10⁻⁶, is p.Thr186Ser); (2) `rs7155490-T` (16.2 % NFE / 32.5 % EAS) = **p.Glu486Lys**, not Glu486Ter (the ultra-rare A allele, 9 alleles, 6.2×10⁻⁶, is p.Glu486Ter); (3) coloc H3 = 1.00 / H4 ≈ 0 reframed as **distinct causal variants; non-informative for distinguishing direct coding causality** (consistent with, not proof of, hypothesis A); (4) the `z = +2.35` sign-reversal headline softened — the conditional-z sign is **undetermined** across the EUR LD CI (0.761–0.943 includes r = 0.809 where z = 0); the residual never supports a same-direction independent ERO1A effect; (5) **METSIM PheWeb rounding footnote** added for β = −1.0; (6) summary framed as **four independent signals at the TXNDC16 locus**, not a single causal variant. No association statistic, LD value or P value changed; the overall hypothesis verdict is unchanged, while the interpretive statements in rows 3, 4 and 6 are explicitly corrected (flagged 있음).

---

## Abstract

**Background.** Plasma 6-bromotryptophan (6-BT) is a reproducible human metabolome GWAS signal at 14q22.1. The peak sits between `TXNDC16` (encoding ERp90, a thioredoxin-like ER protein) and `ERO1A` (encoding Ero1α, an ER oxidoreductase that generates H₂O₂). A previous urine 6-BT study nominated the `ERO1A` intronic indel `rs145600547`, whereas plasma studies consistently reported `TXNDC16` missense variants, led by `rs117463339` p.Ala180Gly. We asked whether the `ERO1A` signal is an independent effect or a linkage-disequilibrium (LD) shadow of `TXNDC16`.

**Methods.** We surveyed all GWAS Catalog studies mapped to 6-bromotryptophan measurement (`EFO_0800099`) and additional urine studies; directly reanalysed regional summary statistics from CLSA (N = 8,214), GCKD plasma (N = 4,956), Yang 2025 European (N = 2,392) and METSIM PheWeb (n ≈ 6,135); estimated LD from 1000 Genomes 30× high-coverage genotypes and 1000 Genomes Phase 3; performed approximate conditional and stepwise regression; integrated INTERVAL whole-blood eQTL, GTEx v10, `coloc.abf`, Open Targets credible-set L2G, STRING v12 and literature.

**Results.** Across European plasma cohorts the lead variant was consistently `rs117463339` (`TXNDC16` Ala180Gly): CLSA β = −0.902 (P = 7.9×10⁻⁸⁹), GCKD plasma β = −0.433 (P = 1.7×10⁻⁵⁸), METSIM β = −1.0 (P = 6.8×10⁻¹⁰⁰; PheWeb-rounded, Table 2 footnote b). In CLSA, conditioning on `rs117463339` collapsed the `ERO1A` indel signal from z = −16.17 to z = +2.35 (P = 0.019; the conditional-z sign is undetermined across the EUR LD CI 0.761–0.943, which includes r = 0.809 where z = 0), `rs74520652` from z = −16.47 to +2.35, and `rs1570255` from z = −9.14 to −0.73; the same pattern held in GCKD and Yang EUR. Conversely, `rs117463339` survived conditioning on `rs145600547` (z = −11.97, P = 5.2×10⁻³³). Stepwise conditioning retained four independent signals in CLSA, all on the `TXNDC16` side (`rs117463339`, `rs61744423`, `rs113569986`, `rs141268117` p.Thr186Pro) — four independent signals at the TXNDC16 locus rather than a single sole causal variant; no `ERO1A` variant entered. The strongest blood `ERO1A` eQTL variant (`rs4901294`) was unrelated to 6-BT (CLSA P = 0.084), whereas the `TXNDC16` eQTL lead `rs113569986` was itself a 6-BT signal. Colocalisation gave H3 = 1.00 and H4 ≈ 0 for both genes — i.e. distinct causal variants; under its single-causal-variant prior coloc is non-informative for distinguishing direct coding causality (consistent with, not proof of, hypothesis A). Open Targets L2G assigned plasma 6-BT credible sets to `TXNDC16` (0.90–0.97), with `ERO1A` never the top gene. STRING interaction scores were 0.989 for TXNDC16–FOXRED2 (experimental 0.975) but 0.402 for TXNDC16–ERO1A (experimental 0.064). In gnomAD v4, `rs117463339` was 0.35% in East Asians (EAS) versus 2.33% for `rs145600547`; 1000G LD between the two was r² = 0.72–0.75 in EUR and 0.098 (Phase 3) / 0.160 (30×) in EAS.

**Conclusions.** Current genetic evidence favours hypothesis A: the 14q22.1 plasma 6-BT signal is driven by `TXNDC16` coding variation, and the `ERO1A` signal in Europeans is largely an LD shadow. Hypothesis B (an independent `ERO1A` activity/H₂O₂ contribution) is not supported by available genetic data but is not excluded by expression eQTLs; hypothesis C is near-refuted. No public East Asian 6-BT GWAS exists, and 3D chromatin contact between the `ERO1A` intronic indel and the `TXNDC16` promoter remains unverified.

**Keywords:** 6-bromotryptophan; TXNDC16; ERp90; ERO1A; FOXRED2; ERFAD; fine-mapping; conditional regression; eQTL; colocalization; linkage disequilibrium; Claude Conjecture #292

---

## 1. Introduction

**6-Bromotryptophan as a human metabolome trait.** 6-BT is a brominated tryptophan metabolite detectable in plasma and urine. Human genetics of plasma 6-BT has repeatedly identified a strong signal at 14q22.1, a region containing `TXNDC16` (ERp90) and `ERO1A`. Claude Conjecture #292 asks whether human ERFAD (`FOXRED2`) could brominate tryptophan; a previous structural/computational audit from this group characterised the ERFAD–ERp90 complex and showed that ERO1A's intronic indel `rs145600547` is in strong European LD with the `TXNDC16` Ala180Gly variant `rs117463339` [1,2]. That prior work stopped at LD statistics and explicitly called for conditional regression.

**Why the gene assignment matters.** `TXNDC16` encodes ERp90, which co-immunoprecipitates with ERFAD and contains five thioredoxin-like domains but no CXXC motif [3]. `ERO1A` encodes Ero1α, an ER oxidoreductase that re-oxidises protein disulfide isomerase (PDI, e.g. P4HB) and generates H₂O₂ as a by-product [4]. Both genes are biologically plausible neighbours of an ER redox pathway, but their genetic signals are not automatically independent. `ERO1A` `rs145600547` was nominated as the lead of a urine 6-BT GWAS [5], whereas plasma studies reported `rs117463339` or other `TXNDC16` variants [6–8]. Resolving this discrepancy is essential before interpreting any 6-BT locus as evidence for or against ERFAD activity.

**Approach.** We performed a systematic, reproducible reanalysis of all publicly accessible 6-BT/5-BT GWAS data, including regional summary-statistic slices, 1000 Genomes LD, approximate conditional and stepwise regression, blood eQTL/colocalization, fine-mapping L2G, protein interaction databases and population allele frequencies. The analysis is deliberately framed as hypothesis-testing on existing data rather than a new experimental claim about ERFAD catalysis.

---

## 2. Methods

### 2.1 Public data and study landscape

We queried the GWAS Catalog REST v2 for `EFO_0800099` (6-bromotryptophan measurement) and related urinary studies, and retrieved study metadata and curated associations. Summary-statistic regional slices (GRCh38) were obtained for CLSA (`GCST90200201`, N = 8,214 European), GCKD plasma (`GCST90264725`, N = 4,956 European), GCKD paired urine 5-BT (`GCST90264678`, N = 2,802), Yang 2025 EUR (`GCST90616200`, N = 2,392), Yang 2025 African American (`GCST90607828`, N = 417) and CLSA South Asian (`GCST90203629`, N = 107). METSIM PheWeb 6-BT phenotype `C100020414` (n ≈ 6,135 Finnish) was queried directly. All summary statistics were aligned to the effect allele used in the source analyses.

### 2.2 LD reference and approximate conditional regression

LD was estimated from phased 1000 Genomes 30× high-coverage chr14 genotypes (region 52.38–52.72 Mb; unrelated individuals: EUR 525, EAS 512, AFR 686, SAS 514, AMR 353) and cross-checked against Ensembl 1000 Genomes Phase 3 pairwise LD. Pairwise r was computed on effect-allele-aligned genotypes. For a single conditioner S, the approximate conditional z-score was

`z_cond = (z_j − r_jS z_S) / sqrt(1 − r_jS²)`.

For the EUR sensitivity analysis, the LD confidence interval was obtained by bootstrap resampling (n = 525; 95% CI 0.761–0.943 for r). This is a reference-panel approximation, not an in-sample regression.

### 2.3 Stepwise multi-signal analysis

Stepwise approximate conditional analysis was run in the CLSA, GCKD plasma and Yang EUR slices. At each step, the variant with the smallest current z was selected if |z| ≥ 5.45 (approximately P ≤ 5×10⁻⁸), then all variants in the window were re-conditioned on the selected set using the 1000G EUR LD matrix. Stepwise results are reported with both the conditional P and the original GWAS P for the next-best variant because the two are often confused.

### 2.4 eQTL and colocalization

Whole-blood eQTLs were obtained from eQTL Catalogue release 8 (INTERVAL, QTS000053/QTD001000, N = 4,729; nominal β and SE). GTEx v10 single-tissue eQTL/sQTL were queried through the GTEx Portal API for key variants. Colocalization between CLSA 6-BT GWAS and INTERVAL whole-blood eQTL used `coloc.abf` with default priors (p1 = p2 = 1×10⁻⁴, p12 = 1×10⁻⁵; W = 0.15²) on 871 shared variants per gene. The single-causal-variant assumption is a known limitation.

### 2.5 Gene prioritization, protein interactions and chromatin

Credible sets and L2G predictions were obtained from Open Targets Platform GraphQL (SuSiE-inf/PICS credible sets). STRING v12 human network scores were queried for TXNDC16, FOXRED2, ERO1A and PDI-family partners. Literature searches used Europe PMC (`ERO1A AND TXNDC16`, `ERO1A AND ERp90`, `ERO1A AND bromotryptophan`, `TXNDC16 AND bromotryptophan`). ENCODE candidate cis-regulatory elements (cCREs) and gene coordinates were obtained from UCSC/Ensembl GRCh38. No tissue-matched Hi-C/ABC contact maps were available in the queried public API; 3D contact is therefore reported as unverified. Population allele frequencies were taken from gnomAD v4 (via Ensembl) and 1000 Genomes.

### 2.6 Reproducibility

All reported values are generated by `scripts/reproduce_results.py` from compact extracts in `data/extracts/` and stored in `results/verified_numbers.json`, `results/*.csv` and `results/summary_tables.md`; `scripts/make_figures.py` regenerates Figures 1–3. Full genome-wide summary statistics and individual-level genotypes are not redistributed; download instructions are in the README.

---

## 3. Results

### 3.1 The public 6-BT GWAS landscape is almost entirely European

GWAS Catalog `EFO_0800099` contained 9 studies: six European or multi-ancestry studies, one South Asian study (N = 107) and two African studies (N = 60 and 417). No East Asian (EAS) 6-BT GWAS was found. Plasma 6-BT studies reported `rs117463339` at 14q in every adequately powered European cohort (Table 1). The only 14q lead assigned to `ERO1A` was in urine 6-BT (`GCST010559`, N = 4,863; `rs145600547`, P = 3×10⁻¹³) [5], whose full summary statistics were not available. The paired urine 5-BT study `GCST90264678` had no genome-wide significant 14q signal (`rs74520652` P = 4.6×10⁻⁶).

**Table 1. Public 6-BT/5-BT GWAS studies and 14q leads.** `NA` = not available in GWAS Catalog summary; `—` = no 14q signal.

| Accession | Trait | N | Population | Lead at 14q | Summary stats |
|---|---|---|---:|---|---|
| GCST90139518 | 6-BT | 6,136 | Finnish (EUR) | rs117463339, P = 7×10⁻¹⁰⁰ | no |
| GCST90200201 | 6-BT (CLSA) | 8,214 | European | rs117463339, P = 7.9×10⁻⁸⁹ | yes |
| GCST90201597 | 6-BT | 60 | African (Canada) | none (power ≈ 0) | yes |
| GCST90203629 | 6-BT | 107 | South Asian | none | yes |
| GCST90264725 | Plasma 6-BT (GCKD) | 4,956 | European | rs117463339, P = 1.7×10⁻⁵⁸ | yes |
| GCST90102849 | 5-BT (Hysi) | 8,809 | European | rs117463339, P = 6×10⁻⁵⁸ | no |
| GCST90300572 | 6-BT (multi-ancestry) | 2,431 discovery | EUR/HISP/AA | rs117463339, P = 3×10⁻²¹ | no |
| GCST90616200 | 6-BT | 2,392 | European | rs117463339, P = 1.6×10⁻¹⁷ | yes |
| GCST90607828 | 6-BT | 417 | African American | none | yes |
| GCST010559 | Urine 6-BT (GCKD) | 4,863 | European | rs145600547 (ERO1A), P = 3×10⁻¹³ | no |
| GCST90264678 | Urine 5-BT (GCKD) | 2,802 | European | none; rs74520652 P = 4.6×10⁻⁶ | yes |

### 3.2 The 14q signal is anchored on TXNDC16 in every adequately powered plasma cohort

Within chr14:52.4–52.7 Mb, the strongest association in CLSA was `rs117463339` (TXNDC16 p.Ala180Gly; β = −0.902, SE = 0.045, P = 7.9×10⁻⁸⁹), followed by other TXNDC16-side signals. The most significant `ERO1A`-side variants were `rs74520652` (GPR137C intron, a proxy for `rs145600547`) and `rs145600547` itself (Figure 1; Table 2). METSIM PheWeb showed the same ordering at the top (`rs117463339` P = 6.8×10⁻¹⁰⁰; `rs145600547` P = 8.9×10⁻⁹⁶), with the two variants nearly indistinguishable in marginal significance because of LD. In GCKD plasma the indel was absent from the SNP-only harmonised file, but `rs117463339` remained the lead (P = 1.7×10⁻⁵⁸).

**Table 2. Key variants and marginal associations.** CLSA, GCKD plasma and METSIM values are from the source summary statistics; gnomADg values are for the effect/minor allele.

| Variant | Position (GRCh38) | Annotation | CLSA β (P) | GCKD plasma β (P) | METSIM β (P) | gnomADg NFE / EAS |
|---|---:|---|---:|---:|---:|---:|
| rs117463339 | 52,514,946 | TXNDC16 p.Ala180Gly | −0.902 (7.9×10⁻⁸⁹) | −0.433 (1.7×10⁻⁵⁸) | −1.0ᵃ (6.8×10⁻¹⁰⁰) | 3.16% / 0.35% |
| rs61744423 | 52,457,102 | TXNDC16 p.Asp564Gly | −0.418 (2.1×10⁻²⁰) | −0.250 (1.1×10⁻¹⁶) | −0.48 (2.1×10⁻²⁸) | 2.90% / 0% |
| rs141268117 | 52,514,929 | TXNDC16 p.Thr186Proᵇ | −0.907 (8.8×10⁻⁷) | — | −1.1 (8.4×10⁻¹⁶) | 0.27% / 0% |
| rs7155490 | 52,470,537 | TXNDC16 p.Glu486Lysᵇ | −0.297 (2.8×10⁻⁴⁶) | −0.153 (5.6×10⁻³³) | −0.23 (2.5×10⁻²³) | 16.2% / 32.5% |
| rs113569986 | 52,595,817 | GPR137C intron; TXNDC16 eQTL lead | −0.243 (1.1×10⁻¹⁵) | −0.101 (1.6×10⁻⁷) | — | 6.8% / 0.81% |
| rs145600547 | 52,648,632 | ERO1A intronic indel (CT deletion) | −0.697 (7.9×10⁻⁵⁹) | no indel in file | −1.0ᵃ (8.9×10⁻⁹⁶) | 3.70% / 2.33% |
| rs74520652 | 52,634,212 | GPR137C intron; ERO1A proxy | −0.713 (6.2×10⁻⁶¹) | −0.352 (1.0×10⁻⁴³) | −1.0ᵃ (8.5×10⁻⁹⁶) | 3.68% / 2.34% |
| rs1570255 | 52,684,427 | ERO1A intron | −0.239 (6.1×10⁻²⁰) | — | −0.25 (6.6×10⁻²³) | 10.6% / 13.1% |

ᵃ **METSIM PheWeb rounding.** PheWeb displays β rounded (1–2 decimals): `rs117463339`, `rs145600547` and `rs74520652` all show β = −1.0 although their SEs (0.049 / 0.048 / 0.048) and P values (6.8×10⁻¹⁰⁰ / 8.9×10⁻⁹⁶ / 8.5×10⁻⁹⁶) differ — the identical −1.0 is a rounding artefact, not an equal effect size. ᵇ **Nomenclature (v1.1.0).** `rs141268117-G` = p.Thr186Pro (codon Aca→Cca); the separate ultra-rare A allele (gnomAD exome 3 alleles, 2.1×10⁻⁶) is p.Thr186Ser. `rs7155490-T` (common, 16–33 %) = p.Glu486Lys (Gaa→Aaa); the separate ultra-rare A allele (9 alleles, 6.2×10⁻⁶) is p.Glu486Ter. Ensembl VEP ENST00000281741; Paper 3 §3.2 Table 1.

![Figure 1](figures/fig1_locus_comparison.png)

**Figure 1. Regional 6-BT association signals at 14q22.1.** (A) CLSA (N = 8,214) −log₁₀ P across chr14:52.38–52.72 Mb; coloured points fall within the indicated gene bodies. (B) METSIM PheWeb regional extract (n ≈ 6,135; 224 unbinned variants with P < 5×10⁻⁸ in 52.3–52.9 Mb). (C) Gene track (strand arrows) and key variant positions. `rs141268117` (T186P) lies 17 bp from `rs117463339` and is shown at the same locus.

### 3.3 LD and approximate conditional regression: ERO1A collapses

In 1000 Genomes 30× EUR, `rs117463339` and `rs145600547` were strongly correlated: r = 0.868, r² = 0.753 (n = 525); Ensembl 1000G Phase 3 gave r² = 0.721. In EAS the same pair had r = 0.400 (r² = 0.160) in 30×, and r² = 0.098 in Phase 3 (Table 3). After conditioning on `rs117463339` in CLSA, the `ERO1A` indel `rs145600547` moved from z = −16.17 to z = +2.35 (P = 0.019; the sign of this conditional z is undetermined across the LD CI — below), `rs74520652` from −16.47 to +2.35, and `rs1570255` from −9.14 to −0.73 (P = 0.47). In GCKD plasma, `rs74520652` moved from −13.87 to +0.69 (P = 0.49). In Yang EUR, `rs145600547` moved from −6.24 to +2.44 (P = 0.015). The reverse conditioning left `rs117463339` strongly associated (z = −11.97, P = 5.2×10⁻³³ in CLSA; z = −6.39, P = 1.7×10⁻¹⁰ in Yang EUR; Figure 2A).

**Table 3. 1000 Genomes LD and approximate conditional regression.**

| Pair / comparison | EUR r (r²) | EAS r (r²) | AFR r² | SAS r² | AMR r² |
|---|---:|---:|---:|---:|---:|
| rs117463339–rs145600547 | 0.868 (0.753) | 0.400 (0.160) | 0.677 | 0.504 | 0.563 |
| rs117463339–rs74520652 | 0.880 (0.775) | 0.400 (0.160) | 0.677 | 0.504 | 0.563 |
| rs117463339–rs1570255 | 0.424 (0.180) | 0.181 (0.033) | 0.019 | 0.105 | 0.159 |
| rs117463339–rs7155490 | 0.359 (0.129) | 0.052 (0.003) | 0.056 | 0.145 | 0.035 |
| rs145600547–rs74520652 | 0.986 (0.972) | 1.000 (1.000) | — | — | — |
| rs145600547–rs1570255 | 0.522 (0.272) | 0.347 (0.120) | — | — | — |

| CLSA (N = 8,214) | r | z unadjusted | z conditional on rs117463339 | P conditional |
|---|---:|---:|---:|---:|
| rs145600547 | +0.868 | −16.17 | **+2.35** | 0.019 |
| rs74520652 | +0.880 | −16.47 | **+2.35** | 0.019 |
| rs1570255 | +0.424 | −9.14 | **−0.73** | 0.47 |
| rs61744423 | +0.012 | −9.26 | −9.02 | 1.9×10⁻¹⁹ |
| rs141268117 | −0.019 | −4.92 | −5.30 | 1.2×10⁻⁷ |
| rs113569986 | −0.036 | −8.01 | −8.74 | 2.4×10⁻¹⁸ |
| rs7155490 | +0.359 | −14.28 | −7.61 | 2.7×10⁻¹⁴ |
| rs117463339 \| rs145600547 (reverse) | +0.868 | −19.98 | **−11.97** | 5.2×10⁻³³ |

Sensitivity: the CLSA `rs145600547` conditional z is zero at r = 0.809; at r = 0.78 the conditional z is −0.94 (P = 0.35). Over the EUR LD bootstrap CI (r 0.761–0.943), which includes 0.809, the conditional z ranges from about −1.5 (r = 0.761) to +8.0 (r = 0.943): its sign is therefore undetermined by these data, and the nominal +2.35 should not be read as an established sign reversal. Across the plausible EUR LD range, the residual never supports a same-direction independent `ERO1A` effect.

### 3.4 Stepwise independent signals are all TXNDC16-side

Stepwise approximate conditioning in CLSA retained four independent signals: `rs117463339` (TXNDC16 Ala180Gly), `rs61744423` (Asp564Gly), `rs113569986` (GPR137C intron; `TXNDC16` eQTL lead) and `rs141268117` (Thr186Pro) (Table 4; Figure 2B). These are four independent signals at the TXNDC16 locus rather than one sole causal variant; the fourth, `rs141268117` p.Thr186Pro, is rare (CLSA EAF 0.18 %). The next residual had |z| = 3.68 (conditional P = 2.3×10⁻⁴; original GWAS P = 0.058). GCKD plasma retained three signals (`rs117463339`, `rs61744423`, and chr14:52,431,949 near the TXNDC16 3′UTR). Yang EUR retained only `rs117463339`; the next variant had conditional |z| = 5.10 (P = 3.4×10⁻⁷; original GWAS P = 2×10⁻⁶), below genome-wide significance. No ERO1A variant appeared at any step.

**Table 4. Stepwise independent signals (approximate, 1000G EUR LD).**

| Dataset | Step 1 | Step 2 | Step 3 | Step 4 | Next signal |
|---|---|---|---|---|---|
| CLSA (N = 8,214) | rs117463339 (z = −19.98) | rs61744423 (z = −9.02) | rs113569986 (z = −9.42) | rs141268117 (z = −5.83) | \|z\| = 3.68 (cond P = 2.3×10⁻⁴; GWAS P = 0.058) |
| GCKD plasma (N = 4,956) | rs117463339 (z = −16.12) | rs61744423 (z = −8.11) | chr14:52,431,949 (z = −7.60) | — | \|z\| = 3.03 (cond P = 2.5×10⁻³; GWAS P = 1.2×10⁻⁴) |
| Yang EUR (N = 2,392) | rs117463339 (z = −8.59) | — | — | — | \|z\| = 5.10 (cond P = 3.4×10⁻⁷; GWAS P = 2×10⁻⁶) |

![Figure 2](figures/fig2_conditional_collapse.png)

**Figure 2. Conditional collapse and stepwise dissection.** (A) CLSA unadjusted (open) and conditional (filled) Z-scores after conditioning on `rs117463339`. Reverse conditioning retains `rs117463339` (z = −11.97). (B) Stepwise |Z| for independent signals in CLSA, GCKD plasma and Yang EUR; all are TXNDC16-side. Dashed line: |z| = 5.45.

### 3.5 Blood eQTL and colocalization reveal a directional split

In INTERVAL whole blood (N = 4,729), the 6-BT-lead variants `rs117463339`, `rs145600547` and `rs74520652` were significant `ERO1A` eQTLs (P = 1.2×10⁻²⁰, 8.4×10⁻³⁰ and 2.1×10⁻²⁸) but not `TXNDC16` eQTLs (P = 0.091, 0.022 and 0.026; Table 5; Figure 3A). However, the strongest `ERO1A` eQTL variant, `rs4901294` (β = −1.099, P ≈ 0), was unrelated to 6-BT in CLSA (β = −0.033, P = 0.084) and had r² = 0.008 with `rs117463339`. Conversely, `rs113569986` was the `TXNDC16` eQTL lead (β = −0.645, P = 9.3×10⁻¹²⁰) and an independent 6-BT signal; its allele direction was concordant with lower TXNDC16 expression and lower 6-BT. `rs1570255` conditioning removed the `ERO1A` eQTL signal of `rs117463339` (z = −9.36 to −1.22, P = 0.22). Colocalization of CLSA 6-BT with INTERVAL blood eQTL gave H3 = 1.000 and H4 ≈ 0 for both genes (ERO1A H4 = 5.9×10⁻⁸⁰; TXNDC16 H4 = 2.3×10⁻⁶⁷), i.e. distinct causal variants under the single-causal-variant prior (Figure 3B). H3 = 1.00 / H4 ≈ 0 therefore means only that the 6-BT and eQTL credible sets are not driven by a shared causal variant; because coloc assumes a single causal variant per trait it is non-informative for distinguishing direct coding causality from an LD shadow — consistent with, not proof of, the LD-shadow reading.

**Table 5. INTERVAL whole-blood eQTL for key variants (β, P).**

| Variant | ERO1A | TXNDC16 |
|---|---:|---:|
| rs117463339 | −0.428 (1.2×10⁻²⁰) | +0.078 (0.091) |
| rs145600547 | −0.501 (8.4×10⁻³⁰) | +0.101 (0.022) |
| rs74520652 | −0.489 (2.1×10⁻²⁸) | +0.099 (0.026) |
| rs1570255 | −0.482 (3.2×10⁻⁸¹) | +0.056 (0.029) |
| rs113569986 | +0.194 (1.2×10⁻¹¹) | −0.645 (9.3×10⁻¹²⁰) |
| rs7155490 | −0.105 (1.9×10⁻⁷) | −0.310 (1.6×10⁻⁵⁴) |
| rs4901294 | −1.099 (≈0) | +0.049 (0.0095) |

![Figure 3](figures/fig3_eqtl_coloc_and_eas.png)

**Figure 3. eQTL, colocalization, population frequency and LD.** (A) INTERVAL whole-blood eQTL effects (β ± 95% CI) for ERO1A (terracotta) and TXNDC16 (navy); `rs4901294` is the strongest ERO1A eQTL but has no 6-BT GWAS association (P = 0.084). (B) Colocalization posterior probabilities (H3 = 1.00; H4 ≈ 0) for 871 shared variants per gene. (C) gnomAD v4 allele frequencies in NFE/EAS/AFR; EAS labels are shown above each group. (D) 1000G LD between `rs117463339` and `rs145600547` in EUR versus EAS (Phase 3 and 30× estimates).

### 3.6 Fine-mapping and L2G consistently prioritize TXNDC16

Across plasma 6-BT credible sets, the top L2G genes were `TXNDC16`: CLSA `rs117463339` 0.965, GCKD plasma 0.964, METSIM 0.960, Feofanova 0.922 and Hysi 5-BT 0.961. Other 14q credible-set leads (`rs61744423` 0.905, `rs141268117` 0.932) also mapped to TXNDC16; the maximum `ERO1A` L2G among plasma credible sets was 0.057. The only exception was the urine 6-BT study `GCST010559`, where `rs145600547` mapped to ERO1A (0.606) with TXNDC16 0.075; that study's full text neither reported nor tested `TXNDC16`/`rs117463339`. The same GCKD cohort's plasma 6-BT study strongly favoured TXNDC16.

### 3.7 Protein interaction and mechanistic context

STRING v12 scores were 0.989 combined (experimental 0.975) for TXNDC16–FOXRED2, versus 0.402 combined (experimental 0.064; text-mining 0.373) for TXNDC16–ERO1A; ERO1A's top partners were PDI-family proteins (P4HB 0.999, ERP44 0.992, PDIA4 0.991). Europe PMC returned no mechanistic study linking ERO1A to TXNDC16 or ERp90 (only reviews/bioinformatic co-expression), whereas the `ERO1A AND bromotryptophan` query returned only Sekula 2020 and `TXNDC16 AND bromotryptophan` returned none. `rs145600547` lies within an ERO1A intron, 8.7 kb from the ERO1A 3′ end and ~95 kb from the TXNDC16 promoter, and does not overlap an ENCODE cCRE. Thus, although Ero1α can generate H₂O₂ [4], there is no genetic or protein-interaction evidence that it acts with TXNDC16/ERFAD. Direct 3D contact between the ERO1A intron and the TXNDC16 promoter was not verified.

### 3.8 Trans-ancestry allele-frequency asymmetry defines a natural experiment

In gnomAD v4, the EAS frequencies of the `TXNDC16` coding variants were 0.35% (`rs117463339`), 0% (`rs61744423`, `rs141268117`) and 32.5% (`rs7155490`), whereas `rs145600547` was 2.33% in EAS (compared with 3.70% in NFE). 1000G LD between `rs117463339` and `rs145600547` was r² = 0.72–0.75 in EUR but 0.098 (Phase 3) / 0.160 (30×) in EAS. Therefore, an East Asian 6-BT GWAS would be powered to test `ERO1A` `rs145600547` while largely lacking the strong `TXNDC16` Ala180Gly signal; this is the most direct available design to separate hypotheses A and C.

### 3.9 Hypothesis verdict

**Table 6. Hypothesis evaluation.**

| Hypothesis | Supporting evidence | Contradicting evidence | Verdict |
|---|---|---|---|
| **A. TXNDC16 causal; ERO1A pure LD shadow** | Lead = Ala180Gly in every powered plasma cohort; ERO1A signal collapses after conditioning (residual z ±2.35; sign undetermined across the EUR LD CI); four independent signals at TXNDC16; L2G 0.90–0.97; ERO1A eQTL lead unrelated; coloc H3 = 1.00/H4 ≈ 0 (distinct causal variants — consistent with, not proof of, an LD shadow); no protein interaction | Urine 6-BT lead is ERO1A; EUR LD CI wide; blood eQTL shows ERO1A association for same variants | **Favoured** |
| **B. TXNDC16 causal + independent ERO1A activity/H₂O₂ contribution** | Urine 6-BT lead; ERO1A indel is an ERO1A eQTL; Ero1α generates H₂O₂ | No independent genetic signal; residual never same-direction; coloc non-informative on shared coding causality; no interaction/literature; urine label discrepancy | **Not supported; not excluded** |
| **C. ERO1A causal; TXNDC16 auxiliary/LD** | Urine 6-BT association; ERO1A expression signal | Contradicted by plasma lead, conditional, stepwise and L2G (coloc non-informative) | **Near-refuted** |

---

## 4. Discussion

The central result is a clean asymmetry. In European plasma cohorts, the marginal signal at `ERO1A` is as strong as that at `TXNDC16`, but it disappears (with a sign reversal) when `rs117463339` is conditioned on. The reverse conditioning leaves `rs117463339` highly significant, and stepwise analysis never selects an ERO1A variant. This pattern is the hallmark of an LD shadow generated by a high-correlation proxy in a population with r² ≈ 0.75. The result is concordant across CLSA, GCKD plasma and Yang EUR, and across three different analytic approaches (conditional regression, stepwise regression, L2G).

The ERO1A blood eQTL association is real, but it reflects the same LD block and does not rescue causality. The strongest ERO1A eQTL variant, `rs4901294`, has no 6-BT association; the ERO1A eQTL signal at `rs117463339` is removed by conditioning on `rs1570255`, which itself has no independent 6-BT effect; and coloc places the 6-BT and eQTL credible sets on distinct causal variants (H3 = 1.00, H4 ≈ 0), which is non-informative on direct coding causality. The TXNDC16 eQTL lead `rs113569986`, by contrast, coincides with an independent 6-BT signal and has a concordant direction. This argues that the relevant regulatory axis, if any, is TXNDC16-side rather than ERO1A-side. The single exception—urine 6-BT—comes from a study that did not test `TXNDC16`, has no summary statistics, and labels the urine analyte inconsistently across papers (Metabolon COMP 53242).

The trans-ancestry analysis provides a concrete next step. Because EAS has 2.33% frequency of `rs145600547` but only 0.35% of `rs117463339`, an EAS 6-BT GWAS with N ≥ 20,000 could directly test whether the ERO1A indel is associated with 6-BT when TXNDC16 Ala180Gly is almost absent. This is a stronger design than adding more European samples, where the two variants remain collinear.

Two caveats keep the conclusion probabilistic. First, LD was approximated from 1000G reference panels rather than in-sample genotypes; the EUR r 95% CI (0.761–0.943) translates into a conditional z range from about −1.5 to +8.0 — the sign is undetermined, but the residual never remains strongly negative and so never supports a same-direction independent ERO1A effect. Second, eQTLs measure transcript abundance, not enzyme activity. If ERO1A contributes to 6-BT through local H₂O₂ supply, a variant affecting activity or protein function without changing expression would not be detected here. That hypothesis requires direct functional tests (TXNDC16/ERO1A knockout and ERFAD–ERp90 reconstitution).

---

## 5. Limitations

1. **No public EAS 6-BT GWAS.** GWAS Catalog `EFO_0800099` has 9 studies; none is East Asian. African studies are small (N = 60 and 417) and have essentially no power. We therefore rely on allele-frequency asymmetry and 1000G LD rather than a direct EAS association test.
2. **Reference-panel LD approximation.** EUR LD is estimated from 1000G (n = 525 unrelated, MAF ≈ 3%); the bootstrap 95% CI for r is 0.761–0.943. Conditional and stepwise z-values are approximate; in-sample conditional regression in CLSA/GCKD is needed to eliminate approximation error.
3. **Missing indel in GCKD files.** GCKD plasma (`GCST90264725`) and urine (`GCST90264678`) harmonised files are SNP-only; `rs145600547` is absent. We substituted CLSA, Yang EUR and METSIM for `rs145600547` and used `rs74520652` as its proxy in GCKD.
4. **Coloc single-causal-variant assumption.** The ERO1A eQTL has multiple signals (common-variant L1/L2), so H3 may be overstated. We therefore triangulated with the `rs4901294` association test and `rs1570255` conditioning.
5. **ERO1A enzyme activity not excluded.** Expression eQTLs cannot exclude an activity-level or H₂O₂-mediated contribution (hypothesis B).
6. **Urine 6-BT data.** `GCST010559` has no full summary statistics; it is based on curated lead variants and literature only. Its analyte label (6-BT vs 5-BT; COMP 53242) is inconsistent with Schlosser 2023.
7. **No pQTL and no 3D contact.** Open Targets returned no pQTL credible set for these variants; tissue-matched Hi-C/ABC/PCHi-C contact between `rs145600547` and the TXNDC16 promoter was not available in the queried public API and remains unverified.
8. **METSIM PheWeb vs publication P-values, and PheWeb β rounding.** PheWeb P-values for `rs61744423` and `rs141268117` differ from Yin 2022 supplementary values (2.1×10⁻²⁸ vs 1.58×10⁻³⁴; 8.4×10⁻¹⁶ vs 2.42×10⁻¹⁸; beta similar); the cause is unverified. The lead `rs117463339` agrees (6.8×10⁻¹⁰⁰ vs 6.81×10⁻¹⁰⁰). PheWeb also displays β rounded to 1–2 decimals: the identical β = −1.0 for `rs117463339`, `rs145600547` and `rs74520652` is a rounding artefact (SEs 0.049 / 0.048 / 0.048), not an equal effect size.
9. **No individual-level data.** GCKD, CLSA and METSIM genotypes are not public; in-sample conditional regression could not be performed.

---

## 6. Data and code availability

- `data/extracts/`: compact regional summary-statistic slices (≤1 Mb windows; 8.6–152 KB each), 1000G 30× genotype matrix for chr14:52.38–52.72 Mb, eQTL extracts, METSIM PheWeb JSON and API responses. Full genome-wide summary statistics and raw genotypes are not redistributed; download URLs and reproduction steps are in `README.md`.
- `scripts/reproduce_results.py`: rebuilds all CSV/JSON tables and `results/summary_tables.md` (NumPy only).
- `scripts/make_figures.py`: rebuilds Figures 1–3 (300 dpi PNG).
- `results/verified_numbers.json`: machine-readable key numbers.
- `figures/`: `fig1_locus_comparison.png`, `fig2_conditional_collapse.png`, `fig3_eqtl_coloc_and_eas.png` (300 dpi).

**Reproduction commands**

```bash
pip install -r scripts/requirements.txt
python3 scripts/reproduce_results.py
python3 scripts/make_figures.py
```

---

## 7. References

1. Anthropic. *Claude Conjectures — Conjecture #292: Human ERFAD, a flavoprotein known for its role in protein degradation, may also brominate tryptophan.* Version 1, 17 Dec 2026. https://conjectures.claude.com/genome-gazing/292
2. Gilboda (@gilboda1). *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292: AlphaFold 3 structure, conservation and the ERO1A–TXNDC16 LD check.* v1.3.0, Zenodo, 2026. **doi:10.5281/zenodo.25646247** (Concept DOI: 10.5281/zenodo.25646246).
3. Riemer J, Hansen HG, Appenzeller-Herzog C, Johansson L, Ellgaard L. Identification of the PDI-family member ERp90 as an interaction partner of ERFAD. *PLoS One* 2011;6:e17037. doi:10.1371/journal.pone.0017037
4. UniProt Consortium. ERO1A (Q96HE7), TXNDC16 (Q9P2K2), FOXRED2 (Q8IWF2), GRCh38/UniProtKB entries. https://www.uniprot.org/uniprotkb/Q96HE7 (accessed 2026-12-26).
5. Sekula P, Tin A, Schultheiss UT, et al. Urine 6-bromotryptophan: associations with genetic variants and incident end-stage kidney disease. *Sci Rep* 2020;10:10018. doi:10.1038/s41598-020-66334-w
6. Yin X, Chan LS, Bose D, et al. Genome-wide association studies of metabolites in Finnish men identify disease-relevant loci. *Nat Commun* 2022;13:1644. doi:10.1038/s41467-022-29143-5
7. Chen Y, Lu T, Pettersson-Kymmer U, et al. Genomic atlas of the plasma metabolome prioritizes metabolites implicated in human diseases. *Nat Genet* 2023;55:44–53. doi:10.1038/s41588-022-01270-1
8. Schlosser P, Scherer N, Grundner-Culemann F, et al. Genetic studies of paired metabolomes reveal enzymatic and transport processes at the interface of plasma and urine. *Nat Genet* 2023;55:995–1008. doi:10.1038/s41588-023-01409-8
9. Hysi PG, Mangino M, Christofidou P, et al. Metabolome genome-wide association study identifies 74 novel genomic regions influencing plasma metabolites levels. *Metabolites* 2022;12:61. doi:10.3390/metabo12010061
10. Feofanova EV, Brown MR, Alkis T, et al. Whole-genome sequencing analysis of human metabolome in multi-ethnic populations. *Nat Commun* 2023;14:3111. doi:10.1038/s41467-023-38800-2
11. Yang C, Gorijala P, Timsina J, et al. European and African ancestry-specific plasma protein-QTL and metabolite-QTL analyses identify ancestry-specific loci. *Nat Commun* 2025;16:7412. doi:10.1038/s41467-025-62463-w
12. Scherer N, Fässler D, Borisov O, et al. Coupling metabolomics and exome sequencing reveals graded effects of rare damaging heterozygous variants on gene function. *Nat Genet* 2025;57:193–205. doi:10.1038/s41588-024-01965-7
13. Sollis E, Mosaku A, Abid A, et al. The NHGRI-EBI GWAS Catalog: knowledgebase and deposition resource. *Nucleic Acids Res* 2023;51:D977–D982. doi:10.1093/nar/gkac1010
14. Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Science* 2022;376:eabj6987. doi:10.1126/science.abj6987
15. 1000 Genomes Project Consortium, Auton A, Brooks LD, et al. A global reference for human genetic variation. *Nature* 2015;526:68–74. doi:10.1038/nature15393
16. Kerimov N, Tambets R, Hayhurst JD, et al. eQTL Catalogue 2023: new datasets, X chromosome QTLs, and improved detection and visualisation of transcript-level QTLs. *PLoS Genet* 2023;19:e1010932. doi:10.1371/journal.pgen.1010932
17. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 2020;369:1318–1330. doi:10.1126/science.aaz1776
18. Giambartolomei C, Vukcevic D, Schadt EE, Franke L, Hingorani AD, Wallace C, Plagnol V. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet* 2014;10:e1004383. doi:10.1371/journal.pgen.1004383
19. Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with application to genetic fine mapping. *J R Stat Soc B* 2020;82:1273–1300. doi:10.1111/rssb.12388
20. Ghoussaini M, Mountjoy E, Carmona M, et al. Open Targets Genetics: systematic identification of trait-associated genes using large-scale genetics and functional genomics. *Nat Genet* 2021;53:1527–1533. doi:10.1038/s41588-021-00935-7
21. Szklarczyk D, Kirsch R, Koutrouli M, et al. The STRING database in 2023: protein–protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Res* 2023;51:D638–D646. doi:10.1093/nar/gkac1000
22. Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature* 2024;625:92–100. doi:10.1038/s41586-023-06792-8
23. Ensembl REST API — Variation, VEP and LD endpoints (GRCh38; 1000GENOMES:phase_3). https://rest.ensembl.org (accessed 2026-12-26).
24. METSIM PheWeb — phenotype `C100020414` (6-bromotryptophan). https://pheweb.org/metsim-metab (accessed 2026-12-26).
25. ENCODE Project Consortium. Expanded encyclopaedias of DNA elements in the human and mouse genomes. *Nature* 2020;583:699–710. doi:10.1038/s41586-020-2493-4
26. Rodrigues LF. *Independent 3D structural, evolutionary, and secretome audit of human ERFAD (FOXRED2) and ERp90 (TXNDC16) as a candidate tryptophan 6-brominase.* Zenodo, 23 Dec 2026. doi:10.5281/zenodo.25575661

---

## 8. Errata and version history

### v1.1.0 — 업데이트: 2026-12-30 22:35 KST (errata / correction build on v1.0.0)

Each correction was verified against the primary records before editing (live Ensembl release 116, GRCh38.p14, MANE Select `ENST00000281741.9`, executed 2026-12-30; gnomAD v4 via Ensembl; the METSIM PheWeb JSON; the repository's own `data/extracts/`), and is cross-referenced to **Paper 3 §3.2 (Table 1, nomenclature corrections)**. Each row states the exact **전 → 후 값** and whether the interpretive conclusion statement changed (**결론 변경 여부 (없음 / 있음)**). No association statistic, LD value or P value changed; the overall hypothesis verdict (A > B ≫ C) is unchanged.

| # | Item | 전 → 후 값 (v1.0.0 → v1.1.0) | 결론 변경 여부 (없음 / 있음) | Basis |
|---|---|---|---|---|
| 1 | `rs141268117-G` (6-BT effect allele) | p.Thr186Ser (T/S) → **p.Thr186Pro** (T/P; codon Aca→Cca) | 없음 | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30** (live Ensembl VEP). The separate **A** allele (gnomAD exome 3 alleles, 2.1×10⁻⁶) is p.Thr186Ser (Aca→Tca) and is not the 6-BT signal allele. Paper 3 §3.2 Table 1. |
| 2 | `rs7155490-T` (common allele, 16.2 % NFE / 32.5 % EAS) | p.Glu486Ter (stop_gained) → **p.Glu486Lys** (Gaa→Aaa) | 없음 | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30** (live Ensembl VEP): T = missense E/K; the stop-gained allele is the separate ultra-rare **A** (gnomAD exome 9 alleles, 6.2×10⁻⁶). A 16–33 % allele cannot be a stop-gain. Paper 3 §3.2 Table 1. |
| 3 | Colocalisation H3 = 1.00 / H4 ≈ 0 (headline 4; Table 6) | "supporting evidence for hypothesis A" → **distinct causal variants; non-informative for distinguishing direct coding causality** (consistent with, not proof of, hypothesis A); H3/H4 values unchanged | **있음** (coloc 해석; 전체 가설 A 우위 판정은 유지) | `results/coloc.csv`: H3 = 1.000; H4 = 5.9×10⁻⁸⁰ (ERO1A), 2.3×10⁻⁶⁷ (TXNDC16). |
| 4 | `z = +2.35` (P = 0.019) "sign reversal" | headline presented the sign reversal without caveat → **conditional-z sign undetermined** across the EUR LD bootstrap CI (r 0.761–0.943; z = 0 at r = 0.809; z ≈ −1.5 to +8.0); the residual never supports a same-direction independent ERO1A effect; z/P values unchanged | **있음** (해석·표현; 전체 판정은 유지) | `results/verified_numbers.json → conditional.sensitivity_r_zero_CLSA = 0.809`; `sensitivity_z_at_r_078 = −0.94`. |
| 5 | METSIM PheWeb β = −1.0 | quoted without qualification → **PheWeb rounding footnote added** (Table 2, footnote a; headline 1; abstract): `rs117463339`, `rs145600547` and `rs74520652` all display −1.0 although SEs (0.049 / 0.048 / 0.048) and P values differ | 없음 | `data/extracts/metsim_manhattan_C100020414.json`. |
| 6 | Summary framing | implied a single causal variant (`rs117463339`) → **four independent signals at the TXNDC16 locus** in CLSA (`rs117463339`, `rs61744423`, `rs113569986`, `rs141268117`), not "`rs117463339` sole causal" | **있음** (요약 결론 표현; 전체 가설 A 우위 판정은 유지) | `results/verified_numbers.json → stepwise.CLSA`. |

**Files updated in the v1.1.0 build:** `MANUSCRIPT.md` (this file), `README.md`, `MANUSCRIPT_KO.pdf` (rebuilt), `CITATION.cff`, `scripts/reproduce_results.py`, `scripts/make_figures.py`, `data/extracts/key_variants_summary14.csv`, `results/*` (regenerated: `verified_numbers.json`, `summary_tables.md`, `gnomad_frequencies.csv`), `figures/fig1–fig3` (labels T186P / E486K). No association statistic, LD value or P value changed; the overall hypothesis verdict is unchanged, while the interpretive statements in rows 3, 4 and 6 are explicitly corrected (flagged 있음). **Version history:** v1.0.0 — 2026-12-26 13:52 KST (first public build); **v1.1.0 — 2026-12-30 22:35 KST (this errata build)**.

---

## Appendix. Document metadata

| Item | Value |
|---|---|
| Title | Genetic Dissection of the 14q22.1 (TXNDC16–ERO1A) Locus for Human 6-Bromotryptophan |
| Version | 1.1.0 |
| **업데이트** | **2026-12-30 22:35 KST** |
| Author | Gilboda (@gilboda1), Ph.D. |
| Prior work | Gilboda (@gilboda1), ERFAD–ERp90–FAD–NADPH holo audit, v1.3.0, doi:10.5281/zenodo.25646247 |
| Data date | 2026-12-26 (KST) |
| Errata | v1.1.0 — §8 (this build) |
| Licence | CC BY 4.0 (manuscript, figures, tables); MIT (code) |
| Status | Computational preprint; not peer reviewed |
