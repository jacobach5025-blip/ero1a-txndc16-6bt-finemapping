# NOTICE — attribution, source-data terms and licence scope

**Version 1.1.0 · 업데이트: 2026-12-30 21:05 KST**

> **v1.1.0 errata note (2026-12-30 21:05 KST).** This correction build fixes `rs141268117-G` = p.Thr186Pro (not Thr186Ser), `rs7155490-T` = p.Glu486Lys (not Glu486Ter), and reframes coloc H3 = 1.00, the conditional z = +2.35 sign, the METSIM PheWeb β = −1.0 rounding and the "four independent TXNDC16 signals" summary; see README.md Errata and Paper 3 §3.2 Table 1. Version 1.0.0 remains the archived record (DOI 10.5281/zenodo.25647942); a v1.1.0 Zenodo DOI is pending.

## 1. Scope

This repository contains a computational preprint package for the reanalysis of public
6-bromotryptophan GWAS data at 14q22.1 (prepared 2026-12-26 KST). Version 1.0.0 is published on GitHub at
<https://github.com/jacobach5025-blip/ero1a-txndc16-6bt-finemapping> and archived on Zenodo with Version DOI
**10.5281/zenodo.25647942** (Concept DOI **10.5281/zenodo.25647941**; record
<https://zenodo.org/records/25647942>). Author ORCID: **0009-0007-7658-6561**
(<https://orcid.org/0009-0007-7658-6561>). `CITATION.cff` carries the same DOI and ORCID.

## 2. Licences

- **Code** (`scripts/`): MIT Licence — `LICENSE`.
- **Manuscript, derived results, tables and figures** (`MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `results/`, `figures/`):
  Creative Commons Attribution 4.0 International — `LICENSE-DATA`.
- **Compact data extracts** (`data/extracts/`): compiled from public sources listed below; redistribution here is
  limited to small regional slices required for reproducibility. Users must also observe the original providers' terms.

## 3. Prior work and relation to the prior package

This work builds on and extends:

- Gilboda (@gilboda1), **Ph.D.** *ERFAD–ERp90–FAD–NADPH holo complex at Claude Conjecture #292: AlphaFold 3
  structure, conservation and the ERO1A–TXNDC16 LD check.* Version 1.3.0, Zenodo, 2026.
  **doi:10.5281/zenodo.25646247** · Concept DOI: **10.5281/zenodo.25646246** ·
  <https://doi.org/10.5281/zenodo.25646247>.
- Lucas Farias Rodrigues. *Independent 3D structural, evolutionary, and secretome audit of human ERFAD (FOXRED2)
  and ERp90 (TXNDC16) as a candidate tryptophan 6-brominase.* Zenodo, 23 Dec 2026.
  doi:10.5281/zenodo.25575661 · <https://github.com/birnayt/erfad-structural-audit>.
- Anthropic. *Claude Conjectures — Conjecture #292.* Version 1, 17 Dec 2026.
  <https://conjectures.claude.com/genome-gazing/292>.

## 4. Public data sources and attribution

| Source | Query / use (2026-12-26 KST) | Link |
|---|---|---|
| NHGRI-EBI GWAS Catalog REST v2 / FTP | `EFO_0800099` studies, curated associations, harmonised regional summary statistics | https://www.ebi.ac.uk/gwas/ |
| METSIM PheWeb | 6-bromotryptophan phenotype `C100020414`, Manhattan JSON | https://pheweb.org/metsim-metab |
| 1000 Genomes Project 30× high-coverage | chr14:52.38–52.72 Mb phased genotypes; unrelated EUR/EAS/AFR/SAS/AMR samples | https://www.internationalgenome.org/ |
| 1000 Genomes Project Phase 3 / Ensembl REST | Pairwise LD (`rs117463339`–`rs145600547`), variation/VEP annotations | https://rest.ensembl.org |
| eQTL Catalogue release 8 | INTERVAL whole blood (`QTS000053/QTD001000`), GTEx v10 (`QTS000015`) nominal eQTL | https://www.ebi.ac.uk/eqtl/ |
| GTEx Portal API v2 | Single-tissue eQTL/sQTL (v8, v10) | https://gtexportal.org/ |
| Open Targets Platform GraphQL | Credible sets, L2G predictions, colocalisation | https://platform.opentargets.org/ |
| gnomAD v4 (via Ensembl) | Population allele frequencies (`gnomADg`) | https://gnomad.broadinstitute.org/ |
| STRING v12 | Human protein interaction network scores | https://string-db.org/ |
| UniProt KB | `Q96HE7` (ERO1A), `Q9P2K2` (TXNDC16), `Q8IWF2` (FOXRED2) | https://www.uniprot.org/ |
| Europe PMC | Literature searches | https://europepmc.org/ |
| UCSC Genome Browser API / ENCODE | `encodeCcreCombined` track, GRCh38 coordinates | https://genome.ucsc.edu/ |

## 5. Analytical caveats (summary)

- LD is estimated from the 1000 Genomes reference panel (EUR n = 525; bootstrap 95% CI for r = 0.761–0.943),
  not from in-sample cohort genotypes; conditional/stepwise results are approximations.
- GCKD, CLSA and METSIM individual-level genotypes are not public; summary-statistic files from GCKD are
  SNP-only and omit the `rs145600547` indel.
- Colocalization uses a single-causal-variant prior; eQTL expression does not measure enzyme activity, so an
  `ERO1A` activity/H₂O₂ contribution is not excluded.
- No public East Asian 6-BT GWAS was found; 3D chromatin contact (Hi-C/ABC/PCHi-C) and pQTL credible sets
  were not available in the queried sources and remain unverified.
- This is a computational preprint and not medical advice; it has not been peer reviewed.

## 6. Contact / citation

Use `CITATION.cff` and the BibTeX entry in `README.md`. Cite Version 1.0.0 with Version DOI
**10.5281/zenodo.25647942** (Concept DOI **10.5281/zenodo.25647941**; <https://doi.org/10.5281/zenodo.25647942>)
and author ORCID **0009-0007-7658-6561**.
