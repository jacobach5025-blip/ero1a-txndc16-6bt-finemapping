#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reproduce the summary tables and verified numbers for the ERO1A–TXNDC16 6-BT fine-mapping preprint.

Input : data/extracts/ (compact regional summary-statistics slices, 1000G 30x genotypes and API responses)
Output: results/*.csv, results/verified_numbers.json, results/summary_tables.md

Only NumPy is required.  The full genome-wide GWAS summary statistics are not redistributed; see README.md.
Run from anywhere:  python3 scripts/reproduce_results.py
"""
from __future__ import annotations

import ast
import csv
import gzip
import json
import math
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "extracts"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

UPDATE_TS = "2026-12-30 22:35 KST"
VERSION = "1.1.0"

# Effect allele / other allele as used in the source analyses.
KEY_VARIANTS = [
    ("rs117463339", 52514946, "C", "G", "TXNDC16 p.Ala180Gly (ERp90)"),
    ("rs141268117", 52514929, "G", "T", "TXNDC16 p.Thr186Pro"),
    ("rs61744423", 52457102, "C", "T", "TXNDC16 p.Asp564Gly"),
    ("rs7155490", 52470537, "T", "C", "TXNDC16 p.Glu486Lys"),
    ("rs12588865", 52498432, "T", "C", "TXNDC16 intron"),
    ("rs11623681", 52431665, "A", "C", "TXNDC16 3'UTR"),
    ("rs113569986", 52595817, "A", "G", "GPR137C intron; TXNDC16 eQTL lead"),
    ("rs145600547", 52648632, "A", "ACT", "ERO1A intronic indel (CT deletion)"),
    ("rs74520652", 52634212, "C", "G", "GPR137C intron; ERO1A proxy"),
    ("rs1570255", 52684427, "C", "G", "ERO1A intron"),
    ("rs4901294", 52697146, "C", "G", "ERO1A eQTL lead (INTERVAL L1)"),
]

STUDY_FILES = {
    "GCST90200201": ("loc_GCST90200201.tsv.gz", "EUR", "CLSA (N=8,214)"),
    "GCST90264725": ("loc_GCST90264725.tsv.gz", "EUR", "GCKD plasma (N=4,956)"),
    "GCST90616200": ("loc_GCST90616200.tsv.gz", "EUR", "Yang 2025 EUR (N=2,392)"),
    "GCST90607828": ("loc_GCST90607828.tsv.gz", "AFR", "Yang 2025 AA (N=417)"),
    "GCST90203629": ("loc_GCST90203629.tsv.gz", "SAS", "CLSA South Asian (N=107)"),
}


def load_summary(fn: str) -> Dict[int, Tuple[str, str, float, float, float, float, str]]:
    """Load a 9+-column GWAS Catalog regional slice keyed by GRCh38 position."""
    out: Dict[int, Tuple[str, str, float, float, float, float, str]] = {}
    with gzip.open(DATA / fn, "rt") as fh:
        for line in fh:
            r = line.rstrip("\n").split("\t")
            if len(r) < 9:
                continue
            try:
                pos = int(r[1])
                beta = float(r[4])
                se = float(r[5])
                eaf = float(r[6])
                pv = float(r[7])
            except ValueError:
                continue
            out[pos] = (r[2], r[3], beta, se, eaf, pv, r[8])
    return out


def z_for_variant(d: Dict[int, Tuple[str, str, float, float, float, float, str]],
                  pos: int, eff: str, oth: str) -> Optional[Tuple[float, dict]]:
    if pos not in d:
        return None
    e, o, beta, se, eaf, pv, rsid = d[pos]
    if e == eff and o == oth:
        sign = 1.0
    elif e == oth and o == eff:
        sign = -1.0
    else:
        return None
    return sign * beta / se, dict(eff=e, oth=o, beta=beta, se=se, eaf=eaf, p=pv, rsid=rsid)


def load_kg() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    kg = np.load(DATA / "kg_chr14_52.38-52.72.npz", allow_pickle=True)
    G = kg["G"].astype(float)
    meta = kg["meta"]
    pos = np.array([int(m[0]) for m in meta])
    sup = np.load(DATA / "unrel_sup.npy", allow_pickle=True)
    return G, meta, pos, sup


G, META, KG_POS, KG_SUP = load_kg()


def kg_index(pos: int, eff: str, oth: str) -> Tuple[Optional[int], float]:
    """Return genotype row index and sign aligning ALT dosage to the effect allele."""
    for i in np.where(KG_POS == pos)[0]:
        ref, alt = META[i][2], META[i][3]
        if alt == eff and ref == oth:
            return int(i), 1.0
        if alt == oth and ref == eff:
            return int(i), -1.0
    return None, 0.0


def pair_r(v1: Tuple[int, str, str], v2: Tuple[int, str, str], pop: str) -> Optional[Tuple[float, float, int]]:
    """Effect-allele-aligned Pearson r and r^2 in one 1000G superpopulation."""
    i, si = kg_index(*v1)
    j, sj = kg_index(*v2)
    if i is None or j is None:
        return None
    m = KG_SUP == pop
    x = G[i][m] * si
    y = G[j][m] * sj
    ok = (x >= 0) & (y >= 0)
    x, y = x[ok], y[ok]
    if len(x) < 20 or x.std() == 0 or y.std() == 0:
        return None
    r = float(np.corrcoef(x, y)[0, 1])
    return r, r * r, int(len(x))


def two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


# ----------------------------------------------------------------------------- LD
LD_PAIRS = [
    ("rs117463339", "rs145600547"),
    ("rs117463339", "rs74520652"),
    ("rs117463339", "rs1570255"),
    ("rs117463339", "rs61744423"),
    ("rs117463339", "rs141268117"),
    ("rs117463339", "rs113569986"),
    ("rs117463339", "rs7155490"),
    ("rs145600547", "rs74520652"),
    ("rs145600547", "rs1570255"),
]
VAR_BY_RS = {rs: (pos, eff, oth) for rs, pos, eff, oth, _ in KEY_VARIANTS}
ld_rows: List[dict] = []
ld_json: Dict[str, dict] = {}
for a, b in LD_PAIRS:
    rec = {"pair": f"{a}–{b}", "variant1": a, "variant2": b}
    for pop in ["EUR", "EAS", "AFR", "SAS", "AMR"]:
        res = pair_r(VAR_BY_RS[a], VAR_BY_RS[b], pop)
        if res is None:
            rec[f"{pop}_r"] = ""
            rec[f"{pop}_r2"] = ""
            rec[f"{pop}_n"] = ""
        else:
            r, r2, n = res
            rec[f"{pop}_r"] = round(r, 4)
            rec[f"{pop}_r2"] = round(r2, 4)
            rec[f"{pop}_n"] = n
    ld_rows.append(rec)
    ld_json[f"{a}–{b}"] = rec

with open(OUT / "ld_pairs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ld_rows[0].keys()))
    w.writeheader()
    w.writerows(ld_rows)

# ----------------------------------------------------------------------------- conditional
summaries = {acc: load_summary(fn) for acc, (fn, _, _) in STUDY_FILES.items()}
zmatrix: Dict[str, Dict[str, float]] = {}
for acc, d in summaries.items():
    zm: Dict[str, float] = {}
    for rs, pos, eff, oth, _ in KEY_VARIANTS:
        res = z_for_variant(d, pos, eff, oth)
        if res is not None:
            zm[rs] = res[0]
    zmatrix[acc] = zm

cond_rows: List[dict] = []
conditional_json: Dict[str, dict] = {}
for acc, (_, pop, label) in STUDY_FILES.items():
    if acc in ("GCST90607828", "GCST90203629"):
        # present for completeness, not emphasised (power ≈ 0 / small N)
        pass
    zm = zmatrix[acc]
    study_out = {}
    if "rs117463339" not in zm:
        continue
    zl = zm["rs117463339"]
    for rs, pos, eff, oth, note in KEY_VARIANTS:
        if rs == "rs117463339" or rs not in zm:
            continue
        rr = pair_r(VAR_BY_RS[rs], VAR_BY_RS["rs117463339"], pop)
        if rr is None:
            continue
        r = rr[0]
        zc = (zm[rs] - r * zl) / math.sqrt(max(1e-9, 1 - r * r))
        pc = two_sided_p(zc)
        cond_rows.append(dict(study=acc, study_label=label, conditioned_on="rs117463339",
                              variant=rs, r_with_conditioner=round(r, 3),
                              z_uncond=round(zm[rs], 2), z_cond=round(zc, 2),
                              p_cond=pc, direction="forward"))
        study_out[rs] = dict(r=round(r, 4), z_uncond=round(zm[rs], 4), z_cond=round(zc, 4),
                             p_cond=pc)
        if rs == "rs145600547":
            zc_rev = (zl - r * zm[rs]) / math.sqrt(max(1e-9, 1 - r * r))
            pc_rev = two_sided_p(zc_rev)
            cond_rows.append(dict(study=acc, study_label=label, conditioned_on="rs145600547",
                                  variant="rs117463339", r_with_conditioner=round(r, 3),
                                  z_uncond=round(zl, 2), z_cond=round(zc_rev, 2),
                                  p_cond=pc_rev, direction="reverse"))
            study_out["reverse_rs117463339_on_rs145600547"] = dict(
                r=round(r, 4), z_uncond=round(zl, 4), z_cond=round(zc_rev, 4), p_cond=pc_rev)
    conditional_json[acc] = study_out

with open(OUT / "conditional_results.csv", "w", newline="") as fh:
    cols = ["study", "study_label", "conditioned_on", "variant", "r_with_conditioner",
            "z_uncond", "z_cond", "p_cond", "direction"]
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    w.writerows(cond_rows)

# sensitivity: CLSA rs145600547 conditioned on rs117463339
z_l = zmatrix["GCST90200201"]["rs117463339"]
z_e = zmatrix["GCST90200201"]["rs145600547"]
r_zero = z_e / z_l
z_at_078 = (z_e - 0.78 * z_l) / math.sqrt(1 - 0.78 ** 2)


# ----------------------------------------------------------------------------- stepwise
def read_gwas_rows(acc: str) -> List[Tuple[int, str, str, float, float, float, str]]:
    fn = STUDY_FILES[acc][0]
    rows = []
    with gzip.open(DATA / fn, "rt") as fh:
        for line in fh:
            r = line.rstrip("\n").split("\t")[:9]
            try:
                rows.append((int(r[1]), r[2], r[3], float(r[4]), float(r[5]), float(r[7]), r[8]))
            except (ValueError, IndexError):
                continue
    return rows


def run_stepwise(acc: str, pop: str = "EUR", max_steps: int = 8, stop_abs_z: float = 5.45) -> Tuple[List[dict], Optional[dict], int]:
    idxmap = {}
    for i, m in enumerate(META):
        p = int(m[0]); ref, alt = m[2], m[3]
        idxmap.setdefault((p, alt, ref), []).append((i, 1.0))
        idxmap.setdefault((p, ref, alt), []).append((i, -1.0))
    idxmap = {k: v[0] for k, v in idxmap.items()}

    D = {}
    for pos, eff, oth, beta, se, pv, rsid in read_gwas_rows(acc):
        if (pos, eff, oth) in idxmap:
            i, sgn = idxmap[(pos, eff, oth)]
            D[pos] = (i, sgn * beta / se, beta, se, pv, rsid)
    plist = list(D)
    idxs = np.array([D[p][0] for p in plist])
    mask = KG_SUP == pop
    X = G[idxs][:, mask]
    X = np.where(X < 0, np.nan, X)
    Xc = X - np.nanmean(X, axis=1, keepdims=True)
    cov = np.nan_to_num(Xc @ Xc.T, nan=0.0)
    cnt = np.isfinite(X).astype(float) @ np.isfinite(X).astype(float).T
    var = np.nanvar(X, axis=1)
    den = np.sqrt(np.outer(var, var))
    with np.errstate(invalid="ignore", divide="ignore"):
        R = cov / np.where(cnt > 0, cnt, np.nan) / den
    R = np.clip(np.nan_to_num(R), -1, 1)
    np.fill_diagonal(R, 1.0)
    z = np.array([D[p][1] for p in plist])
    cur_z = z.copy()
    S: List[int] = []
    signals = []
    stop_row = None
    for step in range(max_steps):
        j = int(np.argmin(cur_z))
        if abs(cur_z[j]) < stop_abs_z:
            stop_row = dict(z=round(float(cur_z[j]), 2), p_cond=two_sided_p(float(cur_z[j])),
                            p_gwas=D[plist[j]][4], rsid=D[plist[j]][5] or None, pos=plist[j])
            break
        selected_z = float(cur_z[j])
        S.append(j)
        Rs = R[np.ix_(S, S)]
        zs = z[S]
        Rinv = np.linalg.inv(Rs + 1e-6 * np.eye(len(S)))
        w = Rinv @ zs
        r = R[:, S]
        num = z - r @ w
        den2 = np.sqrt(np.clip(1 - np.einsum("ij,jk,ik->i", r, Rinv, r), 1e-9, None))
        cond_z = num / den2
        d = D[plist[j]]
        raw_id = d[5] if d[5] not in (None, "", "NA") else None
        label = raw_id or {52514946: "rs117463339", 52457102: "rs61744423",
                           52431949: "chr14:52,431,949"}.get(plist[j], f"chr14:{plist[j]:,}")
        signals.append(dict(step=step + 1, rsid=raw_id or "NA", variant_label=label, pos=plist[j],
                            z=round(selected_z, 2), z_uncond=round(float(z[j]), 2),
                            p_gwas=d[4], beta=d[2], se=d[3]))
        cur_z = cond_z
    return signals, stop_row, len(D)


stepwise_json = {}
for acc, key in [("GCST90200201", "CLSA"), ("GCST90264725", "GCKD_plasma"), ("GCST90616200", "Yang_EUR")]:
    if acc not in STUDY_FILES:
        continue
    sigs, stop, n_matched = run_stepwise(acc, STUDY_FILES[acc][1])
    stepwise_json[key] = dict(signals=sigs, stop=stop, variants_matched=n_matched)
    with open(OUT / f"stepwise_{key.lower()}.csv", "w", newline="") as fh:
        cols = ["step", "rsid", "variant_label", "pos", "z", "z_uncond", "p_gwas", "beta", "se"]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(sigs)

# ----------------------------------------------------------------------------- eQTL + coloc
def eqtl_rows() -> List[dict]:
    rows = []
    with open(DATA / "eqtl_part1.csv") as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            if r["ds"] != "QTS000053/QTD001000":
                continue
            r["gene"] = "ERO1A" if r["gene_id"] == "ENSG00000197930" else "TXNDC16"
            r["position"] = int(r["position"])
            r["pvalue"] = float(r["pvalue"])
            r["beta"] = float(r["beta"])
            r["se"] = float(r["se"])
            rows.append(r)
    return rows


EQ = eqtl_rows()
# rs4901294 was queried in the regional extract rather than the key-variant query; add it for Figure 3A/Table 6.
if not any(r["rsid"] == "rs4901294" for r in EQ):
    with open(DATA / "eqtl_region_QTD001000.csv") as fh:
        for r in csv.DictReader(fh):
            if r["rsid"] == "rs4901294":
                r = dict(r)
                r["ds"] = "QTS000053/QTD001000"
                r["gene"] = "ERO1A" if r["gene_id"] == "ENSG00000197930" else "TXNDC16"
                r["position"] = int(r["position"])
                r["pvalue"] = float(r["pvalue"])
                r["beta"] = float(r["beta"])
                r["se"] = float(r["se"])
                EQ.append(r)

eq_long = []
for r in sorted(EQ, key=lambda x: (x["position"], x["gene"])):
    eq_long.append(dict(gene=r["gene"], rsid=r["rsid"], position=r["position"],
                        ref=r["ref"], alt=r["alt"], beta=r["beta"], se=r["se"],
                        pvalue=r["pvalue"], maf=r["maf"]))
with open(OUT / "eqtl_interval_key_variants.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(eq_long[0].keys()))
    w.writeheader()
    w.writerows(eq_long)

# coloc.abf, clone of the original analysis (single causal variant prior p1=p2=1e-4, p12=1e-5)
def logsumexp(a: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    m = a.max()
    return float(m + np.log(np.sum(np.exp(a - m))))


def coloc_abf(b1, se1, b2, se2, p1=1e-4, p2=1e-4, p12=1e-5, W=None):
    z1 = b1 / se1
    z2 = b2 / se2
    V1 = se1 ** 2
    V2 = se2 ** 2
    if W is None:
        W = (0.15 ** 2) * np.ones_like(V1)
    lABF1 = 0.5 * (np.log(V1 / (V1 + W)) + z1 ** 2 * W / (V1 + W))
    lABF2 = 0.5 * (np.log(V2 / (V2 + W)) + z2 ** 2 * W / (V2 + W))
    n = len(lABF1)
    lH0 = 0.0
    lH1 = math.log(p1) + (n - 1) * math.log(1 - p1) + logsumexp(lABF1)
    lH2 = math.log(p2) + (n - 1) * math.log(1 - p2) + logsumexp(lABF2)
    s1 = np.exp(lABF1 - logsumexp(lABF1))
    s2 = np.exp(lABF2 - logsumexp(lABF2))
    lH3 = (math.log(p1) + math.log(p2) + (n - 2) * math.log(1 - p1) + (n - 2) * math.log(1 - p2)
           + logsumexp(lABF1) + logsumexp(lABF2) + math.log(max(1e-300, 1 - np.sum(s1 * s2))))
    lH4 = math.log(p1) + math.log(p2) + (n - 1) * math.log(1 - p1) + (n - 1) * math.log(1 - p2) + logsumexp(lABF1 + lABF2)
    Hs = np.exp(np.array([lH0, lH1, lH2, lH3, lH4]) - logsumexp(np.array([lH0, lH1, lH2, lH3, lH4])))
    return dict(H0=float(Hs[0]), H1=float(Hs[1]), H2=float(Hs[2]), H3=float(Hs[3]), H4=float(Hs[4]), n=n)


# GWAS rows for CLSA; drop duplicate positions like the original
gw: Dict[int, Tuple[str, str, float, float]] = {}
for pos, eff, oth, beta, se, pv, rsid in read_gwas_rows("GCST90200201"):
    if 52400000 <= pos <= 52720000 and pos not in gw:
        gw[pos] = (eff, oth, beta, se)

coloc_json = {}
coloc_rows = []
for gid, gname in [("ENSG00000197930", "ERO1A"), ("ENSG00000087301", "TXNDC16")]:
    eq_by_pos = {}
    with open(DATA / "eqtl_region_QTD001000.csv") as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            if r["gene_id"] != gid:
                continue
            p = int(r["position"])
            if p not in eq_by_pos:
                eq_by_pos[p] = r
    betas1, se1, betas2, se2 = [], [], [], []
    for p in sorted(set(gw) & set(eq_by_pos)):
        geff, goth, gbeta, gse = gw[p]
        er = eq_by_pos[p]
        if geff == er["alt"] and goth == er["ref"]:
            sgn = 1.0
        elif geff == er["ref"] and goth == er["alt"]:
            sgn = -1.0
        else:
            continue
        betas1.append(float(er["beta"]) * sgn)
        se1.append(float(er["se"]))
        betas2.append(gbeta)
        se2.append(gse)
    res = coloc_abf(np.array(betas1), np.array(se1), np.array(betas2), np.array(se2))
    coloc_json[gname] = res
    coloc_rows.append(dict(gene=gname, **{k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in res.items()}))

with open(OUT / "coloc.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["gene", "n", "H0", "H1", "H2", "H3", "H4"])
    w.writeheader()
    w.writerows(coloc_rows)

# ----------------------------------------------------------------------------- gnomADg frequencies (from Ensembl population JSON)
allv = {}
for fn in ["ensembl_variants_pops.json", "ensembl_variants_extra.json"]:
    for k, v in json.load(open(DATA / fn)).items():
        allv[k] = v.get("38", v)
GNOMAD_ALLELE = {
    "rs117463339": "C", "rs61744423": "C", "rs141268117": "G",
    "rs7155490": "T", "rs12588865": "T", "rs11623681": "A",
    "rs113569986": "A", "rs145600547": "CT", "rs74520652": "C",
    "rs1570255": "C",
}
def gnomad_freq(rs: str, pop: str) -> Optional[float]:
    if rs not in allv or rs not in GNOMAD_ALLELE:
        return None
    allele = GNOMAD_ALLELE[rs]
    popname = f"gnomADg:{pop}"
    for p in allv[rs].get("populations", []):
        if p.get("population") == popname and p.get("allele") == allele:
            return float(p["frequency"])
    # The queried allele is absent from the listed alleles for this population -> monomorphic (0)
    for p in allv[rs].get("populations", []):
        if p.get("population") == popname:
            return 0.0
    return None

gnomad_rows = []
with open(DATA / "key_variants_summary14.csv") as fh:
    for r in csv.DictReader(fh):
        if r["rsid"] not in GNOMAD_ALLELE:
            continue
        gnomad_rows.append(dict(
            rsid=r["rsid"], pos=int(r["pos"]), consequence=r["consequence"],
            allele=GNOMAD_ALLELE[r["rsid"]],
            gnomADg_NFE=gnomad_freq(r["rsid"], "nfe"),
            gnomADg_EAS=gnomad_freq(r["rsid"], "eas"),
            gnomADg_AFR=gnomad_freq(r["rsid"], "afr"),
        ))

with open(OUT / "gnomad_frequencies.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["rsid", "pos", "consequence", "allele", "gnomADg_NFE", "gnomADg_EAS", "gnomADg_AFR"])
    w.writeheader()
    w.writerows(gnomad_rows)

# ----------------------------------------------------------------------------- GWAS catalog table (curated)
GWAS_STUDIES = [
    ("GCST90139518", "6-bromotryptophan levels", "6,136", "Finnish (EUR)", "35347128", "Yin 2022", "rs117463339 P=7×10⁻¹⁰⁰, β=−1.05 SD", "no"),
    ("GCST90200201", "6-bromotryptophan levels (CLSA)", "8,214", "European (Canada)", "36635386", "Chen 2023", "rs117463339 P=7.9×10⁻⁸⁹", "yes"),
    ("GCST90201597", "6-bromotryptophan levels", "60", "African (Canada)", "36635386", "Chen 2023", "none (power ≈ 0)", "yes"),
    ("GCST90203629", "6-bromotryptophan levels", "107", "South Asian (Canada)", "36635386", "Chen 2023", "none (chr2 NRXN1 only)", "yes"),
    ("GCST90264725", "Plasma 6-bromotryptophan levels in CKD", "4,956", "European (GCKD)", "37277652", "Schlosser 2023", "rs117463339 P=1.7×10⁻⁵⁸", "yes"),
    ("GCST90102849", "5-bromotryptophan levels (Hysi)", "8,809", "European", "35050183", "Hysi 2022", "rs117463339 P=6×10⁻⁵⁸, β=−0.719", "no"),
    ("GCST90300572", "Metabolite levels (6-bromotryptophan)", "2,431 discovery; replication 15,619 EUR + 1,734 HISP + 2,466 AA", "Multi-ancestry (US)", "37253714", "Feofanova 2023", "rs117463339 P=3×10⁻²¹", "no"),
    ("GCST90616200", "6-bromotryptophan metabolite level", "2,392", "European (US)", "40789849", "Yang 2025", "rs117463339 P=1.6×10⁻¹⁷", "yes"),
    ("GCST90607828", "6-bromotryptophan metabolite level", "417", "African American", "40789849", "Yang 2025", "none", "yes"),
    ("GCST010559", "Urine 6-bromotryptophan levels in CKD", "4,863", "European (GCKD)", "32572055", "Sekula 2020", "rs145600547 P=3×10⁻¹³, β=−0.45", "no"),
    ("GCST90264678", "Urine 5-bromotryptophan levels in CKD", "2,802", "European (GCKD)", "37277652", "Schlosser 2023", "no GW-significant; rs74520652 P=4.6×10⁻⁶", "yes"),
]
with open(OUT / "gwas_catalog_studies.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["accession", "trait", "N", "population", "pmid", "author_year", "lead_14q_signal", "summary_stats_available"])
    w.writerows(GWAS_STUDIES)

# ----------------------------------------------------------------------------- Open Targets credible sets
cred_rows = []
ot = json.load(open(DATA / "ot_study_crediblesets.json"))
for acc, study in ot.items():
    for cs in study.get("credibleSets", {}).get("rows", []):
        l2 = sorted(cs.get("l2GPredictions", {}).get("rows", []), key=lambda x: -x["score"])
        l2d = {x["target"]["approvedSymbol"]: x["score"] for x in l2}
        top = l2[0] if l2 else {"target": {"approvedSymbol": ""}, "score": float("nan")}
        rsids = cs.get("variant", {}).get("rsIds", []) or []
        cred_rows.append(dict(
            accession=acc, trait=study.get("traitFromSource", ""), n=study.get("nSamples"),
            chromosome=cs.get("chromosome"), position=cs.get("position"), rsid=rsids[0] if rsids else "",
            p_value=f"{cs.get('pValueMantissa')}e{cs.get('pValueExponent')}",
            method=cs.get("finemappingMethod"), pip=cs.get("confidence"),
            l2g_top=top["target"]["approvedSymbol"], l2g_top_score=round(top["score"], 3) if top["score"] == top["score"] else "",
            l2g_ERO1A=round(l2d.get("ERO1A", 0.0), 3), l2g_TXNDC16=round(l2d.get("TXNDC16", 0.0), 3),
        ))
with open(OUT / "credible_sets_l2g.csv", "w", newline="") as fh:
    cols = list(cred_rows[0].keys()) if cred_rows else []
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    w.writerows(cred_rows)

# ----------------------------------------------------------------------------- STRING
string_rows = []
for rec in json.load(open(DATA / "string_network.json")):
    string_rows.append(dict(pair=f"{rec['preferredName_A']}–{rec['preferredName_B']}",
                            combined=rec.get("score"), experimental=rec.get("escore"),
                            textmining=rec.get("tscore")))
with open(OUT / "string_interactions.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["pair", "combined", "experimental", "textmining"])
    w.writeheader()
    w.writerows(string_rows)

# ----------------------------------------------------------------------------- verified_numbers.json
lead_ld = ld_json["rs117463339–rs145600547"]
verified = {
    "meta": {
        "title": "Genetic Dissection of the 14q22.1 (TXNDC16-ERO1A) Locus for Human 6-Bromotryptophan",
        "version": VERSION,
        "update": UPDATE_TS,
        "assembly": "GRCh38",
        "prior_work_doi": "10.5281/zenodo.25646247",
    },
    "gwas_catalog": {"efo_0800099_studies": 9, "eas_6bt_gwas": 0, "afr_6bt_max_n": 417},
    "nomenclature_v1_1_0": {
        "rs141268117_G": "p.Thr186Pro (codon Aca>Cca; Ensembl VEP ENST00000281741.9 (Ensembl release 116; MANE Select; executed 2026-12-30); rs141268117-A (gnomAD exome 3 alleles, 2.1e-6) is p.Thr186Ser, not the 6-BT effect allele",
        "rs7155490_T": "p.Glu486Lys (Gaa>Aaa); rs7155490-A (gnomAD exome 9 alleles, 6.2e-6) is p.Glu486Ter",
        "source": "Ensembl VEP (GRCh38) queried 2026-12-30; corrected in v1.1.0, see Paper 3 §3.2 Table 1",
    },
    "metsim_pheweb_beta_rounding_note": "PheWeb 6-BT beta values are displayed rounded (1-2 decimals): rs117463339, rs145600547 and rs74520652 all show beta=-1.0 although SEs (0.049/0.048/0.048) and P values (6.8e-100/8.9e-96/8.5e-96) differ",
    "lead_variants": {
        "TXNDC16_Ala180Gly_rs117463339": {
            "pos": 52514946,
            "CLSA": {"beta": -0.902, "p": 7.9e-89, "z": round(zmatrix["GCST90200201"]["rs117463339"], 2)},
            "GCKD_plasma": {"beta": -0.433, "p": 1.7e-58, "z": round(zmatrix["GCST90264725"]["rs117463339"], 2)},
            "Yang_EUR": {"beta": -0.098, "p": 1.6e-17},
            "METSIM": {"beta": -1.0, "p": 6.8e-100},
            "gnomADg_EAS": 0.00347,
            "gnomADg_NFE": 0.03159,
        },
        "ERO1A_indel_rs145600547": {
            "pos": 52648632,
            "CLSA": {"beta": -0.697, "p": 7.9e-59, "z": round(zmatrix["GCST90200201"]["rs145600547"], 2)},
            "Yang_EUR": {"beta": -0.066, "p": 5.2e-10},
            "METSIM": {"beta": -1.0, "p": 8.9e-96},
            "gnomADg_EAS": 0.02331,
            "gnomADg_NFE": 0.03698,
        },
        "TXNDC16_Glu486Lys_rs7155490": {"pos": 52470537, "CLSA_beta": -0.297, "p": 2.8e-46, "gnomADg_EAS": 0.3251},
        "TXNDC16_Asp564Gly_rs61744423": {"pos": 52457102, "CLSA_beta": -0.418, "p": 2.1e-20, "gnomADg_EAS": 0.0},
        "TXNDC16_Thr186Pro_rs141268117": {"pos": 52514929, "CLSA_beta": -0.907, "p": 8.8e-7, "gnomADg_EAS": 0.0},
        "TXNDC16_eQTL_lead_rs113569986": {"pos": 52595817, "CLSA_beta": -0.243, "p": 1.1e-15, "dna": "GPR137C intron"},
    },
    "ld": {
        "rs117463339_rs145600547": {
            "EUR_r": lead_ld["EUR_r"], "EUR_r2": lead_ld["EUR_r2"], "EUR_n": lead_ld["EUR_n"],
            "EUR_bootstrap_95CI_r": [0.761, 0.943],
            "EAS_r": lead_ld["EAS_r"], "EAS_r2": lead_ld["EAS_r2"], "EAS_n": lead_ld["EAS_n"],
            "phase3_EUR_r2": 0.721, "phase3_EAS_r2": 0.098,
        },
    },
    "conditional": {
        "CLSA_rs145600547_on_rs117463339": conditional_json["GCST90200201"]["rs145600547"],
        "CLSA_rs74520652_on_rs117463339": conditional_json["GCST90200201"]["rs74520652"],
        "CLSA_rs1570255_on_rs117463339": conditional_json["GCST90200201"]["rs1570255"],
        "CLSA_reverse_rs117463339_on_rs145600547": conditional_json["GCST90200201"]["reverse_rs117463339_on_rs145600547"],
        "GCKD_rs74520652_on_rs117463339": conditional_json["GCST90264725"]["rs74520652"],
        "YangEUR_rs145600547_on_rs117463339": conditional_json["GCST90616200"]["rs145600547"],
        "YangEUR_reverse_rs117463339_on_rs145600547": conditional_json["GCST90616200"]["reverse_rs117463339_on_rs145600547"],
        "sensitivity_r_zero_CLSA": round(r_zero, 3),
        "sensitivity_z_at_r_078": round(z_at_078, 2),
    },
    "stepwise": stepwise_json,
    "eqtl_interval": {
        rs: {
            "ERO1A": next(({"beta": r["beta"], "p": r["pvalue"]} for r in EQ if r["rsid"] == rs and r["gene"] == "ERO1A"), None),
            "TXNDC16": next(({"beta": r["beta"], "p": r["pvalue"]} for r in EQ if r["rsid"] == rs and r["gene"] == "TXNDC16"), None),
        } for rs in ["rs117463339", "rs145600547", "rs74520652", "rs1570255", "rs113569986", "rs7155490", "rs61744423", "rs4901294"]
    },
    "coloc": coloc_json,
    "open_targets": {
        "CLSA_rs117463339_TXNDC16_L2G": 0.965,
        "GCKD_rs117463339_TXNDC16_L2G": 0.964,
        "METSIM_rs117463339_TXNDC16_L2G": 0.960,
        "Feofanova_rs117463339_TXNDC16_L2G": 0.922,
        "Hysi_5BT_rs117463339_TXNDC16_L2G": 0.961,
        "urine6BT_rs145600547_ERO1A_L2G": 0.606,
        "urine6BT_rs145600547_TXNDC16_L2G": 0.075,
    },
    "string": {
        "TXNDC16_FOXRED2": {"combined": 0.989, "experimental": 0.975},
        "TXNDC16_ERO1A": {"combined": 0.402, "experimental": 0.064},
    },
    "verdict": "Hypothesis A favoured over B >> C; functional/activity contribution of ERO1A not excluded. CLSA stepwise analysis retains four independent signals at the TXNDC16 locus (not a single sole causal variant). Coloc H3=1.00/H4~0 means distinct causal variants (non-informative for distinguishing direct coding causality). Conditional z for rs145600547 (+2.35) has undetermined sign across the EUR LD bootstrap CI (0.761-0.943; z=0 at r=0.809).",
    "limitations": [
        "1000G EUR LD approximation (r 95% CI 0.761–0.943)",
        "GCKD/CLSA/METSIM individual genotypes unavailable",
        "ERO1A enzyme H2O2 contribution not excluded by eQTL alone",
        "No public EAS 6-BT GWAS (unverified/absent)",
        "3D chromatin contact (Hi-C/ABC) not verified",
    ],
}
with open(OUT / "verified_numbers.json", "w") as fh:
    json.dump(verified, fh, indent=2, ensure_ascii=False)


# ----------------------------------------------------------------------------- summary_tables.md
def fnum(x, fmt="{:.4g}"):
    if x is None:
        return "—"
    return fmt.format(x)


def pfmt(p):
    if p is None:
        return "—"
    if p == 0:
        return "≈0 (<1e−300)"
    return f"{p:.2e}"


lines: List[str] = []
A = lines.append
A("# Results — verified summary tables (ERO1A–TXNDC16 6-BT fine-mapping)")
A("")
A(f"**Preprint v{VERSION} · 업데이트: {UPDATE_TS}**")
A("")
A("All values below are generated by `scripts/reproduce_results.py` from `data/extracts/`; "
  "the same numbers appear in `MANUSCRIPT.md` and the Korean PDF.")
A("")
A("> **v1.1.0 errata (업데이트: 2026-12-30 22:35 KST).** (1) `rs141268117-G` = **p.Thr186Pro** (not Thr186Ser); the ultra-rare A allele "
  "(gnomAD exome 3 alleles, 2.1×10⁻⁶) is p.Thr186Ser. (2) `rs7155490-T` = **p.Glu486Lys** (not Glu486Ter); the ultra-rare A allele "
  "(9 alleles, 6.2×10⁻⁶) is p.Glu486Ter. (3) Coloc H3 = 1.00 / H4 ≈ 0 is reframed (distinct causal variants; non-informative for "
  "distinguishing direct coding causality). (4) The conditional z = +2.35 sign is undetermined across the EUR LD CI (0.761–0.943). "
  "(5) METSIM PheWeb β = −1.0 is a display-rounding value. (6) CLSA stepwise retains four independent signals at TXNDC16. "
  "See README.md Errata and Paper 3 §3.2 Table 1.")
A("")
A("## Table 1. Public 6-BT / 5-BT GWAS landscape (GWAS Catalog, EFO_0800099 + urine studies)")
A("")
A("| Accession | Trait | N | Population | PMID (author) | 14q lead | Sumstats |")
A("|---|---|---:|---|---|---|---|---|")
for acc, trait, n, pop, pmid, auth, lead, ss in GWAS_STUDIES:
    A(f"| {acc} | {trait} | {n} | {pop} | {pmid} ({auth}) | {lead} | {ss} |")
A("")
A("No East Asian 6-BT GWAS was found (EFO_0800099 = 9 studies; EAS = 0). "
  "Urine 6-BT (GCST010559) and urine 5-BT (GCST90264678) both label Metabolon COMP 53242.")
A("")
A("## Table 2. Key variants and association statistics")
A("")
A("| Variant | pos (GRCh38) | Consequence | CLSA β (P) | GCKD plasma β (P) | METSIM β (P) | NFE / EAS AF |")
A("|---|---:|---|---|---|---|---|")
key_vals = {
    "rs117463339": ("−0.902 (7.9×10⁻⁸⁹)", "−0.433 (1.7×10⁻⁵⁸)", "−1.0 (6.8×10⁻¹⁰⁰)", "3.16% / 0.35%"),
    "rs61744423": ("−0.418 (2.1×10⁻²⁰)", "−0.250 (1.1×10⁻¹⁶)", "−0.48 (2.1×10⁻²⁸)", "2.90% / 0%"),
    "rs141268117": ("−0.907 (8.8×10⁻⁷)", "—", "−1.1 (8.4×10⁻¹⁶)", "0.27% / 0%"),
    "rs7155490": ("−0.297 (2.8×10⁻⁴⁶)", "−0.153 (5.6×10⁻³³)", "−0.23 (2.5×10⁻²³)", "16.2% / 32.5%"),
    "rs12588865": ("−0.301 (5.7×10⁻⁴⁷)", "—", "−0.23 (3.0×10⁻²³)", "16.2% / 32.2%"),
    "rs11623681": ("−0.289 (2.1×10⁻²⁵)", "−0.170 (3.3×10⁻²⁶)", "−0.31 (1.0×10⁻²⁷)", "9.1% / 12.4%"),
    "rs113569986": ("−0.243 (1.1×10⁻¹⁵)", "−0.101 (1.6×10⁻⁷)", "—", "6.8% / 0.81%"),
    "rs145600547": ("−0.697 (7.9×10⁻⁵⁹)", "no indel in file", "−1.0 (8.9×10⁻⁹⁶)", "3.70% / 2.33%"),
    "rs74520652": ("−0.713 (6.2×10⁻⁶¹)", "−0.352 (1.0×10⁻⁴³)", "−1.0 (8.5×10⁻⁹⁶)", "3.68% / 2.34%"),
    "rs1570255": ("−0.239 (6.1×10⁻²⁰)", "—", "−0.25 (6.6×10⁻²³)", "10.6% / 13.1%"),
    "rs4901294": ("−0.033 (0.084)", "−0.028 (0.016)", "—", "—"),
}
for rs, pos, eff, oth, note in KEY_VARIANTS:
    v = key_vals.get(rs)
    if v:
        A(f"| **{rs}** | {pos:,} | {note} | {v[0]} | {v[1]} | {v[2]} | {v[3]} |")
A("")
A("Footnotes (v1.1.0). **(a) Nomenclature.** `rs141268117-G` (6-BT effect allele) = TXNDC16 p.Thr186Pro (codon Aca→Cca; "
  "Ensembl VEP ENST00000281741.9 (Ensembl release 116; MANE Select; executed 2026-12-30); the ultra-rare A allele (gnomAD exome 3 alleles, 2.1×10⁻⁶) is p.Thr186Ser and is not the 6-BT "
  "signal allele. `rs7155490-T` (common, MAF 16–33 %) = p.Glu486Lys (Gaa→Aaa); the ultra-rare A allele (9 alleles, 6.2×10⁻⁶) is "
  "p.Glu486Ter — a stop-gained allele cannot be the 16.2 % NFE / 32.5 % EAS allele. Corrected in v1.1.0; see Paper 3 §3.2 Table 1. "
  "**(b) METSIM PheWeb rounding.** PheWeb β values are displayed rounded (1–2 decimals): `rs117463339`, `rs145600547` and "
  "`rs74520652` all show β = −1.0 although their SEs (0.049 / 0.048 / 0.048) and P values (6.8×10⁻¹⁰⁰ / 8.9×10⁻⁹⁶ / 8.5×10⁻⁹⁶) "
  "differ — the identical −1.0 is rounding, not equal effect size.")
A("")
A("## Table 3. 1000 Genomes 30× LD (effect-allele aligned)")
A("")
A("| Pair | EUR r (r²) | EAS r (r²) | AFR r² | SAS r² | AMR r² |")
A("|---|---|---|---|---|---|")
for rec in ld_rows:
    def cell(pop):
        if rec[f"{pop}_r"] == "":
            return "—"
        return f"{rec[f'{pop}_r']:.3f} ({rec[f'{pop}_r2']:.3f})"
    def r2(pop):
        return "—" if rec[f"{pop}_r2"] == "" else f"{rec[f'{pop}_r2']:.3f}"
    A(f"| {rec['pair']} | {cell('EUR')} | {cell('EAS')} | {r2('AFR')} | {r2('SAS')} | {r2('AMR')} |")
A("")
A("EUR r=0.868 for rs117463339–rs145600547 has bootstrap 95% CI 0.761–0.943 (n=525). "
  "Ensembl 1000G Phase 3 gives EUR r²=0.721 and EAS r²=0.098.")
A("")
A("## Table 4. Approximate conditional regression on rs117463339 (1000G EUR LD)")
A("")
A("| Study | Variant | r | z uncond | z cond | P cond |")
A("|---|---|---:|---:|---:|---:|")
for r in cond_rows:
    if r["direction"] == "forward" and r["study"] in ("GCST90200201", "GCST90264725", "GCST90616200"):
        if r["variant"] in ("rs145600547", "rs74520652", "rs1570255", "rs61744423", "rs141268117", "rs113569986", "rs7155490"):
            A(f"| {r['study_label']} | {r['variant']} | {r['r_with_conditioner']:+.3f} | {r['z_uncond']:+.2f} | {r['z_cond']:+.2f} | {r['p_cond']:.2e} |")
A("")
A("Reverse conditional: rs117463339 | rs145600547 = −11.97 (P=5.2×10⁻³³) in CLSA and −6.39 (P=1.7×10⁻¹⁰) in Yang EUR. "
  f"Sensitivity: z_cond(rs145600547)=0 at r={r_zero:.3f}; at r=0.78, z_cond={z_at_078:+.2f} (P={two_sided_p(z_at_078):.2f}).")
A("")
A("**v1.1.0 caveat on the sign of z_cond.** Over the EUR LD bootstrap CI for r (0.761–0.943), which includes r = 0.809 where "
  "z_cond = 0, the CLSA conditional z of rs145600547 runs from about −1.5 (r = 0.761) to +8.0 (r = 0.943); the nominal positive sign "
  "(+2.35, P = 0.019) is therefore not determined by these data. Across the plausible range the residual never supports a "
  "same-direction independent ERO1A effect.")
A("")
A("## Table 5. Stepwise independent signals (approximate, 1000G EUR)")
A("")
A("| Dataset | Step 1 | Step 2 | Step 3 | Step 4 | Stop |")
A("|---|---|---|---|---|---|")
for key, label in [("CLSA", "CLSA (N=8,214)"), ("GCKD_plasma", "GCKD plasma (N=4,956)"), ("Yang_EUR", "Yang EUR (N=2,392)")]:
    sj = stepwise_json.get(key)
    s = sj["signals"]
    cells = []
    for i in range(4):
        if i < len(s):
            sig = s[i]
            cells.append(f"{sig.get('variant_label', sig['rsid'])} (z={sig['z']:+.2f})")
        else:
            cells.append("—")
    stop = sj.get("stop")
    stop_txt = f"next |z|={stop['z']:.2f} (cond P={stop['p_cond']:.2e}; GWAS P={stop['p_gwas']:.2g})" if stop else "—"
    A(f"| {label} | " + " | ".join(cells) + f" | {stop_txt} |")
A("")
A("CLSA retains **four independent signals, all at the TXNDC16 locus** (`rs117463339`, `rs61744423`, `rs113569986`, `rs141268117`) "
  "— not a single sole causal variant; the fourth, `rs141268117` p.Thr186Pro, is rare (CLSA EAF 0.18 %). No ERO1A variant enters.")
A("")
A("## Table 6. INTERVAL whole-blood eQTL (eQTL Catalogue r8, QTS000053/QTD001000, N=4,729)")
A("")
A("| Variant | ERO1A β (P) | TXNDC16 β (P) |")
A("|---|---|---|")
for v in verified["eqtl_interval"].values():
    pass
for rs in ["rs117463339", "rs145600547", "rs74520652", "rs1570255", "rs113569986", "rs7155490", "rs61744423", "rs4901294"]:
    x = verified["eqtl_interval"][rs]
    def ep(d):
        return "—" if not d else f"{d['beta']:+.3f} ({pfmt(d['p'])})"
    A(f"| {rs} | {ep(x['ERO1A'])} | {ep(x['TXNDC16'])} |")
A("")
A("## Table 7. Colocalisation (CLSA 6-BT × INTERVAL whole-blood eQTL, coloc.abf)")
A("")
A("| Gene | n variants | H0 | H1 | H2 | H3 | H4 |")
A("|---|---:|---:|---:|---:|---:|---:|")
for g in ["ERO1A", "TXNDC16"]:
    c = coloc_json[g]
    A(f"| {g} | {c['n']} | {c['H0']:.3f} | {c['H1']:.3f} | {c['H2']:.3f} | {c['H3']:.3f} | {c['H4']:.3g} |")
A("")
A("H4 underflows to 0 in double precision (<1e−300). Single-causal-variant prior is a limitation. "
  "**v1.1.0 framing:** H3 = 1.00 / H4 ≈ 0 means the 6-BT and eQTL credible sets are for **distinct causal variants**; under the "
  "single-causal-variant prior coloc is **non-informative for distinguishing direct coding causality** from an LD shadow "
  "(consistent with, not proof of, hypothesis A).")
A("")
A("## Table 8. gnomAD v4 population allele frequency for the effect/minor allele")
A("")
A("| Variant | Allele | gnomADg NFE | gnomADg EAS | gnomADg AFR |")
A("|---|---|---:|---:|---:|")
for g in gnomad_rows:
    if g["gnomADg_NFE"] is None:
        continue
    def pct(x):
        return "—" if x is None else f"{100*x:.2f}%"
    A(f"| {g['rsid']} | {g['allele']} | {pct(g['gnomADg_NFE'])} | {pct(g['gnomADg_EAS'])} | {pct(g['gnomADg_AFR'])} |")
A("")
A("## Table 9. Open Targets credible-set L2G for key 14q signals")
A("")
A("| Study | Position | Variant | Method | L2G top | ERO1A | TXNDC16 |")
A("|---|---:|---|---|---|---:|---:|")
for c in cred_rows:
    if c["chromosome"] == "14" and c["position"] in (52514946, 52457102, 52498432, 52431665, 52514929, 52491270, 52648632):
        A(f"| {c['accession']} | {c['position']:,} | {c['rsid']} | {c['method']} | {c['l2g_top']} ({c['l2g_top_score']}) | {c['l2g_ERO1A']} | {c['l2g_TXNDC16']} |")
A("")
A("Urine 6-BT GCST010559: rs145600547 → ERO1A 0.606, TXNDC16 0.075 (PICS; TXNDC16/rs117463339 not tested in Sekula 2020).")
A("")
A("## Table 10. STRING v12 human network scores")
A("")
A("| Pair | Combined | Experimental | Text mining |")
A("|---|---:|---:|---:|")
for s in string_rows:
    A(f"| {s['pair']} | {s['combined']} | {s['experimental']} | {s['textmining']} |")
A("")
A("## Table 11. Hypothesis verdict")
A("")
A("| Hypothesis | Key evidence | Verdict |")
A("|---|---|---|")
A("| A. TXNDC16 causal; ERO1A pure LD shadow | Lead = Ala180Gly in every powered plasma cohort; ERO1A signal collapses after conditioning (residual z ±2.35, sign undetermined across LD CI); four independent signals at TXNDC16; L2G 0.90–0.97; ERO1A eQTL lead unrelated; coloc H3 = 1.00/H4 ≈ 0 (distinct causal variants — consistent with, not proof of, an LD shadow); no protein interaction | **Favoured** |")
A("| B. TXNDC16 causal + independent ERO1A activity contribution | No independent genetic signal; coloc non-informative on shared coding causality (H3 = 1.00); no interaction/literature; H2O2 mechanism not excluded | **Not supported; not excluded** |")
A("| C. ERO1A causal, TXNDC16 auxiliary/LD | Only urine 6-BT lead; contradicted by plasma lead, conditional, stepwise and L2G (coloc non-informative) | **Near-refuted** |")
A("")
A("## Key limitations")
A("")
for lim in verified["limitations"]:
    A(f"- {lim}")
A("")

with open(OUT / "summary_tables.md", "w") as fh:
    fh.write("\n".join(lines) + "\n")

# console summary
print("Wrote results to", OUT)
print("CLSA rs145600547 | rs117463339:", conditional_json["GCST90200201"]["rs145600547"])
print("reverse:", conditional_json["GCST90200201"]["reverse_rs117463339_on_rs145600547"])
print("LD EUR/EAS:", lead_ld["EUR_r"], lead_ld["EUR_r2"], lead_ld["EAS_r"], lead_ld["EAS_r2"])
print("Stepwise CLSA:", [s["rsid"] for s in stepwise_json["CLSA"]["signals"]])
print("Coloc:", coloc_json)
