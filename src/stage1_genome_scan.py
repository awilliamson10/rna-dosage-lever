#!/usr/bin/env python3
"""
Stage 1 Genome-Wide Scan: Lever B ("Safe-to-Silence" Toxic-Allele Knockdown Atlas)
100% open data: MANE v1.5 + ClinVar GRCh38 + gnomAD v4.1 + ClinGen Dosage + GenCC.

Outputs:
  results/stage1_all_genes.tsv          - Full metrics for all protein-coding genes
  results/stage1_armB1_missense.tsv     - Candidate toxic-missense LoF-tolerant genes
  results/stage1_armB2_nmd_escape.tsv   - Candidate NMD-escape toxic-truncation genes
  results/stage1_controls_report.json   - Benchmark metrics vs naive baseline
"""
import csv
import gzip
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.metrics import roc_auc_score, average_precision_score

import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

DATA_DIR = Path("/Users/aw/projects/rna-dosage-lever/data")
RES_DIR = Path("/Users/aw/projects/rna-dosage-lever/results")
RES_DIR.mkdir(parents=True, exist_ok=True)

HIGH_CONF_REVIEW = {
    "practice guideline",
    "reviewed by expert panel",
    "criteria provided, multiple submitters, no conflicts",
    "criteria provided, single submitter",
}

RE_MISSENSE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")
RE_NONSENSE = re.compile(r"\(p\.[A-Z][a-z]{2}\d+(?:Ter|\*)\)")
RE_FRAMESHIFT = re.compile(r"\(p\.[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2})?fs")
RE_CANON_SPLICE = re.compile(r":c\.\d+[+-][12][ACGT]>")
RE_INFRAME = re.compile(r"\(p\.[A-Z][a-z]{2}\d+(?:_[A-Z][a-z]{2}\d+)?(?:del|dup|ins)\)")

# Pre-registered blind controls (from PhD Panel Round 3)
POS_TOXIC_MIS = ["MYOC", "TTR", "SOD1", "PCSK9", "SNCA", "PRNP"]
POS_NMD_ESCAPE = ["DVL1", "NOTCH2", "PPM1D", "SRCAP", "MN1", "KAT6A"]
NEG_RECESSIVE = ["CFTR", "GBA1", "GAA", "PAH", "ABCA4", "USH2A", "ATP7B", "HEXA", "SMN1", "BRCA1", "BRCA2", "HBB"]
NEG_HI = ["SCN1A", "SYNGAP1", "MECP2", "PRPF31", "HNF1A", "LDLR", "GRN", "OPA1"]


def parse_mane():
    """Parse MANE Select transcripts and exact CDS exon coordinates + NMD-escape zones."""
    print("[1/5] Parsing MANE Select summary & GFF3 exon coordinates...")
    summary = pd.read_csv(DATA_DIR / "mane_summary.txt.gz", sep="\t", dtype=str)
    select = summary[summary["MANE_status"] == "MANE Select"].copy()
    select["enst_base"] = select["Ensembl_nuc"].str.split(".").str[0]
    select["ensg_base"] = select["Ensembl_Gene"].str.split(".").str[0]

    tx_to_sym = dict(zip(select["Ensembl_nuc"], select["symbol"]))
    sym_to_mane = {}
    for _, row in select.iterrows():
        sym_to_mane[row["symbol"]] = {
            "ensg": row["ensg_base"],
            "enst": row["enst_base"],
            "enst_ver": row["Ensembl_nuc"],
            "refseq_nuc": row["RefSeq_nuc"],
            "strand": row["chr_strand"],
            "chr": row["GRCh38_chr"],
        }

    # Collect CDS intervals per MANE Select transcript
    tx_cds = defaultdict(list)
    with gzip.open(DATA_DIR / "mane_ensembl.gff.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            attrs = parts[8]
            m = re.search(r"transcript_id=([^;]+)", attrs)
            if not m:
                continue
            tx = m.group(1)
            if tx not in tx_to_sym:
                continue
            start, end = int(parts[3]), int(parts[4])
            strand = parts[6]
            tx_cds[tx].append((start, end, strand))

    gene_exons = {}
    for tx, cds_list in tx_cds.items():
        sym = tx_to_sym[tx]
        strand = cds_list[0][2]
        # Order 5' -> 3' in transcription direction
        if strand == "+":
            ordered = sorted([(s, e) for s, e, _ in cds_list], key=lambda x: x[0])
        else:
            ordered = sorted([(s, e) for s, e, _ in cds_list], key=lambda x: x[0], reverse=True)

        total_cds_len = sum(e - s + 1 for s, e in ordered)
        n_cds_exons = len(ordered)

        # Compute exact NMD-escape length (last CDS exon + up to 55 bp from 3' end of penultimate CDS exon)
        if n_cds_exons == 1:
            nmd_esc_len = total_cds_len
        else:
            last_s, last_e = ordered[-1]
            pen_s, pen_e = ordered[-2]
            last_len = last_e - last_s + 1
            pen_len = pen_e - pen_s + 1
            nmd_esc_len = last_len + min(55, pen_len)

        # Internal splice boundaries (exclude first 5' start and final 3' stop)
        internal_edges = set()
        for idx, (s, e) in enumerate(ordered):
            if strand == "+":
                if idx > 0:
                    internal_edges.add(s)
                if idx < n_cds_exons - 1:
                    internal_edges.add(e)
            else:
                if idx > 0:
                    internal_edges.add(e)
                if idx < n_cds_exons - 1:
                    internal_edges.add(s)

        gene_exons[sym] = {
            "strand": strand,
            "exons": ordered,
            "n_cds_exons": n_cds_exons,
            "total_cds_len": total_cds_len,
            "nmd_escape_cds_frac": nmd_esc_len / total_cds_len if total_cds_len > 0 else 1.0,
            "internal_edges": internal_edges,
        }

    print(f"      Mapped MANE Select CDS exon geometry for {len(gene_exons):,} genes.")
    return sym_to_mane, gene_exons


def classify_ptc_nmd_escape(pos: int, exon_info: dict):
    """Return True if PTC genomic position falls in last CDS exon or <=55bp before final exon-exon junction."""
    exons = exon_info["exons"]
    strand = exon_info["strand"]
    n = len(exons)
    if n == 1:
        return True
    # Last coding exon
    ls, le = exons[-1]
    if ls - 3 <= pos <= le + 3:
        return True
    # Penultimate coding exon within 55 bp of 3' splice boundary
    ps, pe = exons[-2]
    if ps <= pos <= pe:
        if strand == "+":
            return (pe - pos) <= 55
        else:
            return (pos - ps) <= 55
    # Check if inside any earlier exon
    for s, e in exons[:-1]:
        if s - 3 <= pos <= e + 3:
            return False
    # If slightly outside CDS (e.g. near last exon), fall back to nearest exon
    dists = [min(abs(pos - s), abs(pos - e)) for s, e in exons]
    nearest_idx = int(np.argmin(dists))
    return nearest_idx == n - 1


def is_near_splice_edge(pos: int, exon_info: dict, margin: int = 3) -> bool:
    for edge in exon_info["internal_edges"]:
        if abs(pos - edge) <= margin:
            return True
    return False


def parse_clinvar(gene_exons: dict):
    """Stream ClinVar variant_summary.txt.gz and aggregate GRCh38 germline P/LP variants per gene."""
    print("[2/5] Streaming ClinVar GRCh38 germline P/LP variants...")
    stats = defaultdict(lambda: {
        "n_plp_total": 0,
        "n_mis": 0,
        "n_mis_non_edge": 0,
        "n_mis_splice_edge": 0,
        "mis_aa_positions": set(),
        "n_ptc_total": 0,
        "n_ptc_nmd_trigger": 0,
        "n_ptc_nmd_escape": 0,
        "n_splice_lof": 0,
        "n_inframe": 0,
        "phenotypes": Counter(),
        "n_multistar_mis": 0,
        "n_multistar_ptc_esc": 0,
    })

    seen_var_ids = set()
    kept = 0
    with gzip.open(DATA_DIR / "clinvar_variant_summary.txt.gz", "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["Assembly"] != "GRCh38":
                continue
            clinsig = row["ClinicalSignificance"]
            if "Pathogenic" not in clinsig and "Likely pathogenic" not in clinsig:
                continue
            if "Conflicting" in clinsig or "Benign" in clinsig:
                continue
            rev = row["ReviewStatus"]
            if rev not in HIGH_CONF_REVIEW:
                continue
            origin = row["OriginSimple"].lower()
            if "germline" not in origin:
                continue
            sym = row["GeneSymbol"]
            if not sym or sym == "-" or ";" in sym or sym not in gene_exons:
                continue
            vid = row["VariationID"]
            if vid in seen_var_ids:
                continue
            seen_var_ids.add(vid)

            name = row["Name"]
            try:
                pos = int(row["Start"])
            except ValueError:
                continue

            g = stats[sym]
            g["n_plp_total"] += 1
            kept += 1
            multistar = rev != "criteria provided, single submitter"

            # Record top meaningful phenotypes
            for ph in row["PhenotypeList"].replace(";", "|").split("|"):
                ph = ph.strip()
                if ph and ph.lower() not in {"not provided", "not specified", "see cases"}:
                    g["phenotypes"][ph] += 1

            exon_info = gene_exons[sym]

            # Classify consequence
            if RE_NONSENSE.search(name) or RE_FRAMESHIFT.search(name):
                g["n_ptc_total"] += 1
                if classify_ptc_nmd_escape(pos, exon_info):
                    g["n_ptc_nmd_escape"] += 1
                    if multistar:
                        g["n_multistar_ptc_esc"] += 1
                else:
                    g["n_ptc_nmd_trigger"] += 1
            elif RE_CANON_SPLICE.search(name):
                g["n_splice_lof"] += 1
            else:
                m_mis = RE_MISSENSE.search(name)
                if m_mis and m_mis.group(1) != m_mis.group(3) and m_mis.group(3) != "Ter":
                    aa_pos = int(m_mis.group(2))
                    g["n_mis"] += 1
                    if multistar:
                        g["n_multistar_mis"] += 1
                    if is_near_splice_edge(pos, exon_info, margin=3):
                        g["n_mis_splice_edge"] += 1
                    else:
                        g["n_mis_non_edge"] += 1
                        g["mis_aa_positions"].add(aa_pos)
                elif RE_INFRAME.search(name):
                    g["n_inframe"] += 1

    print(f"      Processed {kept:,} unique high-confidence GRCh38 germline P/LP variants across {len(stats):,} genes.")
    return stats


def parse_gnomad():
    print("[3/5] Parsing gnomAD v4.1 constraint metrics...")
    cols = [
        "gene", "gene_id", "transcript", "canonical", "mane_select",
        "lof.obs", "lof.exp", "lof.oe", "lof.oe_ci.upper", "lof.pLI", "lof.pNull", "lof.pRec",
        "mis.obs", "mis.exp", "mis.oe", "mis.z_score", "cds_length", "constraint_flags"
    ]
    df = pd.read_csv(DATA_DIR / "gnomad_v4.1_constraint.tsv", sep="\t", usecols=cols, low_memory=False)
    df["mane_select"] = df["mane_select"].astype(str).str.lower() == "true"
    df["canonical"] = df["canonical"].astype(str).str.lower() == "true"
    df = df.sort_values(by=["mane_select", "canonical", "cds_length"], ascending=[False, False, False])
    df = df.drop_duplicates(subset=["gene"], keep="first").set_index("gene")
    print(f"      Loaded gnomAD v4.1 constraint for {len(df):,} unique genes.")
    return df


def parse_clingen_and_gencc():
    print("[4/5] Parsing ClinGen dosage sensitivity & GenCC inheritance modes...")
    # ClinGen
    clingen_rows = []
    with open(DATA_DIR / "clingen_dosage.tsv") as f:
        header = None
        for line in f:
            if line.startswith("#Gene Symbol"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not header:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 14:
                clingen_rows.append({
                    "gene": parts[0],
                    "clingen_hi": parts[4],
                    "clingen_ts": parts[12],
                })
    clingen = pd.DataFrame(clingen_rows).drop_duplicates("gene").set_index("gene")

    # GenCC (valid curations only)
    gencc = pd.read_csv(DATA_DIR / "gencc_submissions.tsv", sep="\t", low_memory=False)
    valid_cls = {"Definitive", "Strong", "Moderate"}
    gencc_v = gencc[gencc["classification_title"].isin(valid_cls)]

    gencc_map = {}
    for sym, grp in gencc_v.groupby("gene_symbol"):
        mois = set(grp["moi_title"].dropna().astype(str))
        has_ad = any("Autosomal dominant" in m for m in mois)
        has_ar = any("Autosomal recessive" in m for m in mois)
        has_xl = any("X-linked" in m for m in mois)
        diseases = list(dict.fromkeys(grp["disease_title"].dropna().astype(str)))[:3]
        gencc_map[sym] = {
            "gencc_has_AD": has_ad,
            "gencc_has_AR": has_ar,
            "gencc_has_XL": has_xl,
            "gencc_moi": "|".join(sorted(mois))[:80],
            "gencc_diseases": " ; ".join(diseases)[:180],
        }
    print(f"      ClinGen curated: {len(clingen):,} genes | GenCC Moderate+ curated: {len(gencc_map):,} genes.")
    return clingen, gencc_map


def main():
    sym_to_mane, gene_exons = parse_mane()
    cv_stats = parse_clinvar(gene_exons)
    gnomad = parse_gnomad()
    clingen, gencc_map = parse_clingen_and_gencc()

    print("[5/5] Integrating genome-wide table & evaluating blind controls vs naive baseline...")
    rows = []
    for sym, ex in gene_exons.items():
        mane = sym_to_mane[sym]
        cv = cv_stats.get(sym)
        gn = gnomad.loc[sym] if sym in gnomad.index else None
        cg = clingen.loc[sym] if sym in clingen.index else None
        gc = gencc_map.get(sym, {})

        n_plp = cv["n_plp_total"] if cv else 0
        n_mis = cv["n_mis"] if cv else 0
        n_mis_ne = cv["n_mis_non_edge"] if cv else 0
        n_mis_edge = cv["n_mis_splice_edge"] if cv else 0
        n_ptc = cv["n_ptc_total"] if cv else 0
        n_ptc_trig = cv["n_ptc_nmd_trigger"] if cv else 0
        n_ptc_esc = cv["n_ptc_nmd_escape"] if cv else 0
        n_spl = cv["n_splice_lof"] if cv else 0
        n_inframe = cv["n_inframe"] if cv else 0
        # For single-exon genes, ALL truncations are regular LoF (there is no NMD-trigger vs NMD-escape contrast)
        if ex["n_cds_exons"] == 1:
            n_true_lof = n_ptc + n_spl
        else:
            n_true_lof = n_ptc_trig + n_spl
        n_ms_mis = cv["n_multistar_mis"] if cv else 0
        n_ms_esc = cv["n_multistar_ptc_esc"] if cv else 0
        mis_aa_pos = sorted(cv["mis_aa_positions"]) if cv else []

        # 1D linear clustering check (normalized IQR of missense AA positions across protein length)
        prot_len = max(1, ex["total_cds_len"] // 3)
        if len(mis_aa_pos) >= 3:
            q75, q25 = np.percentile(mis_aa_pos, [75, 25])
            mis_1d_span_frac = (q75 - q25) / prot_len
        else:
            mis_1d_span_frac = np.nan

        # Ratios
        mis_frac = n_mis_ne / (n_mis_ne + n_true_lof) if (n_mis_ne + n_true_lof) > 0 else 0.0
        mis_to_lof = n_mis_ne / (n_true_lof + 1.0)
        nmd_esc_frac = n_ptc_esc / n_ptc if n_ptc > 0 else 0.0

        # Exact binomial test for NMD-escape concentration (multi-exon genes only)
        if ex["n_cds_exons"] > 1 and n_ptc >= 2 and 0 < ex["nmd_escape_cds_frac"] < 1:
            nmd_esc_pval = float(binomtest(n_ptc_esc, n_ptc, ex["nmd_escape_cds_frac"], alternative="greater").pvalue)
        else:
            nmd_esc_pval = 1.0

        loeuf = float(gn["lof.oe_ci.upper"]) if (gn is not None and pd.notna(gn["lof.oe_ci.upper"])) else np.nan
        lof_oe = float(gn["lof.oe"]) if (gn is not None and pd.notna(gn["lof.oe"])) else np.nan
        pli = float(gn["lof.pLI"]) if (gn is not None and pd.notna(gn["lof.pLI"])) else np.nan
        mis_z = float(gn["mis.z_score"]) if (gn is not None and pd.notna(gn["mis.z_score"])) else np.nan
        lof_obs = float(gn["lof.obs"]) if (gn is not None and pd.notna(gn["lof.obs"])) else np.nan
        lof_exp = float(gn["lof.exp"]) if (gn is not None and pd.notna(gn["lof.exp"])) else np.nan

        cg_hi = str(cg["clingen_hi"]) if cg is not None else ""
        cg_ts = str(cg["clingen_ts"]) if cg is not None else ""
        has_ad = bool(gc.get("gencc_has_AD", False))
        has_ar = bool(gc.get("gencc_has_AR", False))
        has_xl = bool(gc.get("gencc_has_XL", False))

        # Flags for safety exclusion
        is_hi_curated = cg_hi in {"2", "3"}
        is_ar_curated = (cg_hi == "30") or (has_ar and not has_ad)
        is_pure_ar = has_ar and not has_ad

        # Top ClinVar phenotypes
        top_phenos = " ; ".join([p for p, _ in cv["phenotypes"].most_common(3)])[:180] if cv else ""

        # --- SCORING ---
        # 1) Naive Panel Baseline: LOEUF > 0.6 + ClinVar count
        loeuf_safe_val = loeuf if pd.notna(loeuf) else 0.0
        naive_score = (1.0 if loeuf_safe_val >= 0.6 else 0.0) * math.log1p(n_plp)
        naive_cont = min(loeuf_safe_val, 2.0) * math.log1p(n_mis)

        # 2) Mechanistic Arm B1 Score (Toxic-Missense LoF-Tolerant)
        # Rewards: high missense dominance over true NMD-triggering LoF, LoF tolerance (LOEUF),
        # AD curation (penalizes pure AR & curated HI), multiple non-edge pathogenic missense variants
        if is_hi_curated or is_pure_ar or (cg_hi == "30" and not has_ad):
            safety_mult = 0.05
        else:
            # Smooth tolerance ramp peaking above LOEUF 0.7
            safety_mult = 1.0 / (1.0 + math.exp(-5.0 * (loeuf_safe_val - 0.65)))
            if has_ar:  # both AD and AR -> partial penalty (recessive loss may have phenotype!)
                safety_mult *= 0.45

        arm_b1_score = safety_mult * (mis_frac ** 2) * math.log1p(n_mis_ne) * (1.3 if has_ad else 0.85)
        if n_mis_ne < 2:
            arm_b1_score *= 0.1

        # 3) Mechanistic Arm B2 Score (NMD-Escape Toxic Truncation)
        # Rewards: multi-exon gene with strong binomial enrichment of PTCs in last exon / <55bp penultimate
        nmd_logp = min(-math.log10(max(nmd_esc_pval, 1e-30)), 15.0)
        arm_b2_raw = (nmd_esc_frac ** 2) * math.log1p(n_ptc_esc) * math.log1p(nmd_logp) if ex["n_cds_exons"] > 1 else 0.0
        arm_b2_safe = arm_b2_raw * (0.2 + 0.8 * safety_mult)

        # Combined Stage-1 Lever B score
        combined_score = max(arm_b1_score, arm_b2_raw * 0.65)

        rows.append({
            "gene": sym,
            "ensg": mane["ensg"],
            "enst": mane["enst"],
            "chr": mane["chr"],
            "n_cds_exons": ex["n_cds_exons"],
            "prot_len": prot_len,
            "nmd_escape_cds_frac": round(ex["nmd_escape_cds_frac"], 4),
            "loeuf": round(loeuf, 4) if pd.notna(loeuf) else np.nan,
            "lof_oe": round(lof_oe, 4) if pd.notna(lof_oe) else np.nan,
            "pli": round(pli, 4) if pd.notna(pli) else np.nan,
            "mis_z": round(mis_z, 3) if pd.notna(mis_z) else np.nan,
            "lof_obs": lof_obs,
            "lof_exp": round(lof_exp, 2) if pd.notna(lof_exp) else np.nan,
            "clingen_hi": cg_hi,
            "clingen_ts": cg_ts,
            "gencc_has_AD": has_ad,
            "gencc_has_AR": has_ar,
            "gencc_has_XL": has_xl,
            "gencc_moi": gc.get("gencc_moi", ""),
            "n_plp_total": n_plp,
            "n_mis": n_mis,
            "n_mis_non_edge": n_mis_ne,
            "n_mis_splice_edge": n_mis_edge,
            "n_multistar_mis": n_ms_mis,
            "n_ptc_total": n_ptc,
            "n_ptc_nmd_trigger": n_ptc_trig,
            "n_ptc_nmd_escape": n_ptc_esc,
            "n_multistar_ptc_esc": n_ms_esc,
            "n_splice_lof": n_spl,
            "n_true_lof": n_true_lof,
            "n_inframe": n_inframe,
            "mis_frac": round(mis_frac, 4),
            "mis_to_lof": round(mis_to_lof, 3),
            "mis_1d_span_frac": round(mis_1d_span_frac, 4) if pd.notna(mis_1d_span_frac) else np.nan,
            "nmd_esc_frac": round(nmd_esc_frac, 4),
            "nmd_esc_pval": nmd_esc_pval,
            "naive_score": round(naive_score, 4),
            "naive_cont": round(naive_cont, 4),
            "arm_b1_score": round(arm_b1_score, 4),
            "arm_b2_raw": round(arm_b2_raw, 4),
            "arm_b2_safe": round(arm_b2_safe, 4),
            "combined_score": round(combined_score, 4),
            "mis_aa_positions": ",".join(map(str, mis_aa_pos[:200])),
            "clinvar_phenotypes": top_phenos,
            "gencc_diseases": gc.get("gencc_diseases", ""),
        })

    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "stage1_all_genes.tsv", sep="\t", index=False)

    # Filter Arm B1: High-confidence Toxic-Missense LoF-Tolerant candidates
    arm_b1 = df[
        (df["loeuf"] >= 0.60)
        & (df["n_mis_non_edge"] >= 3)
        & (df["mis_frac"] >= 0.75)
        & (~df["clingen_hi"].isin(["2", "3"]))
        & (~((df["gencc_has_AR"]) & (~df["gencc_has_AD"])))
        & (~((df["clingen_hi"] == "30") & (~df["gencc_has_AD"])))
    ].sort_values("arm_b1_score", ascending=False)
    arm_b1.to_csv(RES_DIR / "stage1_armB1_missense.tsv", sep="\t", index=False)

    # Filter Arm B2: NMD-Escape Toxic Truncation candidates (multi-exon)
    arm_b2 = df[
        (df["n_cds_exons"] > 1)
        & (df["n_ptc_nmd_escape"] >= 3)
        & (df["nmd_esc_frac"] >= 0.65)
        & (df["nmd_esc_pval"] < 0.01)
    ].sort_values("arm_b2_raw", ascending=False)
    arm_b2.to_csv(RES_DIR / "stage1_armB2_nmd_escape.tsv", sep="\t", index=False)

    # Evaluate Blind Positive vs Negative Controls
    all_pos = set(POS_TOXIC_MIS + POS_NMD_ESCAPE)
    all_neg = set(NEG_RECESSIVE + NEG_HI)
    ctrl_df = df[df["gene"].isin(all_pos | all_neg)].copy()
    ctrl_df["label"] = ctrl_df["gene"].isin(all_pos).astype(int)
    ctrl_df["group"] = ctrl_df["gene"].map(
        lambda g: "POS_TOXIC_MIS" if g in POS_TOXIC_MIS else (
            "POS_NMD_ESCAPE" if g in POS_NMD_ESCAPE else (
                "NEG_RECESSIVE" if g in NEG_RECESSIVE else "NEG_HI"
            )
        )
    )

    auroc_naive = roc_auc_score(ctrl_df["label"], ctrl_df["naive_score"])
    auroc_naive_cont = roc_auc_score(ctrl_df["label"], ctrl_df["naive_cont"])
    auroc_mech = roc_auc_score(ctrl_df["label"], ctrl_df["combined_score"])
    ap_naive = average_precision_score(ctrl_df["label"], ctrl_df["naive_score"])
    ap_mech = average_precision_score(ctrl_df["label"], ctrl_df["combined_score"])

    # Arm B1 specific AUROC (Toxic-Mis positives vs all negatives)
    b1_ctrl = ctrl_df[ctrl_df["group"].isin(["POS_TOXIC_MIS", "NEG_RECESSIVE", "NEG_HI"])]
    auroc_b1_naive = roc_auc_score(b1_ctrl["label"], b1_ctrl["naive_score"])
    auroc_b1_mech = roc_auc_score(b1_ctrl["label"], b1_ctrl["arm_b1_score"])

    # Arm B2 specific AUROC (NMD-Escape positives vs all negatives)
    b2_ctrl = ctrl_df[ctrl_df["group"].isin(["POS_NMD_ESCAPE", "NEG_RECESSIVE", "NEG_HI"])]
    auroc_b2_naive = roc_auc_score(b2_ctrl["label"], b2_ctrl["naive_score"])
    auroc_b2_mech = roc_auc_score(b2_ctrl["label"], b2_ctrl["arm_b2_raw"])

    report = {
        "n_total_genes": len(df),
        "n_armB1_candidates": len(arm_b1),
        "n_armB2_candidates": len(arm_b2),
        "n_armB2_lof_tolerant": int((arm_b2["loeuf"] >= 0.60).sum()),
        "auroc_overall_naive": round(float(auroc_naive), 4),
        "auroc_overall_naive_cont": round(float(auroc_naive_cont), 4),
        "auroc_overall_mechanistic": round(float(auroc_mech), 4),
        "ap_overall_naive": round(float(ap_naive), 4),
        "ap_overall_mechanistic": round(float(ap_mech), 4),
        "auroc_armB1_naive": round(float(auroc_b1_naive), 4),
        "auroc_armB1_mechanistic": round(float(auroc_b1_mech), 4),
        "auroc_armB2_naive": round(float(auroc_b2_naive), 4),
        "auroc_armB2_mechanistic": round(float(auroc_b2_mech), 4),
    }
    with open(RES_DIR / "stage1_controls_report.json", "w") as f:
        json.dump(report, f, indent=2)

    print("\n================ STAGE 1 BENCHMARK REPORT ================")
    for k, v in report.items():
        print(f"  {k:32s}: {v}")

    print("\n--- Blind Control Breakdown ---")
    show_cols = ["gene", "group", "loeuf", "n_mis_non_edge", "n_true_lof", "mis_frac", "n_ptc_nmd_escape", "nmd_esc_frac", "nmd_esc_pval", "gencc_has_AD", "gencc_has_AR", "naive_score", "combined_score"]
    print(ctrl_df.sort_values(["group", "combined_score"], ascending=[True, False])[show_cols].to_string(index=False))

    print("\n--- Top 25 Arm B1 Candidates (Toxic-Missense LoF-Tolerant) ---")
    b1_cols = ["gene", "loeuf", "lof_oe", "n_mis_non_edge", "n_true_lof", "mis_frac", "mis_1d_span_frac", "gencc_has_AD", "gencc_has_AR", "arm_b1_score", "clinvar_phenotypes"]
    print(arm_b1[b1_cols].head(25).to_string(index=False))

    print("\n--- Top 25 Arm B2 Candidates (NMD-Escape Toxic Truncation) ---")
    b2_cols = ["gene", "loeuf", "n_cds_exons", "n_ptc_nmd_escape", "n_ptc_nmd_trigger", "nmd_esc_frac", "nmd_esc_pval", "gencc_has_AD", "arm_b2_raw", "clinvar_phenotypes"]
    print(arm_b2[b2_cols].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
