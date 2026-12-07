#!/usr/bin/env python3
"""
Lever A (Volume-UP): Proteostasis- & Overdose-Gated Poison-Exon ASO Atlas.
Integrates 100% open datasets:
  - dgaolab/Poison_Exon_Landscape (~9,814 filtered human poison exons + GTEx Brain Cortex & Liver PSI)
  - Collins et al. (2022) pHaplo & pTriplo dosage sensitivity
  - Schukken & Sheltzer (Genome Research) empirical CCLE/DepMap RNA->Protein dosage buffering
  - ClinGen Dosage Sensitivity + gnomAD v4.1 LOEUF + ClinVar P/LP LoF + GenCC inheritance

Key scientific question:
  Of all haploinsufficient disease genes harboring active Brain/Liver poison exons,
  what fraction are secretly OVERDOSE TRAPS (high pTriplo) or PROTEOSTASIS-BUFFERED TRAPS
  ("IKEA table legs" where protein does not scale with mRNA) — and which clean,
  non-buffered, overdose-safe targets survive?
"""
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

DATA_A = Path("/Users/aw/projects/rna-dosage-lever/data/leverA")
RES_DIR = Path("/Users/aw/projects/rna-dosage-lever/results")


def compute_tissue_psi(num_path: Path, den_path: Path, prefix: str, min_cov: int = 20):
    num = pd.read_csv(num_path, sep="\t", index_col=0)
    den = pd.read_csv(den_path, sep="\t", index_col=0)
    common = num.index.intersection(den.index)
    num = num.loc[common].values.astype(float)
    den = den.loc[common].values.astype(float)

    tot = num + den
    valid = tot >= min_cov
    with np.errstate(divide="ignore", invalid="ignore"):
        psi = np.where(valid, num / tot, np.nan)

    n_valid = np.sum(valid, axis=1)
    med_psi = np.nanmedian(psi, axis=1)
    mean_psi = np.nanmean(psi, axis=1)
    p90_psi = np.nanpercentile(psi, 90, axis=1)
    med_cov = np.nanmedian(np.where(valid, tot, np.nan), axis=1)

    return pd.DataFrame({
        "spliceID": common,
        f"{prefix}_n_donors": n_valid,
        f"{prefix}_med_cov": np.round(med_cov, 1),
        f"{prefix}_med_psi": np.round(med_psi, 4),
        f"{prefix}_mean_psi": np.round(mean_psi, 4),
        f"{prefix}_p90_psi": np.round(p90_psi, 4),
    }).set_index("spliceID")


def main():
    print("[1/5] Loading poison exons & computing GTEx Brain Cortex & Liver inclusion PSI...")
    pe = pd.read_csv(DATA_A / "poison_exons_gencode_filtered.txt", sep="\t", low_memory=False)
    pe["ensg"] = pe["spliceID"].str.split("@").str[0]
    pe["gene"] = pe["spliceID"].str.split("@").str[1]
    pe["pe_coords"] = pe["spliceID"].str.split("@").str[2]

    brain_psi = compute_tissue_psi(
        DATA_A / "gtex_brain_cortex_pe_num.tab.gz",
        DATA_A / "gtex_brain_cortex_pe_den.tab.gz",
        "brain",
    )
    liver_psi = compute_tissue_psi(
        DATA_A / "gtex_liver_pe_num.tab.gz",
        DATA_A / "gtex_liver_pe_den.tab.gz",
        "liver",
    )
    pe = pe.merge(brain_psi, left_on="spliceID", right_index=True, how="left")
    pe = pe.merge(liver_psi, left_on="spliceID", right_index=True, how="left")
    print(f"      Loaded {len(pe):,} filtered poison exons across {pe['gene'].nunique():,} genes.")

    print("[2/5] Loading Collins 2022 pHaplo/pTriplo & Schukken/Sheltzer empirical protein dosage buffering...")
    collins = pd.read_csv(DATA_A / "collins_2022_dosage_sensitivity.tsv.gz", sep="\t")
    collins = collins.rename(columns={"#gene": "gene"}).drop_duplicates("gene").set_index("gene")

    sch = pd.read_csv(DATA_A / "kschukken__RNA.Protein_GeneCN_Correlation_Pvalue_min10points_3Cat.csv")
    sch = sch.rename(columns={"Approved_Symbol": "gene"}).dropna(subset=["gene"])
    # Keep row with strongest RNA correlation if duplicate gene symbol
    sch = sch.sort_values("RNA.Gene.Corr", ascending=False).drop_duplicates("gene", keep="first").set_index("gene")

    print("[3/5] Merging with Stage-1 human Mendelian genetics table (ClinGen, gnomAD, ClinVar, GenCC)...")
    s1 = pd.read_csv(RES_DIR / "stage1_all_genes.tsv", sep="\t", low_memory=False).set_index("gene")

    pe = pe.join(collins[["pHaplo", "pTriplo"]], on="gene")
    pe = pe.join(
        sch[["RNA.Gene.Corr", "Protein.Gene.Corr", "Category.RNA", "Category.Protein"]],
        on="gene",
    )
    pe = pe.join(
        s1[["loeuf", "pli", "clingen_hi", "clingen_ts", "gencc_has_AD", "gencc_has_AR", "n_true_lof", "n_mis_non_edge", "clinvar_phenotypes", "gencc_diseases"]],
        on="gene",
    )

    # Classify Empirical Proteostasis Buffering ("IKEA Table-Leg Filter")
    def classify_buffering(row):
        rc = row["RNA.Gene.Corr"]
        pc = row["Protein.Gene.Corr"]
        cr = row["Category.RNA"]
        cp = row["Category.Protein"]
        if pd.isna(rc) or pd.isna(pc):
            return "UNMEASURED_IN_CCLE"
        if cp in ("Strong", "Weak") and pc >= 0.22:
            return "SCALES_CLEANLY"
        if (cr == "Strong" and cp == "NS") or (rc >= 0.30 and pc < 0.12):
            return "BUFFERED_TRAP"
        if pc >= 0.15:
            return "MODERATE_SCALING"
        return "LOW_CORR_OR_NOISY"

    pe["buffering_class"] = pe.apply(classify_buffering, axis=1)

    # Classify Overdose Safety (pTriplo + ClinGen TS)
    def classify_overdose(row):
        ts = str(row["clingen_ts"]) if pd.notna(row["clingen_ts"]) else ""
        pt = row["pTriplo"]
        if ts in ("2", "3") or (pd.notna(pt) and pt >= 0.75):
            return "OVERDOSE_DANGER"
        if pd.notna(pt) and pt >= 0.50:
            return "OVERDOSE_CAUTION"
        if pd.notna(pt) and pt < 0.50:
            return "OVERDOSE_SAFE"
        return "OVERDOSE_UNKNOWN"

    pe["overdose_class"] = pe.apply(classify_overdose, axis=1)

    # Identify true Haploinsufficient Mendelian disease genes (not pure recessive!)
    pe["is_HI_disease_gene"] = (
        (pe["clingen_hi"].astype(str).isin(["2", "3"]))
        | (
            (pe["pHaplo"].fillna(0) >= 0.86)
            & (pe["loeuf"].fillna(9) < 0.55)
            & (pe["n_true_lof"].fillna(0) >= 3)
            & (~((pe["gencc_has_AR"] == True) & (pe["gencc_has_AD"] != True)))
        )
    )

    # Active poison exon in Brain Cortex OR Liver (>= 20 donors with >=20 junction reads, median PSI >= 0.015 or p90 >= 0.04)
    pe["active_in_brain"] = (pe["brain_n_donors"].fillna(0) >= 20) & ((pe["brain_med_psi"].fillna(0) >= 0.015) | (pe["brain_p90_psi"].fillna(0) >= 0.05))
    pe["active_in_liver"] = (pe["liver_n_donors"].fillna(0) >= 20) & ((pe["liver_med_psi"].fillna(0) >= 0.015) | (pe["liver_p90_psi"].fillna(0) >= 0.05))
    pe["active_target_organ"] = pe["active_in_brain"] | pe["active_in_liver"]

    pe["max_organ_med_psi"] = np.nanmax(
        np.vstack([pe["brain_med_psi"].fillna(0).values, pe["liver_med_psi"].fillna(0).values]),
        axis=0,
    )
    pe["active_organs"] = pe.apply(
        lambda r: "|".join([o for o, f in [("Brain", r["active_in_brain"]), ("Liver", r["active_in_liver"])] if f]),
        axis=1,
    )

    # Rank best poison exon per HI gene
    hi_pe = pe[pe["is_HI_disease_gene"] & pe["active_target_organ"]].copy()

    # Composite Lever A score: rewards high conservation (PEavgPhyloP), measurable organ PSI, overdose safety, non-buffered protein scaling, LoF disease burden
    def score_pe(r):
        psi = max(r["max_organ_med_psi"], 0.005)
        phylop = max(float(r["PEavgPhyloP"]) if pd.notna(r["PEavgPhyloP"]) else 0.0, 0.0)
        lof_w = math.log1p(r["n_true_lof"] if pd.notna(r["n_true_lof"]) else 0)
        ov_mult = {"OVERDOSE_SAFE": 1.3, "OVERDOSE_CAUTION": 0.75, "OVERDOSE_UNKNOWN": 0.8, "OVERDOSE_DANGER": 0.15}[r["overdose_class"]]
        buf_mult = {"SCALES_CLEANLY": 1.35, "MODERATE_SCALING": 1.05, "UNMEASURED_IN_CCLE": 0.95, "LOW_CORR_OR_NOISY": 0.75, "BUFFERED_TRAP": 0.20}[r["buffering_class"]]
        return round(math.log1p(psi * 50.0) * (1.0 + 0.35 * min(phylop, 6.0)) * (0.5 + 0.3 * lof_w) * ov_mult * buf_mult, 4)

    hi_pe["leverA_score"] = hi_pe.apply(score_pe, axis=1)
    hi_pe_gene = hi_pe.sort_values("leverA_score", ascending=False).drop_duplicates("gene", keep="first")

    pe.to_csv(RES_DIR / "leverA_all_poison_exons_annotated.tsv", sep="\t", index=False)
    hi_pe_gene.to_csv(RES_DIR / "leverA_HI_genes_best_poison_exon.tsv", sep="\t", index=False)

    # Quantify the Trap Funnel! (Huge original finding!)
    n_hi_genes_with_active_pe = len(hi_pe_gene)
    n_overdose_danger = int((hi_pe_gene["overdose_class"] == "OVERDOSE_DANGER").sum())
    n_buffered_trap = int((hi_pe_gene["buffering_class"] == "BUFFERED_TRAP").sum())
    n_either_trap = int(((hi_pe_gene["overdose_class"] == "OVERDOSE_DANGER") | (hi_pe_gene["buffering_class"] == "BUFFERED_TRAP")).sum())
    n_measured_ccle = int((hi_pe_gene["buffering_class"] != "UNMEASURED_IN_CCLE").sum())
    n_buffered_of_measured = int((hi_pe_gene["buffering_class"] == "BUFFERED_TRAP").sum())

    clean_winners = hi_pe_gene[
        (hi_pe_gene["overdose_class"] == "OVERDOSE_SAFE")
        & (hi_pe_gene["buffering_class"].isin(["SCALES_CLEANLY", "MODERATE_SCALING", "UNMEASURED_IN_CCLE"]))
        & (hi_pe_gene["PEavgPhyloP"].fillna(0) >= 0.5)
    ].sort_values("leverA_score", ascending=False)
    clean_winners.to_csv(RES_DIR / "leverA_clean_safe_unbuffered_winners.tsv", sep="\t", index=False)

    clean_empirically_scaling = clean_winners[clean_winners["buffering_class"].isin(["SCALES_CLEANLY", "MODERATE_SCALING"])]

    summary = {
        "total_poison_exons": len(pe),
        "hi_disease_genes_with_active_brain_or_liver_PE": n_hi_genes_with_active_pe,
        "killed_by_overdose_danger_pTriplo_ge_0.75": n_overdose_danger,
        "pct_killed_by_overdose_danger": round(100.0 * n_overdose_danger / max(1, n_hi_genes_with_active_pe), 1),
        "measured_in_CCLE_proteomics": n_measured_ccle,
        "killed_by_proteostasis_buffering_IKEA_trap": n_buffered_of_measured,
        "pct_of_measured_killed_by_buffering": round(100.0 * n_buffered_of_measured / max(1, n_measured_ccle), 1),
        "total_killed_by_overdose_OR_buffering": n_either_trap,
        "pct_raw_HI_poison_exon_genes_that_are_traps": round(100.0 * n_either_trap / max(1, n_hi_genes_with_active_pe), 1),
        "clean_overdose_safe_conserved_winners": len(clean_winners),
        "clean_AND_empirically_proven_protein_scaling": len(clean_empirically_scaling),
    }
    with open(RES_DIR / "leverA_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("\n================ LEVER A (VOLUME-UP) TRAP AUDIT ================")
    for k, v in summary.items():
        print(f"  {k:50s}: {v}")

    print("\n--- Blind Positive / Negative Controls Check ---")
    ctrls = ["SCN1A", "SYNGAP1", "OPA1", "PCCA", "SLC2A1", "GRN", "HNF1A", "PRPF31", "MECP2", "PMP22", "LDLR"]
    csub = hi_pe_gene[hi_pe_gene["gene"].isin(ctrls)]
    ccols = ["gene", "active_organs", "brain_med_psi", "liver_med_psi", "PEavgPhyloP", "pHaplo", "pTriplo", "overdose_class", "Protein.Gene.Corr", "buffering_class", "leverA_score"]
    print(csub[ccols].to_string(index=False))

    print("\n--- TOP 25 CLEAN, OVERDOSE-SAFE, NON-BUFFERED POISON-EXON TARGETS (Brain & Liver) ---")
    wcols = ["gene", "active_organs", "brain_med_psi", "liver_med_psi", "PEavgPhyloP", "pHaplo", "pTriplo", "Protein.Gene.Corr", "buffering_class", "n_true_lof", "leverA_score", "clinvar_phenotypes"]
    print(clean_winners[wcols].head(25).to_string(index=False))

    print("\n--- EXAMPLES OF HIGH-PROFILE TRAPS CAUGHT (Active HI Poison Exon BUT Overdose Danger or IKEA Buffered!) ---")
    traps = hi_pe_gene[(hi_pe_gene["overdose_class"] == "OVERDOSE_DANGER") | (hi_pe_gene["buffering_class"] == "BUFFERED_TRAP")].sort_values("PEavgPhyloP", ascending=False)
    tcols = ["gene", "active_organs", "brain_med_psi", "liver_med_psi", "PEavgPhyloP", "pTriplo", "overdose_class", "RNA.Gene.Corr", "Protein.Gene.Corr", "buffering_class"]
    print(traps[tcols].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
