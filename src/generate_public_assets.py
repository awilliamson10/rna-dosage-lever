#!/usr/bin/env python3
"""
Generate redacted public summary tables (results/public/) and publication-grade
figures (figures/) for the RNA Dosage-Lever Atlas public repository.

Strict Privacy Rule:
  The untouched Lead Candidate #1 (coordinates, gene symbol, disease name, and
  20-mer oligo sequences) is completely redacted from all public outputs pending
  preclinical wet-lab validation.
"""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve, roc_curve, roc_auc_score, average_precision_score

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
PUB = RES / "public"
FIG = ROOT / "figures"
PUB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

# Pre-registered 32 blind controls from Stage 1
POS_TOXIC_MIS = ["MYOC", "TTR", "SOD1", "PCSK9", "SNCA", "PRNP"]
POS_NMD_ESCAPE = ["DVL1", "NOTCH2", "PPM1D", "SRCAP", "MN1", "KAT6A"]
NEG_RECESSIVE = ["CFTR", "GBA1", "GAA", "PAH", "ABCA4", "USH2A", "ATP7B", "HEXA", "SMN1", "BRCA1", "BRCA2", "HBB"]
NEG_HI = ["SCN1A", "SYNGAP1", "MECP2", "PRPF31", "HNF1A", "LDLR", "GRN", "OPA1"]

REDACTED_GENE = os.environ.get("REDACT_GENE", "").strip().upper()

# Publication styling
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "#FAFAFC",
    "axes.grid": True,
    "grid.alpha": 0.35,
    "grid.linestyle": "--",
})


def build_public_tables():
    # 1. Lever B Tier-1 with explicit forensic audit annotations
    b1 = pd.read_csv(RES / "leverB_v2_final_tier1_armB1.tsv", sep="\t")
    forensic_notes = {
        "GFAP": "BLIND_CLINICAL_REDISCOVERY (Ionis Phase 3 ASO - Alexander disease)",
        "ANXA11": "BLIND_CLINICAL_REDISCOVERY (n-Lorem/Silence ALS active; 60-65yo MANE hom-KO)",
        "TNNI3K": "SURVIVOR (7 MANE hom-KOs incl. 65-70yo; cardioprotective mouse KO)",
        "NLRC4": "SURVIVOR (2 MANE mid-gene hom-KOs; PDB 4KXF 3D hotspot p=0.001)",
        "PSTPIP1": "SURVIVOR (6 splice-null hom-KOs incl. 50-55yo adult)",
        "C1QTNF5": "QUARANTINED_BY_FORENSIC_AUDIT (bicistronic MFRP overlap + <30yo final-exon hom-KO)",
        "TMEM63A": "QUARANTINED_BY_FORENSIC_AUDIT (self-resolving pediatric course; pore LoF cluster)",
        "TRPM4": "QUARANTINED_BY_FORENSIC_AUDIT (LoF causes Brugada/heart block)",
        "WNK4": "QUARANTINED_BY_FORENSIC_AUDIT (well-controlled by generic thiazides)",
    }
    b1["forensic_audit_status"] = b1["gene"].map(forensic_notes).fillna("PASS_AUTOMATED_FILTERS")
    keep_cols_b1 = [
        "gene", "loeuf", "n_mis_non_edge", "n_true_lof", "mis_to_lof",
        "hc_plof_hom_total", "hc_plof_hom_variants", "ot_mouse_lethal",
        "af_3d_compact_ratio", "af_3d_cluster_pval", "v1_final_score",
        "clinvar_phenotypes", "forensic_audit_status",
    ]
    b1[keep_cols_b1].to_csv(PUB / "leverB_tier1_homko_candidates.tsv", sep="\t", index=False)

    # 2. Lever B Tier-2 (NMD-Escape)
    b2 = pd.read_csv(RES / "leverB_v2_final_armB2.tsv", sep="\t")
    b2_notes = {
        "SFTPC": "SURVIVOR (7/7 last-exon BRICHOS truncations, p=5.3e-4; viable mouse KO; full-knockdown only)",
        "SEMA6B": "SURVIVOR_NEEDS_HOMKO (16/18 NMD-escape truncations, p=7.7e-6)",
    }
    b2["forensic_audit_status"] = b2["gene"].map(b2_notes).fillna("PASS_AUTOMATED_FILTERS")
    keep_cols_b2 = [
        "gene", "loeuf", "n_ptc_nmd_escape", "n_ptc_nmd_trigger", "nmd_esc_frac",
        "nmd_esc_pval", "ot_mouse_lethal", "v1_final_score", "clinvar_phenotypes",
        "forensic_audit_status",
    ]
    b2[keep_cols_b2].to_csv(PUB / "leverB_tier2_nmd_escape.tsv", sep="\t", index=False)

    # 3. Verified Human Hom-KO Forensics
    hom = pd.read_csv(RES / "forensic_homko_variants.tsv", sep="\t")
    hom.to_csv(PUB / "leverB_forensic_homko_variants.tsv", sep="\t", index=False)

    # 4. Lever A Redacted Public Table (Blind Controls + Redacted Lead Candidate)
    pe_best = pd.read_csv(RES / "leverA_HI_genes_best_poison_exon.tsv", sep="\t")
    pe_win = pd.read_csv(RES / "leverA_v2_clean_fixed_winners.tsv", sep="\t")

    rows = []
    # Add Stoke blind rediscoveries first
    for g, note in [
        ("SCN1A", "BLIND_CLINICAL_REDISCOVERY (Stoke Therapeutics Phase 3 zorevunersen - Dravet)"),
        ("SYNGAP1", "BLIND_CLINICAL_REDISCOVERY (Stoke Therapeutics preclinical; pTriplo=0.984 overdose watch)"),
    ]:
        sub = pe_best[pe_best["gene"] == g]
        if len(sub):
            r = sub.iloc[0]
            rows.append({
                "gene": g,
                "pe_length_bp": int(r["PElength"]) if pd.notna(r["PElength"]) else np.nan,
                "brain_med_psi": round(float(r["brain_med_psi"]), 4) if pd.notna(r["brain_med_psi"]) else np.nan,
                "pHaplo": round(float(r["pHaplo"]), 3) if pd.notna(r["pHaplo"]) else np.nan,
                "pTriplo": round(float(r["pTriplo"]), 3) if pd.notna(r["pTriplo"]) else np.nan,
                "protein_gene_corr": round(float(r["Protein.Gene.Corr"]), 3) if pd.notna(r["Protein.Gene.Corr"]) else np.nan,
                "buffering_class": r["buffering_class"],
                "overdose_class": r["overdose_class"],
                "status": note,
            })

    # Add redacted untouched lead candidate + non-lead clean cohort stats
    for _, r in pe_win.iterrows():
        is_redacted = (r["gene"] == REDACTED_GENE)
        rows.append({
            "gene": "LEAD_CANDIDATE_1 [WITHHELD]" if is_redacted else r["gene"],
            "pe_length_bp": int(r["PElength"]) if pd.notna(r["PElength"]) else np.nan,
            "brain_med_psi": round(float(r["brain_med_psi_fixed"]), 4) if pd.notna(r["brain_med_psi_fixed"]) else np.nan,
            "pHaplo": round(float(r["pHaplo"]), 3) if pd.notna(r["pHaplo"]) else np.nan,
            "pTriplo": round(float(r["pTriplo"]), 3) if pd.notna(r["pTriplo"]) else np.nan,
            "protein_gene_corr": round(float(r["Protein.Gene.Corr"]), 3) if pd.notna(r["Protein.Gene.Corr"]) else np.nan,
            "buffering_class": r["buffering_class"],
            "overdose_class": r["overdose_class"],
            "status": (
                "UNTOUCHED_LEAD_WITHHELD (4 brain cohorts; 0/0 hg38 20-mers; pending wet-lab pilot)"
                if is_redacted else "CLEAN_SAFE_COHORT"
            ),
        })

    pd.DataFrame(rows).to_csv(PUB / "leverA_redacted_summary.tsv", sep="\t", index=False)
    print(f"Wrote 4 clean public TSVs to {PUB}")


def make_fig1_benchmark():
    df = pd.read_csv(RES / "stage1_all_genes.tsv", sep="\t", low_memory=False)
    ctrl_genes = POS_TOXIC_MIS + POS_NMD_ESCAPE + NEG_RECESSIVE + NEG_HI
    sub = df[df["gene"].isin(ctrl_genes)].copy()
    sub["label"] = sub["gene"].isin(POS_TOXIC_MIS + POS_NMD_ESCAPE).astype(int)

    # Naive baseline vs Mechanistic combined_score
    y_true = sub["label"].values
    s_naive = sub["naive_score"].fillna(0).values
    s_mech = sub["combined_score"].fillna(0).values

    fpr_n, tpr_n, _ = roc_curve(y_true, s_naive)
    fpr_m, tpr_m, _ = roc_curve(y_true, s_mech)
    auc_n = roc_auc_score(y_true, s_naive)
    auc_m = roc_auc_score(y_true, s_mech)

    prec_n, rec_n, _ = precision_recall_curve(y_true, s_naive)
    prec_m, rec_m, _ = precision_recall_curve(y_true, s_mech)
    ap_n = average_precision_score(y_true, s_naive)
    ap_m = average_precision_score(y_true, s_mech)

    # Load hardened summary for exact hardened AP
    v1_sum = json.loads((RES / "v1_hardened_summary.json").read_text())
    st1_sum = json.loads((RES / "stage1_controls_report.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7), dpi=220)

    # Panel A: ROC Curve
    ax = axes[0]
    ax.plot(fpr_m, tpr_m, color="#0F766E", lw=2.8, label=f"Mechanistic Pipeline (AUROC = {auc_m:.3f})")
    ax.plot(fpr_n, tpr_n, color="#DC2626", lw=2.2, ls="--", label=f"Naive LOEUF+ClinVar (AUROC = {auc_n:.3f})")
    ax.plot([0, 1], [0, 1], color="#94A3B8", lw=1.2, ls=":")
    ax.fill_between(fpr_m, tpr_m, alpha=0.10, color="#0F766E")
    ax.set_title("A. Blind Control ROC (n = 32 Genes)")
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=9)

    # Panel B: PR Curve
    ax = axes[1]
    ax.plot(rec_m, prec_m, color="#1D4ED8", lw=2.8, label=f"Stage 1 Mechanistic (AP = {ap_m:.3f})")
    ax.plot(rec_n, prec_n, color="#DC2626", lw=2.2, ls="--", label=f"Naive Baseline (AP = {ap_n:.3f})")
    ax.axhline(y_true.mean(), color="#94A3B8", lw=1.2, ls=":", label=f"Random Chance ({y_true.mean():.2f})")
    ax.annotate(
        f"Hardened v1\nAP = {v1_sum['ap_v1_hardened']:.3f}",
        xy=(0.75, 0.86), xytext=(0.42, 0.55),
        arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.4),
        fontsize=9, fontweight="bold", color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.3", fc="#EFF6FF", ec="#93C5FD"),
    )
    ax.set_title("B. Precision-Recall Curve")
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower left", frameon=True, facecolor="white", fontsize=8.8)

    # Panel C: Subgroup AUROC Breakdown
    ax = axes[2]
    cats = ["Overall\n(32 controls)", "Arm B1:\nToxic Missense", "Arm B2:\nNMD-Escape"]
    naive_vals = [st1_sum["auroc_overall_naive"], st1_sum["auroc_armB1_naive"], st1_sum["auroc_armB2_naive"]]
    mech_vals = [st1_sum["auroc_overall_mechanistic"], st1_sum["auroc_armB1_mechanistic"], st1_sum["auroc_armB2_mechanistic"]]
    x = np.arange(len(cats))
    w = 0.34
    b1 = ax.bar(x - w/2, naive_vals, w, color="#FCA5A5", edgecolor="#DC2626", lw=1.2, label="Naive Baseline")
    b2 = ax.bar(x + w/2, mech_vals, w, color="#0F766E", edgecolor="#064E3B", lw=1.2, label="Mechanistic Pipeline")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.025, f"{h:.2f}", ha="center", va="bottom", fontsize=9.2, fontweight="bold")
    ax.axhline(0.5, color="#94A3B8", ls=":", lw=1.2)
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("AUROC")
    ax.set_title("C. Mechanism-Resolved Accuracy")
    ax.legend(loc="upper left", frameon=True, facecolor="white", fontsize=9)

    fig.suptitle("Lever B (Volume-DOWN) Pre-Registered Blind Benchmark: Naive vs. Mechanistic Genetics", fontsize=13.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG / "fig1_leverB_benchmark_roc.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved figures/fig1_leverB_benchmark_roc.png")


def make_fig2_leverA_map():
    pe = pd.read_csv(RES / "leverA_HI_genes_best_poison_exon.tsv", sep="\t")
    sub = pe[pe["Protein.Gene.Corr"].notna() & pe["pTriplo"].notna()].copy()

    fig, ax = plt.subplots(figsize=(9.5, 6.2), dpi=220)

    # Shaded regions
    ax.axhspan(0.75, 1.04, color="#FEE2E2", alpha=0.55, zorder=0)
    ax.axvspan(-0.25, 0.08, ymin=0, ymax=0.72, color="#FEF3C7", alpha=0.55, zorder=0)
    ax.fill_between([0.15, 0.72], 0.0, 0.50, color="#DCFCE7", alpha=0.55, zorder=0)

    ax.axhline(0.75, color="#DC2626", ls="--", lw=1.4)
    ax.axvline(0.08, color="#D97706", ls="--", lw=1.4)

    # Classify points
    is_lead = sub["gene"] == REDACTED_GENE
    is_syngap = sub["gene"] == "SYNGAP1"
    is_overdose = (sub["pTriplo"] >= 0.75) & (~is_syngap)
    is_buffered = (sub["pTriplo"] < 0.75) & (sub["Protein.Gene.Corr"] < 0.08)
    is_clean = (~is_lead) & (~is_syngap) & (~is_overdose) & (~is_buffered)

    ax.scatter(sub[is_overdose]["Protein.Gene.Corr"], sub[is_overdose]["pTriplo"], c="#DC2626", alpha=0.72, s=48, edgecolors="white", lw=0.6, label="Overdose-Dangerous (pTriplo >= 0.75)")
    ax.scatter(sub[is_buffered]["Protein.Gene.Corr"], sub[is_buffered]["pTriplo"], c="#D97706", alpha=0.80, s=52, edgecolors="white", lw=0.6, label="Post-Translationally Buffered (IKEA Trap)")
    ax.scatter(sub[is_clean]["Protein.Gene.Corr"], sub[is_clean]["pTriplo"], c="#3B82F6", alpha=0.75, s=52, edgecolors="white", lw=0.6, label="Low-pTriplo / Unbuffered Cohort")

    # Highlight SYNGAP1 blind control
    if is_syngap.any():
        r = sub[is_syngap].iloc[0]
        ax.scatter([r["Protein.Gene.Corr"]], [r["pTriplo"]], c="#7C3AED", s=125, marker="D", edgecolors="black", lw=1.1, zorder=5, label="Blind Clinical Control (SYNGAP1)")
        ax.annotate("SYNGAP1\n(pTriplo=0.984;\nnarrow overdose ceiling)", xy=(r["Protein.Gene.Corr"], r["pTriplo"]),
                    xytext=(r["Protein.Gene.Corr"] + 0.10, r["pTriplo"] - 0.14),
                    arrowprops=dict(arrowstyle="->", color="#5B21B6", lw=1.3),
                    fontsize=9, fontweight="bold", color="#5B21B6",
                    bbox=dict(boxstyle="round,pad=0.25", fc="#F5F3FF", ec="#C4B5FD"))

    # Highlight Redacted Lead Candidate #1
    if is_lead.any():
        r = sub[is_lead].iloc[0]
        ax.scatter([r["Protein.Gene.Corr"]], [r["pTriplo"]], c="#059669", s=180, marker="*", edgecolors="black", lw=1.1, zorder=6, label="Lead Candidate #1 [Withheld]")
        ax.annotate("Lead Candidate #1 [Withheld]\npTriplo = 0.234 | SCALES_CLEANLY\nBrain Cortex PSI = 14.3% (4 cohorts)",
                    xy=(r["Protein.Gene.Corr"], r["pTriplo"]),
                    xytext=(r["Protein.Gene.Corr"] + 0.08, r["pTriplo"] + 0.13),
                    arrowprops=dict(arrowstyle="->", color="#065F46", lw=1.5),
                    fontsize=9.2, fontweight="bold", color="#065F46",
                    bbox=dict(boxstyle="round,pad=0.3", fc="#ECFDF5", ec="#34D399"))

    ax.text(-0.23, 0.775, "OVERDOSE DANGER ZONE (55.6% of HI PE genes)", fontsize=9.0, fontweight="bold", color="#991B1B")
    ax.text(-0.23, 0.04, "PROTEIN BUFFERING\nTRAP (17.9%)", fontsize=8.8, fontweight="bold", color="#92400E")
    ax.text(0.165, 0.035, "SAFE, UNBUFFERED\nUPREGULATION WINDOW", fontsize=8.8, fontweight="bold", color="#065F46")

    ax.set_xlim(-0.25, 0.72)
    ax.set_ylim(0.0, 1.04)
    ax.set_xlabel("Empirical Protein-vs-Gene Copy-Number Correlation (CCLE Proteomics, Schukken & Sheltzer 2022)")
    ax.set_ylabel("Triplosensitivity Score (pTriplo, Collins et al. Cell 2022)")
    ax.set_title("Lever A (Volume-UP) Safety & Buffering Map: 65.3% of Raw HI Poison-Exon Targets Are Traps")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=8.5)

    plt.tight_layout()
    fig.savefig(FIG / "fig2_leverA_dosage_buffering_map.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved figures/fig2_leverA_dosage_buffering_map.png")


def make_fig3_qc_and_rediscoveries():
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 4.8), dpi=220, gridspec_kw={"width_ratios": [1.0, 1.25]})

    # Left Panel: gnomAD v4 Artifact Suppression (log scale)
    ax = axes[0]
    genes = ["POLR2A\n(Essential Pol II)", "SHANK3\n(Autism HI Gene)", "GFAP\n(True Hom-KO)", "TNNI3K\n(True Hom-KO)", "ANXA11\n(True Hom-KO)"]
    raw_counts = [683000, 79000, 19, 25, 18]  # raw unfiltered vs strict PASS+LOFTEE HC
    clean_counts = [0.5, 0.5, 13, 7, 2]  # 0.5 plotted as 0 floor on log scale
    y = np.arange(len(genes))
    h = 0.35
    ax.barh(y + h/2, raw_counts, h, color="#FCA5A5", edgecolor="#DC2626", lw=1.0, label="Unfiltered gnomAD v4 Query")
    ax.barh(y - h/2, clean_counts, h, color="#0F766E", edgecolor="#064E3B", lw=1.0, label="Strict PASS + LOFTEE HC + AF<1%")
    ax.set_xscale("log")
    ax.set_xlim(0.3, 4e6)
    ax.set_yticks(y)
    ax.set_yticklabels(genes)
    ax.invert_yaxis()
    ax.set_xlabel("Homozygous pLoF Carrier Count (log scale)")
    ax.set_title("A. Forensic gnomAD v4 Artifact Suppression")
    for idx, (rc, cc) in enumerate(zip(raw_counts, [0, 0, 13, 7, 2])):
        ax.text(rc * 1.25, idx + h/2, f"{rc:,}", va="center", fontsize=8.5, color="#991B1B", fontweight="bold")
        ax.text(max(cc, 0.5) * 1.35, idx - h/2, f"{cc} (verified)" if cc > 0 else "0 (artifact killed!)", va="center", fontsize=8.5, color="#065F46", fontweight="bold")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=8.5)

    # Right Panel: Blind Clinical Rediscoveries (without drug-pipeline inputs)
    ax = axes[1]
    ax.axis("off")
    ax.set_title("B. Blind Real-World Clinical Rediscoveries (Zero Drug-DB Inputs)", loc="left", pad=12)
    rows = [
        ["Target", "Lever", "Disease", "Pipeline Signal", "Real-World Clinical Program"],
        ["GFAP", "Down (B1)", "Alexander disease", "Rank #1 | 13 Hom-KOs\n3D cluster p=0.001", "Ionis Pharmaceuticals\nPhase 3 Intrathecal ASO"],
        ["ANXA11", "Down (B1)", "ALS-23 / FTD-TDP", "Tier-1 | 60-65yo\ncodon-10 Hom-KO", "n-Lorem / Columbia\nActive ASO (Silence ALS)"],
        ["SCN1A", "Up (A)", "Dravet syndrome", "12.2% Brain Cortex\nPoison-Exon PSI", "Stoke Therapeutics\nPhase 3 Zorevunersen"],
        ["SYNGAP1", "Up (A)", "SYNGAP1 ID/Epilepsy", "21.4% Brain Cortex\nPSI (pTriplo=0.984)", "Stoke Therapeutics\nPreclinical TANGO ASO"],
        ["Lead #1\n[Withheld]", "Up (A)", "Pediatric NDD\n(600+ ClinVar LoFs)", "14.3% Cortex PSI (4 cohorts)\npTriplo=0.234 | 0/0 hg38", "UNTOUCHED\n(0 ASO programs; ready)"],
    ]
    tbl = ax.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="left", colWidths=[0.13, 0.12, 0.21, 0.26, 0.28])
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.9)
    tbl.scale(1.0, 2.25)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        if r == 0:
            cell.set_facecolor("#0F172A")
            cell.set_text_props(color="white", fontweight="bold")
        elif r == 5:
            cell.set_facecolor("#ECFDF5")
            cell.set_text_props(color="#065F46", fontweight="bold" if c in (0, 4) else "normal")
        else:
            cell.set_facecolor("#FFFFFF" if r % 2 == 1 else "#F8FAFC")

    fig.suptitle("Forensic Data Quality Control & Blind Validation Against Active Clinical ASO Programs", fontsize=13.2, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG / "fig3_forensic_qc_and_rediscoveries.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved figures/fig3_forensic_qc_and_rediscoveries.png")


if __name__ == "__main__":
    build_public_tables()
    make_fig1_benchmark()
    make_fig2_leverA_map()
    make_fig3_qc_and_rediscoveries()
    print("All public assets generated successfully.")
