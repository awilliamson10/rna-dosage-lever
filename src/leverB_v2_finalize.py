#!/usr/bin/env python3
"""
Lever B v2 Finalizer:
  1. Applies strict Dual-AR Exclusion Gate (separates ORAI1/GJB6 & any gene with recessive LoF phenotypes into Allele-Specific Only).
  2. Queries Open Targets v26 UK Biobank rare-variant gene_burden PheWAS for all Tier-1 & Tier-2 Lever B targets to verify adult human safety.
  3. Outputs final clean tables: results/leverB_v2_final_tier1.tsv and results/leverB_v2_final_armB2.tsv.
"""
import concurrent.futures
import json
from pathlib import Path
import pandas as pd
import requests

RES_DIR = Path("/Users/aw/projects/rna-dosage-lever/results")
CACHE_DIR = Path("/Users/aw/projects/rna-dosage-lever/data/api_cache")
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

GB_QUERY = """
query GeneBurdenPheWAS($ensg: String!) {
  target(ensemblId: $ensg) {
    approvedSymbol
    associatedDiseases(page: {index: 0, size: 40}) {
      rows {
        score
        disease { id name }
        datasourceScores { id score }
      }
    }
  }
}
"""


def fetch_gene_burden(ensg: str):
    cache_file = CACHE_DIR / f"ot_gb_{ensg}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())
    try:
        r = requests.post(OT_URL, json={"query": GB_QUERY, "variables": {"ensg": ensg}}, timeout=25)
        r.raise_for_status()
        t = (r.json().get("data") or {}).get("target") or {}
        rows = (t.get("associatedDiseases") or {}).get("rows") or []
        hits = []
        for row in rows:
            for ds in row.get("datasourceScores") or []:
                if ds.get("id") == "gene_burden":
                    hits.append({"disease": row["disease"]["name"], "score": round(float(ds["score"]), 3)})
        hits.sort(key=lambda x: x["score"], reverse=True)
        out = {"ukb_gene_burden_n": len(hits), "ukb_gene_burden_top": "; ".join(f"{h['disease']} ({h['score']})" for h in hits[:4])}
        cache_file.write_text(json.dumps(out))
        return out
    except Exception as e:
        return {"ukb_gene_burden_n": -1, "ukb_gene_burden_top": f"err:{e}"}


def has_recessive_flag(row) -> bool:
    if bool(row.get("gencc_has_AR")):
        return True
    if str(row.get("clingen_hi", "")) == "30":
        return True
    ph = str(row.get("clinvar_phenotypes", "")).lower()
    if "autosomal recessive" in ph or "combined immunodeficiency" in ph:
        return True
    return False


def main():
    df = pd.read_csv(RES_DIR / "v1_hardened_atlas.tsv", sep="\t", low_memory=False)
    df["has_dual_recessive_risk"] = df.apply(has_recessive_flag, axis=1)

    # Identify clean Tier-1 Arm B1 (pure AD/non-AR, Hom-KO >= 1, viable mouse KO, non-essential, 0 drugs)
    b1_pure = df[
        (df["loeuf"] >= 0.65)
        & (df["n_mis_non_edge"] >= 3)
        & (df["mis_frac"] >= 0.75)
        & (~df["clingen_hi"].isin(["2", "3"]))
        & (~df["has_dual_recessive_risk"])
        & (df["hc_plof_hom_total"].fillna(0) >= 1)
        & (df["ot_is_essential"] != True)
        & (df["ot_mouse_lethal"] != True)
        & (df["ot_max_phase"].fillna(0) == 0)
    ].sort_values("v1_b1_whole_gene_score", ascending=False).copy()

    # Clean Arm B2 (NMD-Escape, LOEUF >= 0.65, viable mouse KO, non-essential, non-AR, 0 drugs)
    b2_pure = df[
        (df["n_cds_exons"] > 1)
        & (df["n_ptc_nmd_escape"] >= 3)
        & (df["nmd_esc_frac"] >= 0.65)
        & (df["nmd_esc_pval"] < 0.01)
        & (df["loeuf"] >= 0.65)
        & (~df["has_dual_recessive_risk"])
        & (df["ot_is_essential"] != True)
        & (df["ot_mouse_lethal"] != True)
        & (df["ot_max_phase"].fillna(0) == 0)
    ].sort_values("v1_b2_whole_gene_score", ascending=False).copy()

    # Also include top Tier-2 (Hom-KO == 0 but LOEUF >= 0.85, viable mouse KO, 0 drugs, e.g. UMOD, TGFBI, PRSS1/CPA1 if missed)
    b1_tier2 = df[
        (df["loeuf"] >= 0.85)
        & (df["n_mis_non_edge"] >= 8)
        & (df["mis_frac"] >= 0.85)
        & (~df["clingen_hi"].isin(["2", "3"]))
        & (~df["has_dual_recessive_risk"])
        & (df["hc_plof_hom_total"].fillna(0) == 0)
        & (df["ot_is_essential"] != True)
        & (df["ot_mouse_lethal"] != True)
        & (df["ot_max_phase"].fillna(0) == 0)
    ].sort_values("v1_b1_whole_gene_score", ascending=False).head(15).copy()

    all_to_check = pd.concat([b1_pure, b2_pure, b1_tier2]).drop_duplicates("gene")
    print(f"Querying Open Targets UKB rare-variant gene_burden PheWAS for {len(all_to_check)} pure Lever B targets...")
    gb_map = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = {ex.submit(fetch_gene_burden, row["ensg"]): row["gene"] for _, row in all_to_check.iterrows()}
        for fut in concurrent.futures.as_completed(futs):
            gb_map[futs[fut]] = fut.result()

    for sub, name in [(b1_pure, "leverB_v2_final_tier1_armB1.tsv"), (b2_pure, "leverB_v2_final_armB2.tsv"), (b1_tier2, "leverB_v2_final_tier2_armB1.tsv")]:
        sub["ukb_gene_burden_n"] = sub["gene"].map(lambda g: gb_map.get(g, {}).get("ukb_gene_burden_n", 0))
        sub["ukb_gene_burden_top"] = sub["gene"].map(lambda g: gb_map.get(g, {}).get("ukb_gene_burden_top", ""))
        sub.to_csv(RES_DIR / name, sep="\t", index=False)

    print(f"\n=== PURE TIER-1 ARM B1 ({len(b1_pure)} genes — Dual-AR Excluded, Hom-KO>=1, Viable Mouse KO, 0 Drugs) ===")
    cols = ["gene", "loeuf", "hc_plof_hom_total", "n_mis_non_edge", "n_true_lof", "af_3d_compact_ratio", "af_3d_cluster_pval", "ukb_gene_burden_n", "ukb_gene_burden_top", "clinvar_phenotypes"]
    print(b1_pure[cols].to_string(index=False))

    print(f"\n=== PURE TIER-1 ARM B2 NMD-ESCAPE ({len(b2_pure)} genes) ===")
    cols2 = ["gene", "loeuf", "n_ptc_nmd_escape", "n_ptc_nmd_trigger", "nmd_esc_pval", "ukb_gene_burden_n", "ukb_gene_burden_top", "clinvar_phenotypes"]
    print(b2_pure[cols2].to_string(index=False))

    print(f"\n=== TOP TIER-2 ARM B1 (LOEUF>=0.85, Viable Mouse KO, >=8 Toxic Typos, 0 Drugs — Hom-KO rare due to AF) ===")
    cols3 = ["gene", "loeuf", "hc_plof_caf", "n_mis_non_edge", "n_true_lof", "af_3d_compact_ratio", "af_3d_cluster_pval", "ukb_gene_burden_top", "clinvar_phenotypes"]
    print(b1_tier2[cols3].to_string(index=False))


if __name__ == "__main__":
    main()
