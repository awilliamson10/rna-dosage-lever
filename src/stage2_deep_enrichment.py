#!/usr/bin/env python3
"""
Stage 2 Deep Mechanistic & Safety Enrichment for Lever B Smoke Test.
Enriches top Arm B1 (toxic-missense) + Arm B2 (NMD-escape) candidates + all blind controls via 100% open APIs:
  1. Open Targets Platform GraphQL API (clinical drugs/phases, modalities, safety liabilities, organ expression, human paralogs)
  2. gnomAD v4 GraphQL API (exact High-Confidence LOFTEE pLoF homozygous human knockout counts!)
  3. AlphaFold DB API (3D C-alpha spatial clustering z-score & permutation p-value on ordered pLDDT>=70 residues!)
"""
import concurrent.futures
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from sklearn.metrics import roc_auc_score, average_precision_score

import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

RES_DIR = Path("/Users/aw/projects/rna-dosage-lever/results")
CACHE_DIR = Path("/Users/aw/projects/rna-dosage-lever/data/api_cache")
CACHE_DIR.mkdir(parents=True, exist_ok=True)
AF_DIR = CACHE_DIR / "alphafold"
AF_DIR.mkdir(parents=True, exist_ok=True)

POS_TOXIC_MIS = ["MYOC", "TTR", "SOD1", "PCSK9", "SNCA", "PRNP"]
POS_NMD_ESCAPE = ["DVL1", "NOTCH2", "PPM1D", "SRCAP", "MN1", "KAT6A"]
NEG_RECESSIVE = ["CFTR", "GBA1", "GAA", "PAH", "ABCA4", "USH2A", "ATP7B", "HEXA", "SMN1", "BRCA1", "BRCA2", "HBB"]
NEG_HI = ["SCN1A", "SYNGAP1", "MECP2", "PRPF31", "HNF1A", "LDLR", "GRN", "OPA1"]

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
GNOMAD_URL = "https://gnomad.broadinstitute.org/api"

OT_QUERY = """
query TargetInfo($ensg: String!) {
  target(ensemblId: $ensg) {
    id
    approvedSymbol
    isEssential
    proteinIds { id source }
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug { name drugType }
      }
    }
    safetyLiabilities {
      event
    }
    homologues {
      speciesId
      homologyType
      targetGeneSymbol
    }
    baselineExpression {
      rows {
        median
        tissueBiosampleFromSource
      }
    }
  }
}
"""

STAGE_TO_PHASE = {
    "APPROVAL": 4,
    "PHASE_4": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 3,
    "PHASE_2": 2,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "EARLY_PHASE_1": 1,
}

GNOMAD_QUERY = """
query GenePlof($symbol: String!) {
  gene(gene_symbol: $symbol, reference_genome: GRCh38) {
    symbol
    variants(dataset: gnomad_r4) {
      variant_id
      lof
      lof_filter
      flags
      exome { ac an homozygote_count }
      genome { ac an homozygote_count }
    }
  }
}
"""


def fetch_opentargets(ensg: str):
    cache_file = CACHE_DIR / f"ot_{ensg}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())
    try:
        r = requests.post(OT_URL, json={"query": OT_QUERY, "variables": {"ensg": ensg}}, timeout=30)
        r.raise_for_status()
        data = r.json().get("data", {}).get("target")
        if data is not None:
            cache_file.write_text(json.dumps(data))
        return data
    except Exception as e:
        return {"_error": str(e)}


def fetch_gnomad_hom_plof(symbol: str):
    cache_file = CACHE_DIR / f"gnomad_{symbol}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())
    for attempt in range(3):
        try:
            r = requests.post(
                GNOMAD_URL,
                json={"query": GNOMAD_QUERY, "variables": {"symbol": symbol}},
                timeout=45,
                headers={"Content-Type": "application/json", "User-Agent": "rna-dosage-lever/1.0"},
            )
            if r.status_code == 429:
                time.sleep(2 * (attempt + 1))
                continue
            r.raise_for_status()
            payload = r.json()
            gene = payload.get("data", {}).get("gene")
            if gene is None:
                return {"_error": "not_found"}
            variants = gene.get("variants") or []
            hc_hom_total = 0
            hc_hom_variants = 0
            hc_ac_total = 0
            hc_af_sum = 0.0
            hc_var_count = 0
            for v in variants:
                if v.get("lof") != "HC":
                    continue
                if v.get("lof_filter"):
                    continue
                flags = set(v.get("flags") or [])
                if "lc_lof" in flags or "os_lof" in flags:
                    continue
                ex = v.get("exome") or {}
                ge = v.get("genome") or {}
                hom = (ex.get("homozygote_count") or 0) + (ge.get("homozygote_count") or 0)
                ac = (ex.get("ac") or 0) + (ge.get("ac") or 0)
                an = (ex.get("an") or 0) + (ge.get("an") or 0)
                if ac > 0:
                    hc_var_count += 1
                    hc_ac_total += ac
                    if an > 0:
                        hc_af_sum += ac / an
                if hom > 0:
                    hc_hom_total += hom
                    hc_hom_variants += 1
            out = {
                "hc_plof_variants": hc_var_count,
                "hc_plof_ac_total": hc_ac_total,
                "hc_plof_caf": round(hc_af_sum, 6),
                "hc_plof_hom_total": hc_hom_total,
                "hc_plof_hom_variants": hc_hom_variants,
            }
            cache_file.write_text(json.dumps(out))
            return out
        except Exception as e:
            if attempt == 2:
                return {"_error": str(e)}
            time.sleep(1.5)
    return {"_error": "retries_exhausted"}


def compute_af_3d_clustering(uniprot_id: str, aa_positions: list, n_perm: int = 1000):
    """Download AlphaFold DB PDB and compute 3D Ca spatial clustering of pathogenic missense positions."""
    if not uniprot_id or len(aa_positions) < 3:
        return {}
    pdb_file = AF_DIR / f"{uniprot_id}.pdb"
    if not pdb_file.exists():
        try:
            meta = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}", timeout=20)
            if meta.status_code != 200:
                return {"af_status": f"http_{meta.status_code}"}
            entries = meta.json()
            if not entries:
                return {"af_status": "no_entry"}
            pdb_url = entries[0].get("pdbUrl")
            if not pdb_url:
                return {"af_status": "no_pdb_url"}
            pr = requests.get(pdb_url, timeout=30)
            pr.raise_for_status()
            pdb_file.write_text(pr.text)
        except Exception as e:
            return {"af_status": f"err_{type(e).__name__}"}

    # Parse CA atoms: resseq -> (x, y, z, plddt)
    ca = {}
    for line in pdb_file.read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            try:
                resseq = int(line[22:26])
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                plddt = float(line[60:66])
                ca[resseq] = (x, y, z, plddt)
            except ValueError:
                continue

    if len(ca) < 30:
        return {"af_status": "too_short"}

    valid_mis = [p for p in aa_positions if p in ca]
    if len(valid_mis) < 3:
        return {"af_status": "few_mapped"}

    all_res = sorted(ca.keys())
    all_coords = np.array([[ca[r][0], ca[r][1], ca[r][2]] for r in all_res])
    all_plddt = np.array([ca[r][3] for r in all_res])

    mis_coords = np.array([[ca[r][0], ca[r][1], ca[r][2]] for r in valid_mis])
    mis_plddt = np.array([ca[r][3] for r in valid_mis])

    # Pairwise distances among pathogenic missense residues
    def mean_pairwise_dist(coords):
        diff = coords[:, None, :] - coords[None, :, :]
        dmat = np.sqrt(np.sum(diff * diff, axis=-1))
        iu = np.triu_indices(len(coords), k=1)
        return float(np.median(dmat[iu])), float(np.mean(dmat[iu]))

    obs_med, obs_mean = mean_pairwise_dist(mis_coords)

    # Null distribution: sample k residues from structured (pLDDT >= 70) pool if enough, else all residues
    struct_idx = np.where(all_plddt >= 70.0)[0]
    pool_coords = all_coords[struct_idx] if len(struct_idx) >= max(30, len(valid_mis) * 2) else all_coords

    rng = np.random.default_rng(42)
    k = len(valid_mis)
    null_meds = np.empty(n_perm)
    n_pool = len(pool_coords)
    for i in range(n_perm):
        idx = rng.choice(n_pool, size=k, replace=False)
        null_meds[i], _ = mean_pairwise_dist(pool_coords[idx])

    null_mean = float(np.mean(null_meds))
    null_std = float(np.std(null_meds)) + 1e-6
    z_score = (obs_med - null_mean) / null_std  # more negative = tighter 3D cluster!
    pval = float((np.sum(null_meds <= obs_med) + 1) / (n_perm + 1))
    compact_ratio = obs_med / null_mean if null_mean > 0 else 1.0

    return {
        "af_status": "ok",
        "af_uniprot": uniprot_id,
        "af_mis_mapped": len(valid_mis),
        "af_mis_mean_plddt": round(float(np.mean(mis_plddt)), 1),
        "af_mis_frac_ordered": round(float(np.mean(mis_plddt >= 70.0)), 3),
        "af_3d_median_dist_A": round(obs_med, 2),
        "af_3d_null_dist_A": round(null_mean, 2),
        "af_3d_compact_ratio": round(compact_ratio, 3),
        "af_3d_cluster_z": round(z_score, 3),
        "af_3d_cluster_pval": round(pval, 5),
    }


def summarize_ot(ot: dict):
    if not ot or "_error" in ot:
        return {
            "uniprot": "",
            "ot_is_essential": None,
            "ot_max_phase": 0,
            "ot_unique_drugs": 0,
            "ot_has_oligo_drug": False,
            "ot_modalities": "",
            "ot_top_drugs": "",
            "ot_n_safety_liabilities": 0,
            "ot_safety_events": "",
            "n_human_paralogs": 0,
            "deliverable_organs": "",
        }
    # Extract SwissProt / UniProt accession
    uniprot = ""
    for pid in ot.get("proteinIds") or []:
        if pid.get("source") == "uniprot_swissprot":
            uniprot = pid.get("id", "")
            break
    if not uniprot:
        for pid in ot.get("proteinIds") or []:
            if "uniprot" in (pid.get("source") or ""):
                uniprot = pid.get("id", "")
                break

    # Clinical drugs
    dc = ot.get("drugAndClinicalCandidates") or {}
    rows = dc.get("rows") or []
    max_phase = 0
    modalities = set()
    top_drugs = []
    for r in rows:
        stage = (r.get("maxClinicalStage") or "").upper()
        ph = STAGE_TO_PHASE.get(stage, 0)
        if ph > max_phase:
            max_phase = ph
        drug = r.get("drug") or {}
        dt = drug.get("drugType") or ""
        if dt:
            modalities.add(dt)
        if ph >= 1 and drug.get("name"):
            top_drugs.append(f"{drug['name']} ({stage}, {dt})")

    has_oligo_drug = any(
        any(k in m.lower() for k in ["oligo", "rna", "antisense", "sirna", "gene therapy"])
        for m in modalities
    )

    # Safety liabilities
    safety_events = sorted({s.get("event", "") for s in (ot.get("safetyLiabilities") or []) if s.get("event")})

    # Human paralogs
    paralogs = [
        h.get("targetGeneSymbol")
        for h in (ot.get("homologues") or [])
        if h.get("speciesId") == "9606" and "paralog" in (h.get("homologyType") or "").lower()
    ]

    # Deliverable organ expression (median > 1.0 in Liver, Eye/Retina/Cornea, Brain/CNS, Kidney, Lung)
    organs_expressed = set()
    be = ot.get("baselineExpression") or {}
    for ex in be.get("rows") or []:
        med = ex.get("median") or 0
        if med >= 1.0:
            lbl = (ex.get("tissueBiosampleFromSource") or "").lower()
            if "liver" in lbl or "hepat" in lbl:
                organs_expressed.add("Liver(GalNAc)")
            if any(k in lbl for k in ["retina", "eye", "cornea", "ocular"]):
                organs_expressed.add("Eye(Ocular)")
            if any(k in lbl for k in ["brain", "cortex", "cerebell", "spinal", "hippocamp", "nerve", "amygdala", "striatum", "hypothalam", "pituitary"]):
                organs_expressed.add("CNS(Intrathecal)")
            if "kidney" in lbl or "renal" in lbl:
                organs_expressed.add("Kidney")
            if "lung" in lbl:
                organs_expressed.add("Lung")

    return {
        "uniprot": uniprot,
        "ot_is_essential": ot.get("isEssential"),
        "ot_max_phase": max_phase,
        "ot_unique_drugs": dc.get("count") or 0,
        "ot_has_oligo_drug": has_oligo_drug,
        "ot_modalities": "|".join(sorted(modalities))[:80],
        "ot_top_drugs": "; ".join(sorted(set(top_drugs))[:4])[:160],
        "ot_n_safety_liabilities": len(safety_events),
        "ot_safety_events": "; ".join(safety_events[:3])[:120],
        "n_human_paralogs": len(set(paralogs)),
        "deliverable_organs": "|".join(sorted(organs_expressed)),
    }


def main():
    all_df = pd.read_csv(RES_DIR / "stage1_all_genes.tsv", sep="\t", low_memory=False)
    b1_df = pd.read_csv(RES_DIR / "stage1_armB1_missense.tsv", sep="\t", low_memory=False)
    b2_df = pd.read_csv(RES_DIR / "stage1_armB2_nmd_escape.tsv", sep="\t", low_memory=False)

    ctrl_genes = set(POS_TOXIC_MIS + POS_NMD_ESCAPE + NEG_RECESSIVE + NEG_HI)
    target_genes = list(dict.fromkeys(
        list(b1_df["gene"].head(90))
        + list(b2_df["gene"].head(50))
        + [g for g in (POS_TOXIC_MIS + POS_NMD_ESCAPE + NEG_RECESSIVE + NEG_HI) if g in set(all_df["gene"])]
    ))

    sub = all_df[all_df["gene"].isin(target_genes)].copy().reset_index(drop=True)
    print(f"Enriching {len(sub)} genes (Top Arm B1 + Top Arm B2 + {len(ctrl_genes)} blind controls)...")

    # 1. Open Targets in parallel
    print("[1/3] Querying Open Targets Platform GraphQL API...")
    ot_results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = {ex.submit(fetch_opentargets, row["ensg"]): row["gene"] for _, row in sub.iterrows()}
        for fut in concurrent.futures.as_completed(futs):
            g = futs[fut]
            ot_results[g] = summarize_ot(fut.result())

    # 2. AlphaFold DB 3D spatial clustering in parallel
    print("[2/3] Computing AlphaFold DB 3D C-alpha missense clustering (1,000 permutations each)...")
    af_results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = {}
        for _, row in sub.iterrows():
            g = row["gene"]
            uni = ot_results.get(g, {}).get("uniprot", "")
            pos_str = str(row["mis_aa_positions"]) if pd.notna(row["mis_aa_positions"]) else ""
            aa_pos = [int(x) for x in pos_str.split(",") if x.strip().isdigit()]
            if uni and len(aa_pos) >= 3:
                futs[ex.submit(compute_af_3d_clustering, uni, aa_pos, 1000)] = g
        for fut in concurrent.futures.as_completed(futs):
            af_results[futs[fut]] = fut.result()

    # 3. gnomAD v4 HC pLoF homozygous human knockouts (gentle rate limit: 4 workers)
    print("[3/3] Querying gnomAD v4 GraphQL API for exact HC pLoF homozygous human knockouts...")
    gn_results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_gnomad_hom_plof, row["gene"]): row["gene"] for _, row in sub.iterrows()}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            gn_results[futs[fut]] = fut.result()
            done += 1
            if done % 30 == 0 or done == len(futs):
                print(f"      gnomAD progress: {done}/{len(futs)}")

    # Merge enrichment columns
    enrich_rows = []
    for _, row in sub.iterrows():
        g = row["gene"]
        rec = dict(row)
        rec.update(ot_results.get(g, {}))
        rec.update(af_results.get(g, {}))
        rec.update(gn_results.get(g, {}))

        # Compute Final Stage-2 Safe-to-Silence Score (incorporating 3D clustering + Homozygous KO safety!)
        hom_n = rec.get("hc_plof_hom_total", np.nan)
        has_hom_ko = (pd.notna(hom_n) and hom_n >= 1)
        hom_bonus = 1.0 + 0.35 * math.log1p(hom_n) if has_hom_ko else 0.70

        z3d = rec.get("af_3d_cluster_z", np.nan)
        p3d = rec.get("af_3d_cluster_pval", 1.0)
        frac_ord = rec.get("af_mis_frac_ordered", 0.5)
        cluster_bonus = (1.35 if (pd.notna(p3d) and p3d < 0.05 and pd.notna(z3d) and z3d < -1.5) else 1.0)
        if pd.notna(frac_ord) and frac_ord < 0.3:
            cluster_bonus *= 0.85

        rec["stage2_b1_score"] = round(rec["arm_b1_score"] * hom_bonus * cluster_bonus, 4)
        rec["stage2_b2_score"] = round(rec["arm_b2_safe"] * hom_bonus, 4)
        rec["stage2_final_score"] = round(max(rec["stage2_b1_score"], rec["stage2_b2_score"] * 0.85), 4)
        rec["is_novel_no_clinical_drug"] = (rec.get("ot_max_phase", 0) == 0)
        rec["is_novel_no_oligo"] = (not rec.get("ot_has_oligo_drug", False))
        enrich_rows.append(rec)

    edf = pd.DataFrame(enrich_rows)
    edf.to_csv(RES_DIR / "stage2_enriched_candidates.tsv", sep="\t", index=False)

    # Evaluate Blind Controls after Stage-2 enrichment
    all_pos = set(POS_TOXIC_MIS + POS_NMD_ESCAPE)
    all_neg = set(NEG_RECESSIVE + NEG_HI)
    cdf = edf[edf["gene"].isin(all_pos | all_neg)].copy()
    cdf["label"] = cdf["gene"].isin(all_pos).astype(int)
    cdf["group"] = cdf["gene"].map(
        lambda g: "POS_TOXIC_MIS" if g in POS_TOXIC_MIS else (
            "POS_NMD_ESCAPE" if g in POS_NMD_ESCAPE else (
                "NEG_RECESSIVE" if g in NEG_RECESSIVE else "NEG_HI"
            )
        )
    )

    auroc_naive = roc_auc_score(cdf["label"], cdf["naive_score"])
    auroc_s2 = roc_auc_score(cdf["label"], cdf["stage2_final_score"])
    ap_naive = average_precision_score(cdf["label"], cdf["naive_score"])
    ap_s2 = average_precision_score(cdf["label"], cdf["stage2_final_score"])

    # Novel high-confidence hits passing ALL gates!
    # Gate: Arm B1 (toxic missense) OR Arm B2 (NMD-escape) + LOEUF >= 0.65 + >=1 HC pLoF human homozygote + NO Phase I-IV drug (or NO oligo) + deliverable organ + not pure AR/HI
    novel_b1_strict = edf[
        (edf["loeuf"] >= 0.65)
        & (edf["n_mis_non_edge"] >= 3)
        & (edf["mis_frac"] >= 0.75)
        & (~edf["clingen_hi"].isin(["2", "3"]))
        & (~((edf["gencc_has_AR"]) & (~edf["gencc_has_AD"])))
        & (~((edf["clingen_hi"] == "30") & (~edf["gencc_has_AD"])))
        & (edf["hc_plof_hom_total"].fillna(0) >= 1)
        & (edf["ot_max_phase"].fillna(0) == 0)
    ].sort_values("stage2_b1_score", ascending=False)

    novel_b1_3d = novel_b1_strict[novel_b1_strict["af_3d_cluster_pval"].fillna(1.0) < 0.05]

    novel_b2_strict = edf[
        (edf["n_cds_exons"] > 1)
        & (edf["n_ptc_nmd_escape"] >= 3)
        & (edf["nmd_esc_frac"] >= 0.65)
        & (edf["nmd_esc_pval"] < 0.01)
        & (edf["ot_max_phase"].fillna(0) == 0)
    ].sort_values("stage2_b2_score", ascending=False)

    novel_b2_hom = novel_b2_strict[(novel_b2_strict["loeuf"] >= 0.60) & (novel_b2_strict["hc_plof_hom_total"].fillna(0) >= 1)]

    summary = {
        "n_enriched": len(edf),
        "auroc_naive": round(float(auroc_naive), 4),
        "auroc_stage2": round(float(auroc_s2), 4),
        "auroc_gain": round(float(auroc_s2 - auroc_naive), 4),
        "ap_naive": round(float(ap_naive), 4),
        "ap_stage2": round(float(ap_s2), 4),
        "n_novel_B1_homKO_noDrug": len(novel_b1_strict),
        "n_novel_B1_homKO_3Dcluster_noDrug": len(novel_b1_3d),
        "n_novel_B2_nmdEscape_noDrug": len(novel_b2_strict),
        "n_novel_B2_nmdEscape_homKO_noDrug": len(novel_b2_hom),
    }
    with open(RES_DIR / "stage2_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("\n================ STAGE 2 SMOKE-TEST VERDICT ================")
    for k, v in summary.items():
        print(f"  {k:38s}: {v}")

    print("\n--- Blind Controls (Stage 2) ---")
    ccols = ["gene", "group", "loeuf", "hc_plof_hom_total", "mis_frac", "af_3d_cluster_z", "af_3d_cluster_pval", "nmd_esc_frac", "ot_max_phase", "naive_score", "stage2_final_score"]
    print(cdf.sort_values(["group", "stage2_final_score"], ascending=[True, False])[ccols].to_string(index=False))

    print("\n--- TOP NOVEL Arm B1 Hits (LOEUF>=0.65, Hom-pLoF KO>=1, ZERO Phase I-IV drugs!) ---")
    b1c = ["gene", "loeuf", "hc_plof_hom_total", "n_mis_non_edge", "n_true_lof", "mis_frac", "af_3d_compact_ratio", "af_3d_cluster_pval", "n_human_paralogs", "deliverable_organs", "clinvar_phenotypes"]
    print(novel_b1_strict[b1c].head(30).to_string(index=False))

    print("\n--- TOP NOVEL Arm B2 Hits (NMD-Escape Truncation, ZERO Phase I-IV drugs!) ---")
    b2c = ["gene", "loeuf", "hc_plof_hom_total", "n_ptc_nmd_escape", "n_ptc_nmd_trigger", "nmd_esc_frac", "nmd_esc_pval", "deliverable_organs", "clinvar_phenotypes"]
    print(novel_b2_strict[b2c].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
