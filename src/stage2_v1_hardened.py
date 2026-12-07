#!/usr/bin/env python3
"""
Stage 2 v1 Hardened Pipeline: Lever B ("Safe-to-Silence" Toxic-Allele Knockdown Atlas)
Runs across ALL Stage-1 Arm B1 (175) + ALL Arm B2 (28) + all 32 blind controls (~220 genes).

Hardening fixes over Smoke Test:
  1. gnomAD v4 strict variant QC: requires PASS (filters == []), AF < 0.01, lof == 'HC', no lc_lof/os_lof -> kills POLR2A/SHANK3 artifacts!
  2. Retry with backoff on gnomAD v4 GraphQL -> eliminates NaN timeouts!
  3. Open Targets v26 mousePhenotypes lethality check (embryonic/preweaning/postnatal/neonatal lethality) + isEssential (DepMap).
  4. Organ-delivery tiering (Tier 1 clinically solved: Liver/Eye/CNS/Lung/Skin) + clean separation of Whole-Gene vs Allele-Specific knockdown.
"""
import concurrent.futures
import json
import math
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from sklearn.metrics import average_precision_score, roc_auc_score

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
query TargetInfoV1($ensg: String!) {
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
    mousePhenotypes {
      modelPhenotypeLabel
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

GNOMAD_QUERY = """
query GenePlofStrict($symbol: String!) {
  gene(gene_symbol: $symbol, reference_genome: GRCh38) {
    symbol
    variants(dataset: gnomad_r4) {
      variant_id
      lof
      lof_filter
      flags
      exome { ac an homozygote_count filters }
      genome { ac an homozygote_count filters }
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

LETHAL_TERMS = (
    "embryonic lethality",
    "preweaning lethality",
    "postnatal lethality",
    "neonatal lethality",
    "perinatal lethality",
    "premature death",
)


def fetch_opentargets(ensg: str):
    cache_file = CACHE_DIR / f"ot_v1_{ensg}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())
    for attempt in range(3):
        try:
            r = requests.post(OT_URL, json={"query": OT_QUERY, "variables": {"ensg": ensg}}, timeout=30)
            r.raise_for_status()
            data = r.json().get("data", {}).get("target")
            if data is not None:
                cache_file.write_text(json.dumps(data))
            return data
        except Exception as e:
            if attempt == 2:
                return {"_error": str(e)}
            time.sleep(1.0)
    return {"_error": "retries_exhausted"}


def fetch_gnomad_hom_plof_strict(symbol: str):
    """Strict PASS-only, AF < 0.01, HC LOFTEE pLoF homozygote & cumulative AF query."""
    cache_file = CACHE_DIR / f"gnomad_v2_{symbol}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())
    for attempt in range(5):
        try:
            r = requests.post(
                GNOMAD_URL,
                json={"query": GNOMAD_QUERY, "variables": {"symbol": symbol}},
                timeout=60,
                headers={"Content-Type": "application/json", "User-Agent": "rna-dosage-lever-v1/1.0"},
            )
            if r.status_code in (429, 502, 503, 504):
                time.sleep(2.5 * (attempt + 1))
                continue
            r.raise_for_status()
            payload = r.json()
            if "errors" in payload and not payload.get("data"):
                time.sleep(2.0 * (attempt + 1))
                continue
            gene = (payload.get("data") or {}).get("gene")
            if gene is None:
                return {"gnomad_status": "not_found"}
            variants = gene.get("variants") or []
            hc_hom_total = 0
            hc_hom_variants = 0
            hc_ac_total = 0
            hc_af_sum = 0.0
            hc_var_count = 0
            artifact_skipped = 0
            for v in variants:
                if v.get("lof") != "HC":
                    continue
                if v.get("lof_filter"):
                    continue
                flags = set(v.get("flags") or [])
                if "lc_lof" in flags or "os_lof" in flags or "segdup" in flags or "lcr" in flags:
                    artifact_skipped += 1
                    continue

                ex = v.get("exome")
                ge = v.get("genome")
                hom = 0
                ac = 0
                an = 0
                passed_any = False

                if ex:
                    ex_filters = ex.get("filters") or []
                    ex_ac = ex.get("ac") or 0
                    ex_an = ex.get("an") or 0
                    ex_af = (ex_ac / ex_an) if ex_an > 0 else 1.0
                    if len(ex_filters) == 0 and ex_af < 0.01:
                        hom += (ex.get("homozygote_count") or 0)
                        ac += ex_ac
                        an += ex_an
                        passed_any = True
                    elif ex_ac > 0:
                        artifact_skipped += 1

                if ge:
                    ge_filters = ge.get("filters") or []
                    ge_ac = ge.get("ac") or 0
                    ge_an = ge.get("an") or 0
                    ge_af = (ge_ac / ge_an) if ge_an > 0 else 1.0
                    if len(ge_filters) == 0 and ge_af < 0.01:
                        hom += (ge.get("homozygote_count") or 0)
                        ac += ge_ac
                        an += ge_an
                        passed_any = True
                    elif ge_ac > 0:
                        artifact_skipped += 1

                if passed_any and ac > 0:
                    hc_var_count += 1
                    hc_ac_total += ac
                    if an > 0:
                        hc_af_sum += ac / an
                    if hom > 0:
                        hc_hom_total += hom
                        hc_hom_variants += 1

            out = {
                "gnomad_status": "ok",
                "hc_plof_variants": hc_var_count,
                "hc_plof_ac_total": hc_ac_total,
                "hc_plof_caf": round(hc_af_sum, 6),
                "hc_plof_hom_total": hc_hom_total,
                "hc_plof_hom_variants": hc_hom_variants,
                "gnomad_artifacts_skipped": artifact_skipped,
            }
            cache_file.write_text(json.dumps(out))
            return out
        except Exception as e:
            if attempt == 4:
                return {"gnomad_status": f"err_{type(e).__name__}"}
            time.sleep(2.5 * (attempt + 1))
    return {"gnomad_status": "retries_exhausted"}


def compute_af_3d_clustering(uniprot_id: str, aa_positions: list, n_perm: int = 1000):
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

    def med_pairwise_dist(coords):
        diff = coords[:, None, :] - coords[None, :, :]
        dmat = np.sqrt(np.sum(diff * diff, axis=-1))
        iu = np.triu_indices(len(coords), k=1)
        return float(np.median(dmat[iu]))

    obs_med = med_pairwise_dist(mis_coords)
    struct_idx = np.where(all_plddt >= 70.0)[0]
    pool_coords = all_coords[struct_idx] if len(struct_idx) >= max(30, len(valid_mis) * 2) else all_coords

    rng = np.random.default_rng(42)
    k = len(valid_mis)
    null_meds = np.empty(n_perm)
    n_pool = len(pool_coords)
    for i in range(n_perm):
        idx = rng.choice(n_pool, size=k, replace=False)
        null_meds[i] = med_pairwise_dist(pool_coords[idx])

    null_mean = float(np.mean(null_meds))
    null_std = float(np.std(null_meds)) + 1e-6
    z_score = (obs_med - null_mean) / null_std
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
            "ot_mouse_lethal": None,
            "ot_mouse_lethal_terms": "",
            "ot_max_phase": 0,
            "ot_unique_drugs": 0,
            "ot_has_oligo_drug": False,
            "ot_modalities": "",
            "ot_top_drugs": "",
            "ot_n_safety_liabilities": 0,
            "n_human_paralogs": 0,
            "deliverable_organs": "",
        }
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

    safety_events = sorted({s.get("event", "") for s in (ot.get("safetyLiabilities") or []) if s.get("event")})

    # Mouse KO lethality check
    mp_labels = [
        (m.get("modelPhenotypeLabel") or "").lower()
        for m in (ot.get("mousePhenotypes") or [])
        if m.get("modelPhenotypeLabel")
    ]
    lethal_hits = sorted({lbl for lbl in mp_labels if any(t in lbl for t in LETHAL_TERMS)})
    mouse_lethal = (len(lethal_hits) > 0) if mp_labels else None

    paralogs = [
        h.get("targetGeneSymbol")
        for h in (ot.get("homologues") or [])
        if h.get("speciesId") == "9606" and "paralog" in (h.get("homologyType") or "").lower()
    ]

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
            if any(k in lbl for k in ["brain", "cortex", "cerebell", "spinal", "hippocamp", "nerve", "amygdala", "striatum", "hypothalam"]):
                organs_expressed.add("CNS(Intrathecal)")
            if "kidney" in lbl or "renal" in lbl:
                organs_expressed.add("Kidney")
            if "lung" in lbl:
                organs_expressed.add("Lung(Inhaled)")
            if "skin" in lbl or "epiderm" in lbl:
                organs_expressed.add("Skin(Topical)")
            if "heart" in lbl or "atrial" in lbl or "ventric" in lbl:
                organs_expressed.add("Heart")

    return {
        "uniprot": uniprot,
        "ot_is_essential": ot.get("isEssential"),
        "ot_mouse_lethal": mouse_lethal,
        "ot_mouse_lethal_terms": "; ".join(lethal_hits[:3])[:120],
        "ot_max_phase": max_phase,
        "ot_unique_drugs": dc.get("count") or 0,
        "ot_has_oligo_drug": has_oligo_drug,
        "ot_modalities": "|".join(sorted(modalities))[:80],
        "ot_top_drugs": "; ".join(sorted(set(top_drugs))[:4])[:160],
        "ot_n_safety_liabilities": len(safety_events),
        "n_human_paralogs": len(set(paralogs)),
        "deliverable_organs": "|".join(sorted(organs_expressed)),
    }


def main():
    all_df = pd.read_csv(RES_DIR / "stage1_all_genes.tsv", sep="\t", low_memory=False)
    b1_df = pd.read_csv(RES_DIR / "stage1_armB1_missense.tsv", sep="\t", low_memory=False)
    b2_df = pd.read_csv(RES_DIR / "stage1_armB2_nmd_escape.tsv", sep="\t", low_memory=False)

    # Enrich ALL 175 Arm B1 + ALL 28 Arm B2 + ALL 32 blind controls!
    target_genes = list(dict.fromkeys(
        list(b1_df["gene"])
        + list(b2_df["gene"])
        + [g for g in (POS_TOXIC_MIS + POS_NMD_ESCAPE + NEG_RECESSIVE + NEG_HI) if g in set(all_df["gene"])]
    ))
    sub = all_df[all_df["gene"].isin(target_genes)].copy().reset_index(drop=True)
    print(f"=== Stage 2 v1 Hardened Enrichment across ALL {len(sub)} genes ===")

    print("[1/3] Querying Open Targets v26 (drugs, DepMap essentiality, mouse KO lethality, expression)...")
    ot_results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = {ex.submit(fetch_opentargets, row["ensg"]): row["gene"] for _, row in sub.iterrows()}
        for fut in concurrent.futures.as_completed(futs):
            ot_results[futs[fut]] = summarize_ot(fut.result())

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

    print("[3/3] Querying gnomAD v4 strict PASS-only (AF<1%, HC LOFTEE) homozygous human knockouts...")
    gn_results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(fetch_gnomad_hom_plof_strict, row["gene"]): row["gene"] for _, row in sub.iterrows()}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            gn_results[futs[fut]] = fut.result()
            done += 1
            if done % 40 == 0 or done == len(futs):
                print(f"      gnomAD strict progress: {done}/{len(futs)}")

    enrich_rows = []
    for _, row in sub.iterrows():
        g = row["gene"]
        rec = dict(row)
        rec.update(ot_results.get(g, {}))
        rec.update(af_results.get(g, {}))
        rec.update(gn_results.get(g, {}))

        hom_n = rec.get("hc_plof_hom_total", np.nan)
        has_hom_ko = (pd.notna(hom_n) and hom_n >= 1)
        hom_bonus = 1.0 + 0.35 * math.log1p(hom_n) if has_hom_ko else 0.72

        # Penalize mouse lethality or DepMap essentiality for WHOLE-GENE knockdown!
        is_ess = rec.get("ot_is_essential") is True
        m_lethal = rec.get("ot_mouse_lethal") is True
        viability_mult = 1.0
        if is_ess:
            viability_mult *= 0.25
        if m_lethal:
            viability_mult *= 0.45

        z3d = rec.get("af_3d_cluster_z", np.nan)
        p3d = rec.get("af_3d_cluster_pval", 1.0)
        cluster_bonus = 1.35 if (pd.notna(p3d) and p3d < 0.05 and pd.notna(z3d) and z3d < -1.5) else 1.0

        rec["v1_b1_whole_gene_score"] = round(rec["arm_b1_score"] * hom_bonus * cluster_bonus * viability_mult, 4)
        rec["v1_b2_whole_gene_score"] = round(rec["arm_b2_safe"] * hom_bonus * viability_mult, 4)
        rec["v1_final_score"] = round(max(rec["v1_b1_whole_gene_score"], rec["v1_b2_whole_gene_score"] * 0.85), 4)

        # Modality recommendation tag
        loeuf = rec.get("loeuf", np.nan)
        if rec["clingen_hi"] in {"2", "3"} or (pd.notna(loeuf) and loeuf < 0.5) or is_ess or m_lethal:
            rec["recommended_knockdown_strategy"] = "Allele-Specific Only (Whole-Gene Unsafe)"
        elif has_hom_ko and not m_lethal and not is_ess:
            rec["recommended_knockdown_strategy"] = "Tier-1 Whole-Gene Knockdown (Hom-KO + Viable)"
        else:
            rec["recommended_knockdown_strategy"] = "Tier-2 Whole-Gene Candidate (Needs Hom-KO/PheWAS Check)"

        enrich_rows.append(rec)

    edf = pd.DataFrame(enrich_rows)
    edf.to_csv(RES_DIR / "v1_hardened_atlas.tsv", sep="\t", index=False)

    # Evaluate Blind Controls
    all_pos = set(POS_TOXIC_MIS + POS_NMD_ESCAPE)
    all_neg = set(NEG_RECESSIVE + NEG_HI)
    cdf = edf[edf["gene"].isin(all_pos | all_neg)].copy()
    cdf["label"] = cdf["gene"].isin(all_pos).astype(int)
    auroc_naive = roc_auc_score(cdf["label"], cdf["naive_score"])
    auroc_v1 = roc_auc_score(cdf["label"], cdf["v1_final_score"])
    ap_naive = average_precision_score(cdf["label"], cdf["naive_score"])
    ap_v1 = average_precision_score(cdf["label"], cdf["v1_final_score"])

    # Tier-1 Cleanest Whole-Gene Knockdown Candidates (NO Phase I-IV drugs, PASS-only Hom-KO >= 1, NOT mouse lethal, NOT DepMap essential, LOEUF >= 0.65)
    tier1_b1 = edf[
        (edf["loeuf"] >= 0.65)
        & (edf["n_mis_non_edge"] >= 3)
        & (edf["mis_frac"] >= 0.75)
        & (~edf["clingen_hi"].isin(["2", "3"]))
        & (~((edf["gencc_has_AR"]) & (~edf["gencc_has_AD"])))
        & (~((edf["clingen_hi"] == "30") & (~edf["gencc_has_AD"])))
        & (edf["hc_plof_hom_total"].fillna(0) >= 1)
        & (edf["ot_is_essential"] != True)
        & (edf["ot_mouse_lethal"] != True)
        & (edf["ot_max_phase"].fillna(0) == 0)
    ].sort_values("v1_b1_whole_gene_score", ascending=False)
    tier1_b1.to_csv(RES_DIR / "v1_tier1_novel_armB1.tsv", sep="\t", index=False)

    # Tier-1 Clean Arm B2 (NMD-Escape, LOEUF >= 0.65, NOT mouse lethal, NOT essential, 0 drugs)
    tier1_b2 = edf[
        (edf["n_cds_exons"] > 1)
        & (edf["n_ptc_nmd_escape"] >= 3)
        & (edf["nmd_esc_frac"] >= 0.65)
        & (edf["nmd_esc_pval"] < 0.01)
        & (edf["loeuf"] >= 0.65)
        & (edf["ot_is_essential"] != True)
        & (edf["ot_mouse_lethal"] != True)
        & (edf["ot_max_phase"].fillna(0) == 0)
    ].sort_values("v1_b2_whole_gene_score", ascending=False)
    tier1_b2.to_csv(RES_DIR / "v1_tier1_novel_armB2.tsv", sep="\t", index=False)

    gnomad_ok = int((edf["gnomad_status"] == "ok").sum())
    summary = {
        "n_genes_enriched": len(edf),
        "gnomad_strict_ok": gnomad_ok,
        "gnomad_strict_missing": len(edf) - gnomad_ok,
        "auroc_naive": round(float(auroc_naive), 4),
        "auroc_v1_hardened": round(float(auroc_v1), 4),
        "ap_naive": round(float(ap_naive), 4),
        "ap_v1_hardened": round(float(ap_v1), 4),
        "n_tier1_novel_B1_homKO_viable_noDrug": len(tier1_b1),
        "n_tier1_novel_B1_3Dcluster": int((tier1_b1["af_3d_cluster_pval"].fillna(1.0) < 0.05).sum()),
        "n_tier1_novel_B2_nmdEscape_viable_noDrug": len(tier1_b2),
    }
    with open(RES_DIR / "v1_hardened_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("\n================ V1 HARDENED ATLAS SUMMARY ================")
    for k, v in summary.items():
        print(f"  {k:42s}: {v}")

    print("\n--- Sanity Check on Previously Buggy Genes (POLR2A, SHANK3, PPM1D, UMOD) ---")
    chk = edf[edf["gene"].isin(["POLR2A", "SHANK3", "PPM1D", "UMOD", "GFAP", "MYOC", "TTR", "C1QTNF5", "NLRC4", "SEMA6B"])]
    print(chk[["gene", "loeuf", "gnomad_status", "hc_plof_hom_total", "gnomad_artifacts_skipped", "ot_mouse_lethal", "ot_is_essential", "ot_max_phase", "recommended_knockdown_strategy"]].to_string(index=False))

    print("\n--- TIER-1 NOVEL ARM B1 (Hom-KO >=1, Viable Mouse KO, Non-Essential, 0 Drugs) ---")
    b1c = ["gene", "loeuf", "hc_plof_hom_total", "n_mis_non_edge", "n_true_lof", "mis_frac", "af_3d_compact_ratio", "af_3d_cluster_pval", "ot_mouse_lethal", "n_human_paralogs", "deliverable_organs", "clinvar_phenotypes"]
    print(tier1_b1[b1c].head(35).to_string(index=False))

    print("\n--- TIER-1 NOVEL ARM B2 (NMD-Escape Last-Exon, LOEUF>=0.65, Viable Mouse KO, 0 Drugs) ---")
    b2c = ["gene", "loeuf", "hc_plof_hom_total", "hc_plof_caf", "n_ptc_nmd_escape", "n_ptc_nmd_trigger", "nmd_esc_frac", "nmd_esc_pval", "ot_mouse_lethal", "deliverable_organs", "clinvar_phenotypes"]
    print(tier1_b2[b2c].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
