#!/usr/bin/env python3
"""Download 100% open datasets for Lever A (Volume-UP: Proteostasis- & Overdose-Gated Poison-Exon Atlas)."""
from pathlib import Path
import requests

DATA_DIR = Path("/Users/aw/projects/rna-dosage-lever/data/leverA")
DATA_DIR.mkdir(parents=True, exist_ok=True)


def get_file(url: str, dest: Path, desc: str):
    if dest.exists() and dest.stat().st_size > 200:
        print(f"[SKIP] {desc}: exists ({dest.stat().st_size/1e6:.2f} MB)")
        return True
    print(f"[GET]  {desc} <- {url}")
    try:
        r = requests.get(url, timeout=60, headers={"User-Agent": "rna-dosage-lever/1.0"})
        r.raise_for_status()
        dest.write_bytes(r.content)
        print(f"[OK]   {desc}: {len(r.content)/1e6:.2f} MB")
        return True
    except Exception as e:
        print(f"[WARN] {desc} failed: {e}")
        return False


def list_gh_files(repo: str):
    for br in ("main", "master"):
        r = requests.get(f"https://api.github.com/repos/{repo}/git/trees/{br}?recursive=1", timeout=20)
        if r.status_code == 200:
            return br, [x["path"] for x in r.json().get("tree", []) if x["type"] == "blob"]
    return None, []


def main():
    # 1. Collins et al. 2022 pHaplo / pTriplo
    get_file(
        "https://zenodo.org/api/records/6347673/files/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz/content",
        DATA_DIR / "collins_2022_dosage_sensitivity.tsv.gz",
        "Collins 2022 pHaplo/pTriplo",
    )

    # 2. dgaolab/Poison_Exon_Landscape (filtered poison exons + GTEx Brain Cortex & Liver PSI)
    pe_base = "https://raw.githubusercontent.com/dgaolab/Poison_Exon_Landscape/main/"
    pe_files = [
        ("data/spliceIDs_ref.poison_exon.no_ir.GRCh38.GencodeV26.filtered.txt", "poison_exons_gencode_filtered.txt"),
        ("example_data/gtex/Brain_Cortex.poison_exon.numerator.out.tab.gz", "gtex_brain_cortex_pe_num.tab.gz"),
        ("example_data/gtex/Brain_Cortex.poison_exon.denominator.out.tab.gz", "gtex_brain_cortex_pe_den.tab.gz"),
        ("example_data/gtex/Liver.poison_exon.numerator.out.tab.gz", "gtex_liver_pe_num.tab.gz"),
        ("example_data/gtex/Liver.poison_exon.denominator.out.tab.gz", "gtex_liver_pe_den.tab.gz"),
    ]
    for rel, local in pe_files:
        if not get_file(pe_base + rel, DATA_DIR / local, local):
            get_file(pe_base.replace("/main/", "/master/") + rel, DATA_DIR / local, local)

    # 3. Inspect & download empirical CCLE/DepMap dosage buffering tables from Sheltzer lab repos
    for repo in ("kschukken/Genome_Research_Protein_Dosage", "sheltzer-lab/DosageCompensationFactors"):
        br, files = list_gh_files(repo)
        print(f"\nRepo {repo} ({br}): {len(files)} files")
        data_files = [f for f in files if any(f.lower().endswith(ext) for ext in (".csv", ".tsv", ".txt", ".csv.gz", ".tsv.gz", ".xlsx")) and not f.startswith(".")]
        for f in data_files[:25]:
            print("  ", f)
        # Auto-download promising buffering/compensation CSV/TSV files
        for f in data_files:
            fl = f.lower()
            if any(k in fl for k in ("buffer", "compensat", "dosage", "corum", "complex", "ccle", "gene", "score", "supp", "table")):
                safe = f"{repo.split('/')[0]}__{Path(f).name}"
                get_file(f"https://raw.githubusercontent.com/{repo}/{br}/{f}", DATA_DIR / safe, safe)


if __name__ == "__main__":
    main()
