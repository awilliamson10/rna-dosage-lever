#!/usr/bin/env python3
"""Download open public datasets for Lever B (Safe-to-Silence Toxic-Allele Knockdown Atlas) smoke test."""
import os
import re
import sys
import urllib.request
from pathlib import Path
import requests

DATA_DIR = Path("/Users/aw/projects/rna-dosage-lever/data")
DATA_DIR.mkdir(parents=True, exist_ok=True)


def download_file(urls, dest_path: Path, desc: str):
    if dest_path.exists() and dest_path.stat().st_size > 1000:
        print(f"[SKIP] {desc}: already exists ({dest_path.stat().st_size / 1e6:.2f} MB)")
        return True
    if isinstance(urls, str):
        urls = [urls]
    for url in urls:
        print(f"[GET]  {desc} <- {url}")
        try:
            with requests.get(url, stream=True, timeout=120, headers={"User-Agent": "rna-dosage-lever-research/1.0"}) as r:
                r.raise_for_status()
                total = int(r.headers.get("content-length", 0))
                tmp = dest_path.with_suffix(dest_path.suffix + ".part")
                downloaded = 0
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
                            downloaded += len(chunk)
                tmp.rename(dest_path)
                print(f"[OK]   {desc}: {downloaded / 1e6:.2f} MB saved to {dest_path.name}")
                return True
        except Exception as e:
            print(f"[WARN] Failed {url}: {e}")
    print(f"[FAIL] Could not download {desc}")
    return False


def discover_mane_urls():
    base = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/"
    r = requests.get(base, timeout=30)
    r.raise_for_status()
    summary_m = re.findall(r'href="(MANE\.GRCh38\.v[\d.]+\.summary\.txt\.gz)"', r.text)
    gff_m = re.findall(r'href="(MANE\.GRCh38\.v[\d.]+\.ensembl_genomic\.gff\.gz)"', r.text)
    summary_url = base + summary_m[0] if summary_m else None
    gff_url = base + gff_m[0] if gff_m else None
    return summary_url, gff_url


def main():
    ok = True
    ok &= download_file(
        [
            "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv",
            "https://search.clinicalgenome.org/kb/downloads/ClinGen_gene_curation_list_GRCh38.tsv",
        ],
        DATA_DIR / "clingen_dosage.tsv",
        "ClinGen Dosage Sensitivity GRCh38",
    )

    ok &= download_file(
        [
            "https://search.thegencc.org/download/action/submissions-export-tsv",
            "https://search.thegencc.org/download/action/submissions-export-csv",
        ],
        DATA_DIR / "gencc_submissions.tsv",
        "GenCC Gene-Disease Submissions",
    )

    ok &= download_file(
        [
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
        ],
        DATA_DIR / "gnomad_v4.1_constraint.tsv",
        "gnomAD v4.1 Constraint Metrics",
    )

    try:
        summary_url, gff_url = discover_mane_urls()
        if summary_url:
            ok &= download_file(summary_url, DATA_DIR / "mane_summary.txt.gz", "MANE GRCh38 Summary")
        if gff_url:
            ok &= download_file(gff_url, DATA_DIR / "mane_ensembl.gff.gz", "MANE GRCh38 Ensembl GFF3")
    except Exception as e:
        print(f"[WARN] MANE discovery failed: {e}")
        ok = False

    ok &= download_file(
        [
            "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
        ],
        DATA_DIR / "clinvar_variant_summary.txt.gz",
        "ClinVar Variant Summary",
    )

    print("\n--- Download Summary ---")
    for p in sorted(DATA_DIR.iterdir()):
        print(f"  {p.name:40s} {p.stat().st_size / 1e6:8.2f} MB")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
