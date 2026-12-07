# RNA Dosage-Lever Atlas

**A 100% open-data, mechanism-resolved computational genetics pipeline for identifying RNA therapeutic targets (antisense oligonucleotides / siRNA) across the human genome.**

Instead of scoring genes with black-box ML or generic GWAS rankings, this pipeline enforces **first-principles human genetic causality, NMD/splicing geometry, empirical protein dosage scaling, and strict gnomAD v4 human-knockout forensics** across **19,293 human MANE Select genes** and **9,814 conserved human poison exons**.

> **Privacy Note on Lead Candidate #1:** To preserve translational/IP optionality for an upcoming cellular proof-of-concept pilot, the gene identity, exact Intron 4 coordinates, and four whole-genome-unique (`0/0` `hg38`) 2'-MOE 20-mer ASO sequences for our top untouched Volume-UP candidate are withheld from this public repository (redacted as `LEAD_CANDIDATE_1 [WITHHELD]`). All core screening pipelines, pre-registered benchmarks, forensic QC findings, and blind clinical rediscoveries are fully open and reproducible below.

---

## Key Results at a Glance

### 1. Pre-Registered Blind Benchmark (32 Controls: `0.900` vs. `0.346` AUROC)
A naive `LOEUF + ClinVar` genetic filter performs **worse than random** (`0.346` AUROC, `0.300` AP) on distinguishing safe-to-silence toxic dominant alleles from recessive/haploinsufficient diseases where knockdown would harm patients. Explicitly modeling **missense-vs-LoF skew, MANE NMD-escape geometry (last exon + 50-bp penultimate rule), AlphaFold 3D mutational clustering, strict `PASS`/`LOFTEE HC` human knockouts, and Dual-AR exclusion** lifts performance to **`0.900` AUROC (`1.00` on toxic missense, `0.95` on NMD-escape truncations; `0.840` hardened AP)**.

![Lever B Blind Benchmark ROC and Precision-Recall Curves](figures/fig1_leverB_benchmark_roc.png)

### 2. Two-Thirds of Naive "Volume-UP" Poison-Exon Targets Are Safety or Buffering Traps
Scanning **9,814** human poison exons across **GTEx v8 Brain Cortex ($n=255$) & Liver**, cross-referenced with **Collins et al. (*Cell* 2022) `pHaplo`/`pTriplo`** and **Schukken & Sheltzer (*Genome Research* 2022) CCLE empirical protein-vs-RNA dosage buffering**, reveals that **65.3%** of active haploinsufficient poison-exon disease genes fail basic translational safety or efficacy:
* **55.6%** sit in the **Overdose Danger Zone** (`pTriplo >= 0.75`, including `SYNGAP1` at `pTriplo = 0.984`), requiring tight CNS dose titration.
* **17.9%** of proteomics-measured targets are **post-translationally buffered ("IKEA Table-Leg Trap")**, where lifting mRNA fails to raise steady-state protein because stoichiometric complex partners degrade excess monomers.

![Lever A Dosage Safety and Protein Buffering Map](figures/fig2_leverA_dosage_buffering_map.png)

### 3. Forensic QC & Blind Clinical Rediscoveries (Zero Drug-Database Inputs)
Without feeding clinical-trial or pharma-pipeline labels into target ranking, the pipeline independently recovered four active industry ASO programs while catching severe public-database artifacts that break naive pipelines:

![Forensic QC and Blind Clinical Rediscoveries](figures/fig3_forensic_qc_and_rediscoveries.png)

#### Critical Forensic Failure Modes Caught & Hardened
1. **gnomAD v4 Artifact Blowup:** Naive API queries report `683,000` homozygous pLoF counts in essential RNA Pol II (`POLR2A`) and `79,000` in autism haploinsufficiency gene `SHANK3`. Enforcing strict `filters == []` (`PASS`), `AF < 0.01`, `LOFTEE == HC`, and removing `lc_lof`/`os_lof`/`segdup`/`lcr` flags drops both cleanly to **`0`**, while preserving verified adult human knockouts in `GFAP`, `TNNI3K`, `ANXA11`, `NLRC4`, and `PSTPIP1`.
2. **Bicistronic Readthrough & Young Final-Exon Trap (`C1QTNF5`):** Automated filters flagged `C1QTNF5` (late-onset retinal degeneration) with 2 gnomAD homozygotes—forensic variant inspection caught a **0-bp bicistronic readthrough overlap with `MFRP`** plus a final-exon NMD-escaping frameshift in a **`<30 yr` carrier** (far younger than disease onset), quarantining it cleanly.
3. **Dual-Autosomal-Recessive Exclusion (`ORAI1`, `GJB6`, `CRX`):** Genes causing both dominant GoF and severe recessive LoF syndromes are explicitly quarantined from whole-gene knockdown.

---

## Top Publicly Disclosed Survivors (Post-Forensic Audit)

| Target | Lever | Disease | Forensic Genetic Proof | Translational Status |
| :--- | :--- | :--- | :--- | :--- |
| **`GFAP`** | Volume-DOWN (B1) | Alexander disease | Rank #1; 13 verified human hom-KOs; 3D cluster $p=0.001$ | **Blind rediscovery** (Ionis Phase 3 ASO) |
| **`ANXA11`** | Volume-DOWN (B1) | ALS-23 / FTD-TDP | 2 MANE early-exon hom-KOs (`p.Pro10GlnfsTer141` in **60–65 yr** adult; `p.Arg191Ter`); `ANXA7` is `6.2×` higher in spinal cord → requires `ANXA7`-orthogonal oligo design | **Blind rediscovery** (n-Lorem / *Silence ALS*) |
| **`TNNI3K`** | Volume-DOWN (B1) | Cardiac conduction / HF | **7 healthy human hom-KOs** across 5 MANE null alleles (incl. `p.Glu65Ter` in **55–60 yr** & **65–70 yr** adults); cardioprotective mouse KO; 0 UKB burden | **Untouched** (small-molecule kinase / cardiac RNAi) |
| **`NLRC4`** | Volume-DOWN (B1) | Autoinflammation | 2 MANE mid-gene hom-KOs (`p.Gln306GlyfsTer4`, `p.Lys336Ter`); ultra-tight autoinhibition-latch 3D hotspot (`PDB: 4KXF`, ratio `0.31`, $p=0.001$); serum IL-18 PD biomarker | **Untouched** |
| **`SFTPC`** | Volume-DOWN (B2) | Pulmonary fibrosis | **7/7 last-exon BRICHOS truncations** ($p=5.3\times10^{-4}$); viable/fertile mouse KO; requires full-gene knockdown (never exon skipping) | **Untouched** (inhaled RNA frontier) |
| **`SCN1A` / `SYNGAP1`** | Volume-UP (A) | Dravet / SYNGAP1 ID | Conserved brain cortex poison exons (`12.2%` & `21.4%` steady-state PSI) | **Blind rediscoveries** (Stoke Therapeutics TANGO) |
| **`Lead #1` *(Withheld)*** | Volume-UP (A) | Pediatric NDD (`600+` ClinVar LoFs) | Conserved 97-bp Intron 4 poison exon replicated across 4 human brain cohorts (`14.3%` GTEx Cortex PSI; up to `44.4%` postnatal BrainSpan); `pHaplo = 0.984`, `pTriplo = 0.234`, `SCALES_CLEANLY`; `0/0` `hg38` 20-mers | **Untouched** — 4-week human neuronal pilot ready |

Full public tables: [results/public/](results/public/)

---

## Repository Structure

```text
rna-dosage-lever/
├── figures/                                   # Publication figures (generated from real outputs)
│   ├── fig1_leverB_benchmark_roc.png
│   ├── fig2_leverA_dosage_buffering_map.png
│   └── fig3_forensic_qc_and_rediscoveries.png
├── results/
│   ├── stage1_controls_report.json            # 32-control blind benchmark metrics
│   ├── v1_hardened_summary.json               # Hardened Stage 2 summary metrics
│   ├── leverA_summary.json                    # Poison-exon safety/buffering trap summary
│   └── public/                                # Clean public summary tables (Lead #1 redacted)
│       ├── leverB_tier1_homko_candidates.tsv
│       ├── leverB_tier2_nmd_escape.tsv
│       ├── leverB_forensic_homko_variants.tsv
│       └── leverA_redacted_summary.tsv
└── src/
    ├── download_data.py                       # Fetch MANE v1.5, ClinVar, gnomAD v4.1, ClinGen, GenCC
    ├── stage1_genome_scan.py                  # 19,293-gene Lever B scan + 32-control benchmark
    ├── stage2_deep_enrichment.py              # Open Targets, AlphaFold 3D clustering, gnomAD API
    ├── stage2_v1_hardened.py                  # Strict PASS/LOFTEE HC gnomAD + hardened scoring
    ├── leverB_v2_finalize.py                  # Dual-AR exclusion + UKB rare-variant PheWAS gate
    ├── download_leverA_data.py                # Fetch Collins 2022, Poison Exon Landscape, CCLE proteomics
    ├── leverA_volume_up_atlas.py              # 9,814-exon Lever A overdose + buffering scan
    └── generate_public_assets.py              # Regenerate figures/ and results/public/
```

---

## Reproducing the Pipeline (100% Open Data)

All data sources are open-access (zero IRB, zero dbGaP): **MANE v1.5**, **ClinVar GRCh38**, **gnomAD v4.1**, **ClinGen Dosage Sensitivity**, **GenCC**, **Open Targets v26**, **AlphaFold DB**, **Collins et al. (*Cell* 2022)**, **Poison Exon Landscape / GTEx v8**, and **Schukken & Sheltzer (*Genome Research* 2022)**.

```bash
pip install -r requirements.txt

# 1. Lever B (Volume-DOWN: Safe-to-Silence Dominant Alleles)
python3 src/download_data.py
python3 src/stage1_genome_scan.py
python3 src/stage2_v1_hardened.py
python3 src/leverB_v2_finalize.py

# 2. Lever A (Volume-UP: Conserved Poison-Exon Steric-Blocking ASOs)
python3 src/download_leverA_data.py
python3 src/leverA_volume_up_atlas.py

# 3. Regenerate public tables & figures
python3 src/generate_public_assets.py
```

---

## Collaboration & Preclinical Validation

We are currently preparing a focused 4-week human neuronal cellular proof-of-concept pilot (SMG1i NMD baseline → 3-dose uniform 2'-MOE/PS transfection → Exon-spanning RT-PCR & full-length Western blot) for our untouched pediatric neurodevelopmental lead (`Lead #1`). Academic RNA/iPSC labs, rare-disease foundations, and grantmakers interested in reviewing the confidential 1-page technical dossier are welcome to reach out directly.

## License

Code released under the [MIT License](LICENSE).
