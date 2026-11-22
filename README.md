# Clinical Pharmacogenomics: Star-Allele Calling & CPIC/DPWG Drug Recommendations

*WGS pharmacogenomics workflow calling star alleles with `PharmCAT`, resolving the difficult *CYP2D6* locus (deletions, duplications, *CYP2D6/CYP2D7* hybrids) with `Cyrius` and `Aldy`, and producing CPIC/DPWG-based drug recommendation reports.*

---

## Overview

Pharmacogenes are hard to genotype: alleles are defined by haplotypes (star alleles), not single variants, and *CYP2D6* sits next to the near-identical pseudogene *CYP2D7*, with copy-number changes and hybrid genes. This repository builds a lockfile-reproducible **Snakemake + Pixi** PGx workflow validated against **CDC GeT-RM** consensus genotypes:

1. **Upstream Processing:** `fastp` → `BWA-MEM` → `MarkDuplicates` → `mosdepth` (coverage across PGx genes).
2. **Targeted Variant Calling:** `HaplotypeCaller` forced at PharmCAT positions (`--alleles` / emit all sites) so reference calls are explicit.
3. **Star-Allele Calling:**
   * **PharmCAT:** VCF preprocessor → Named Allele Matcher → phenotype → CPIC/DPWG recommendations.
   * **Cyrius:** WGS-specific *CYP2D6* caller (copy number + hybrids).
   * **Aldy:** ILP-based star-allele caller for *CYP2D6* and other genes, used as a cross-check.
4. **Integration:** Feed the *CYP2D6* diplotype from Cyrius into PharmCAT (outside-call file) for the final report.
5. **Validation:** Diplotype concordance vs. GeT-RM consensus per gene.

---

## Pipeline Architecture

```text
FASTQ (1000 Genomes / Coriell GeT-RM samples, HG002)
  │
  ▼
[fastp ─► BWA-MEM ─► MarkDuplicates ─► mosdepth (PGx gene coverage)]
  │                                   │
  ▼                                   ▼
[HaplotypeCaller at PharmCAT sites]   [Cyrius CYP2D6]   [Aldy CYP2D6 / panel]
  │                                   │                     │
  ▼                                   └──────┬──────────────┘
[PharmCAT preprocessor]                      ▼
  │                               [CYP2D6 outside-call file]
  └───────────────┬──────────────────────────┘
                  ▼
     [PharmCAT matcher ─► phenotyper ─► CPIC/DPWG reporter]
                  │
                  ▼
     [Concordance vs GeT-RM + Quarto PGx Report]
```

---

## Analytical Validation (CDC GeT-RM)

*Concordance will be populated upon completion of Phase 3 validation.*

| Gene | Caller | Truth | Samples | Diplotype Concordance |
| :--- | :--- | :--- | :---: | :---: |
| **CYP2D6** | Cyrius | GeT-RM consensus | *TBD* | *TBD* |
| **CYP2D6** | Aldy | GeT-RM consensus | *TBD* | *TBD* |
| **CYP2C19** | PharmCAT | GeT-RM consensus | *TBD* | *TBD* |
| **CYP2C9** | PharmCAT | GeT-RM consensus | *TBD* | *TBD* |
| **DPYD / TPMT / NUDT15 / SLCO1B1** | PharmCAT | GeT-RM consensus | *TBD* | *TBD* |

---

## Project Roadmap & TODOs

### Phase 0: Pixi Environment & Task Setup
- [x] `pixi.toml` + `pixi.lock` with `default` (Snakemake, BWA, GATK4), `pharmcat` (Java + Python runtime for PharmCAT), `cyrius` (runtime deps), `aldy` (PyPI) and `report` environments. Check `pixi.toml` for linux-64-only environments.
- [ ] Download the **PharmCAT** release jar and VCF preprocessor (`pharmcat_vcf_preprocessor.py` + `pharmcat_positions.vcf.bgz`) from the PharmCAT GitHub releases into `tools/pharmcat/`, then `pip install` the preprocessor requirements inside the `pharmcat` environment. It runs with `pixi run -e pharmcat java -jar tools/pharmcat/pharmcat.jar`.
- [ ] Clone **Cyrius** into `tools/Cyrius` (`git clone https://github.com/Illumina/Cyrius`). It is not on bioconda; run it with `pixi run -e cyrius python tools/Cyrius/star_caller.py`.
- [ ] Note Aldy's licence terms (free for academic use) in the README before relying on it.

### Phase 1: Dataset & Reference Setup
- [ ] `GRCh38` reference + indices (PharmCAT expects GRCh38).
- [ ] Choose 10–20 GeT-RM samples that have 1000 Genomes 30x high-coverage WGS (NYGC). Include *CYP2D6* deletions (\*5), duplications (xN) and hybrids (\*36, \*13).
- [ ] Download the GeT-RM consensus genotype tables (Pratt et al. 2016; Gaedigk et al. 2019) into `resources/truth/`.
- [ ] *Test profile:* extract PGx gene regions (±50 kb) from the BAMs/CRAMs to keep inputs small. Cyrius needs reads from the *CYP2D6/2D7* region plus its normalisation regions, so check its docs before subsetting.

### Phase 2: Core Snakemake Pipeline
- [ ] **`align_qc.smk`:** alignment + PGx-region coverage report.
- [ ] **`call.smk`:** `HaplotypeCaller` restricted to PharmCAT positions (`pharmcat_positions.vcf.bgz`), emitting reference calls.
- [ ] **`pharmcat.smk`:** `pharmcat_vcf_preprocessor` → `pharmcat` (matcher, phenotyper, reporter; JSON + HTML).
- [ ] **`cyp2d6.smk`:** Cyrius and Aldy (`aldy genotype -p wgs -g CYP2D6`); write the PharmCAT outside-call TSV from Cyrius.

### Phase 3: Validation & Reporting
- [ ] **`workflow/scripts/concordance.py`:** normalise diplotype notation and compute per-gene concordance vs. GeT-RM; list discordant samples with reasons.
- [ ] **Quarto report:** per-sample diplotype → phenotype → drug recommendation table (CPIC/DPWG), *CYP2D6* copy-number plot, concordance summary.

---

## Repository Structure

```text
pgx-cpic-smk/
├── pixi.toml / pixi.lock
├── config/          (config.yaml, config_test.yaml, samples.tsv)
├── workflow/
│   ├── Snakefile
│   ├── rules/       (align_qc, call, pharmcat, cyp2d6, benchmark, report)
│   └── scripts/     (concordance.py, report.qmd)
├── tools/           (Cyrius clone, not committed)
└── README.md
```

---

## Quick Start (Target Interface)

```bash
git clone https://github.com/nesirli/pgx-cpic-smk.git
cd pgx-cpic-smk
pixi install --all
pixi run dry-run
pixi run test
```

---

## Disclaimer
Built for bioinformatics learning, portfolio demonstration and research benchmarking with public reference data. Drug recommendations are illustrative and not for clinical prescribing decisions.
