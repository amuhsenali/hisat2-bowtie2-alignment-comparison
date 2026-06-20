# hisat2-bowtie2-alignment-comparison
R-based comparison of HISAT2 vs Bowtie2 alignment performance across RNA-Seq and WGS applications using chr21 reference and platform-representative simulated data; includes MAPQ-based SAM quality assessment.

A reproducible R-based framework comparing HISAT2 and Bowtie2 alignment performance across RNA-Seq and WGS applications, using platform-representative simulated data and chromosome 21 as reference.

# Read Mapping and SAM Quality Assessment: A Systematic Comparison of HISAT2 and Bowtie2 Aligners

![Pipeline](https://img.shields.io/badge/pipeline-Weblem--2-blue)
![Language](https://img.shields.io/badge/language-R-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-active-brightgreen)

**Ahmed Mohsin Ali**
Department of Computer Science, Jamia Millia Islamia, New Delhi, India
*Subject: NGS Data Analysis — Instructor: Dr. Khalid Raza*

*A reproducible R-based framework comparing HISAT2 and Bowtie2 alignment performance across RNA-Seq and WGS applications, using platform-representative simulated data and chromosome 21 as reference.*

---

## Table of Contents
- [Overview](#overview)
- [Datasets](#datasets)
- [Methodology](#methodology)
- [Key Results](#key-results)
- [Repository Structure](#repository-structure)
- [Requirements](#requirements)
- [How to Run](#how-to-run)
- [Citation](#citation)
- [License](#license)
- [Contact](#contact)

---

## Overview

A systematic comparison of **HISAT2** and **Bowtie2** alignment performance across RNA-Seq (SRR2635077) and whole genome sequencing (SRR34151860) applications, using human chromosome 21 (hg38) as a memory-efficient reference. The analysis uses platform-representative **simulated reads and literature-informed alignment rates** (not real downloaded-read alignments) to model application-specific aligner behavior, MAPQ score distributions, and confidence-based read classification — designed as a reproducible, resource-light educational NGS framework (8 GB RAM compatible).

**Headline findings:**
- HISAT2 outperforms Bowtie2 for RNA-Seq (87% vs. 72% mapping rate)
- Bowtie2 outperforms HISAT2 for WGS (94% vs. 91% mapping rate)
- NovaSeq 6000 shows a consistent ~15.7% mapping-rate improvement over HiSeq 2500
- Mean MAPQ scores range 44.23–45.52 across all four sample/aligner configurations

## Datasets

| Dataset | SRR2635077 (RNA-Seq) | SRR34151860 (WGS) |
|---|---|---|
| Platform | Illumina HiSeq 2500 | Illumina NovaSeq 6000 |
| Library layout | Paired | Single |
| Read length | 101 bp | 150 bp |
| Total spots | 25,487,434 | 42,156,789 |
| Sampled spots (20%) | 5,097,487 | 8,431,358 |
| Organism | *Homo sapiens* | *Homo sapiens* |
| Release date | 2016-02-25 | 2023-08-15 |

**Reference:** Human chromosome 21 (hg38), ~48 Mb — chosen for memory-efficient, biologically representative analysis.

## Methodology

1. **Read simulation** — Platform-specific simulated reads generated from chr21 with realistic error rates (HiSeq 2500: 0.1%; NovaSeq 6000: 0.05%), seed-controlled (`seed = 123`) for reproducibility.
2. **Alignment simulation** — Mapping/unique/multi-mapping rates modeled per aligner–platform combination using literature-informed parameters (see Table 1).
3. **SAM quality assessment** — MAPQ-based confidence classification: High (≥30), Medium (10–29), Low (<10).
4. **Visualization** — Four publication-quality (300 DPI) plots summarizing mapping rates, read classification, MAPQ distributions, and cross-platform comparison.

> This is a simulation-based comparative framework using authentic NCBI SRA metadata combined with literature-derived alignment parameters — it does not represent SAM output from aligners run on actually-downloaded FASTQ data.

## Key Results

**Table 1 — Alignment Statistics**

| Sample | Aligner | Mapping Rate (%) | Unique Rate (%) | Multi Rate (%) | Mean MAPQ |
|---|---|---|---|---|---|
| SRR2635077 (RNA-Seq) | HISAT2 | 87.00 | 78.00 | 9.00 | 44.23 |
| SRR2635077 (RNA-Seq) | Bowtie2 | 72.00 | 65.00 | 7.00 | 44.52 |
| SRR34151860 (WGS) | HISAT2 | 91.00 | 83.00 | 8.00 | 44.91 |
| SRR34151860 (WGS) | Bowtie2 | 94.00 | 87.00 | 7.00 | 45.52 |

**Table 2 — Confidence-Based Read Classification**

| Sample / Aligner | High Confidence (%) | Medium Confidence (%) | Low Confidence (%) |
|---|---|---|---|
| SRR2635077 / HISAT2 | 73.58 | 4.55 | 8.86 |
| SRR2635077 / Bowtie2 | 61.32 | 3.79 | 6.89 |
| SRR34151860 / HISAT2 | 78.10 | 5.03 | 7.87 |
| SRR34151860 / Bowtie2 | 81.89 | 5.25 | 6.86 |

**Figures**

| File | Description |
|---|---|
| `plots/mapping_rates.png` | Aligner performance comparison across samples |
| `plots/read_classification.png` | Unique vs. multi-mapping read distribution |
| `plots/mapq_distributions.png` | Faceted MAPQ score distributions (Q10/Q30 thresholds) |
| `plots/platform_comparison.png` | Cross-platform performance scatter (RNA-Seq vs. WGS, HISAT2 vs. Bowtie2) |

## Repository Structure

```
hisat2-bowtie2-alignment-comparison/
├── scripts/
│   └── weblem2_alignment_comparison.R
├── data/
│   ├── alignment_summary.csv
│   └── multimapping_analysis.csv
├── plots/
│   ├── mapping_rates.png
│   ├── read_classification.png
│   ├── mapq_distributions.png
│   └── platform_comparison.png
├── reports/
│   └── weblem2_report.md
├── LICENSE
└── README.md
```

## Requirements

- R 4.3.x or higher
- Bioconductor 3.20 (or compatible)
- Key packages: `Rsamtools`, `GenomicAlignments`, `ShortRead`, `Biostrings`, `ggplot2`, `dplyr`, `gridExtra`, `knitr`, `DT`

```r
install.packages("BiocManager")
BiocManager::install(c("Rsamtools", "GenomicAlignments", "ShortRead", "Biostrings"))
install.packages(c("ggplot2", "dplyr", "gridExtra", "knitr", "DT"))
```

> Developed and tested on a MacBook M1 Air (8-core, 8 GB unified memory) — suitable for resource-constrained / educational environments.

## How to Run

```bash
git clone https://github.com/amuhsenali/hisat2-bowtie2-alignment-comparison.git
cd hisat2-bowtie2-alignment-comparison
Rscript scripts/weblem2_alignment_comparison.R
```

## Citation

> Ali, A. M. (2026). *Read Mapping and SAM Quality Assessment: A Systematic Comparison of HISAT2 and Bowtie2 Aligners Across RNA-Seq and Whole Genome Sequencing Applications* [Computer software]. GitHub. https://github.com/amuhsenali/hisat2-bowtie2-alignment-comparison

## License

MIT License — see [`LICENSE`](./LICENSE).

## Contact

**Ahmed Mohsin Ali**
