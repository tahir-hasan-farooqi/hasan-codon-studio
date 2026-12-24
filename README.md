<div align="center">

<img src="logo.webp" width="118" alt="Hasan Codon Studio emblem"/>

# Hasan Codon Studio

**Precision codon, sequence, variant &amp; thermodynamics analysis — built for bench and computational biologists.**

by **Tahir Hasan** — Biotechnologist · Bioinformatician · MSc Molecular &amp; Medical Biotechnology, University of Verona

[![Live App](https://img.shields.io/badge/LIVE-Hasan_Codon_Studio-8B5CF6?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/hasan-codon-studio/)
[![Portfolio](https://img.shields.io/badge/Portfolio-Tahir_Hasan-E879F9?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/)
[![GitHub](https://img.shields.io/badge/GitHub-tahir--hasan--farooqi-1A1336?style=for-the-badge&logo=github)](https://github.com/tahir-hasan-farooqi)

`WE SEEK · WE GAIN · WE GIVE`

</div>

---

Paste any DNA/RNA/FASTA sequence — or drop a **FASTA, FASTQ, GFF3, VCF, or TXT** file — pick a reference host organism, and inspect live charts, heatmaps, lab interpretations, and exports. Runs 100% locally in your browser or directly from the Python CLI with full numerical parity.

## What It Computes

| Domain | Validated Metrics &amp; Tools |
| :--- | :--- |
| **Composition** | GC content, GC1 / GC2 / GC3, synonymous GC3s, CpG Observed/Expected, GC &amp; AT skew, interactive sliding-window GC% profile |
| **Codon Usage** | 64-codon counts &amp; percentages, mean &amp; standard deviation, RSCU divergence chart, interactive 64-codon genetic code heatmap |
| **Host Adaptation** | Sharp &amp; Li CAI, Wright (1990) ENC + expected neutral GC3s curve, Fop, codon pair bias, 4-host comparison (*H. sapiens*, *E. coli*, *S. cerevisiae*, *A. thaliana*) |
| **Translation &amp; ORFs** | NCBI Standard Code translation, 6-frame ORF finder with 1-based forward genomic coordinates |
| **HGVS Variants** | Synonymous, missense, nonsense, start-lost, stop-lost, frameshift, in-frame indel, `dup`, `delins`, intronic &amp; canonical splice sites |
| **Thermodynamics** | Wallace rule, salt-adjusted Tm, SantaLucia (1998) nearest-neighbour Tm, annealing temperature, ΔH, ΔS, 3′ GC clamp |
| **Sequence &amp; Export** | Reverse complement, one-click Copy tools, CSV report, multi-FASTA export, and printable `.txt` lab summary |

## Scientific Standards

- **Genetic Code:** NCBI Standard Genetic Code (Table 1)
- **Codon Usage Reference:** Kazusa Codon Usage Database (*Homo sapiens*, *Escherichia coli*, *Saccharomyces cerevisiae*, *Arabidopsis thaliana*)
- **Indices:** Sharp &amp; Li (1987) CAI · Wright (1990) ENC (stop-excluded with missing-class fallback) · SantaLucia (1998) Nearest-Neighbour thermodynamics (50 mM Na⁺, 250 nM oligo)

## Quick Start

- **Web Studio:** Open [https://tahir-hasan-farooqi.github.io/hasan-codon-studio/](https://tahir-hasan-farooqi.github.io/hasan-codon-studio/) or double-click `index.html` offline.
- **Python CLI (Zero External Dependencies):**

```bash
# Run on default sequence
python3 hasan_codon_studio.py

# Analyse a FASTA / FASTQ file against E. coli and export CSV
python3 hasan_codon_studio.py gene.fasta --host ecoli --variant c.6T>C --csv report.csv

# Full machine-readable JSON output
python3 hasan_codon_studio.py ATGGCTAGCTAA --host human --json
```

---

<div align="center">

**Hasan Codon Studio** · Crafted by **Tahir Hasan** · `WE SEEK · WE GAIN · WE GIVE` · والسلام

</div>
