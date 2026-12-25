<div align="center">

<img src="assets/banner.svg" width="100%" alt="Hasan Codon Studio — Precision Codon Usage, HGVS Variant and Thermodynamics Workstation"/>

<br>

<img src="logo.webp" width="126" alt="Hasan Codon Studio embroidered emblem"/>

<br>

<img src="https://readme-typing-svg.demolab.com?font=Rajdhani&weight=700&size=21&duration=3000&pause=900&color=A855F7&center=true&vCenter=true&width=780&height=34&lines=22+Validated+Metrics+%C2%B7+Sharp+%26+Li+CAI+%C2%B7+Wright+ENC+%C2%B7+64-Codon+RSCU+Heatmap;Multi-Host+Kazusa+Comparison+%C2%B7+Human+%C2%B7+E.+coli+%C2%B7+Yeast+%C2%B7+Arabidopsis;HGVS+Variant+Consequence+%C2%B7+6-Frame+ORFs+%C2%B7+SantaLucia+Nearest-Neighbour+Tm;Zero-Login+Web+Studio+%2B+Python+CLI+with+%3C+1e-9+Numerical+Parity" alt="Hasan Codon Studio highlights"/>

<br>

[![Live Studio](https://img.shields.io/badge/LIVE-Hasan_Codon_Studio-8B5CF6?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/hasan-codon-studio/)
[![CI Parity](https://img.shields.io/github/actions/workflow/status/tahir-hasan-farooqi/hasan-codon-studio/ci.yml?branch=main&style=for-the-badge&label=CI%20%26%20PARITY&color=34E69A)](https://github.com/tahir-hasan-farooqi/hasan-codon-studio/actions/workflows/ci.yml)
[![Release](https://img.shields.io/badge/Release-v2.0.0-E879F9?style=for-the-badge)](https://github.com/tahir-hasan-farooqi/hasan-codon-studio/releases/tag/v2.0.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-38BDF8?style=for-the-badge)](LICENSE)

[![Portfolio](https://img.shields.io/badge/Portfolio-Tahir_Hasan-4C1D95?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/)
[![Primer Studio](https://img.shields.io/badge/Sister_Tool-Hasan_Primer_Studio-6D28D9?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/hasan-primer-studio/)
[![GitHub](https://img.shields.io/badge/GitHub-tahir--hasan--farooqi-1A1336?style=for-the-badge&logo=github)](https://github.com/tahir-hasan-farooqi)

**by Tahir Hasan** — Biotechnologist · Bioinformatician · MSc Molecular &amp; Medical Biotechnology, University of Verona  
`WE SEEK · WE GAIN · WE GIVE`

</div>

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Overview

Routine sequence and codon bias inspection is commonly fragmented across command-line utilities (`CodonW`, `EMBOSS`), web forms with hidden formulas, and separate variant or melting-temperature calculators. **Hasan Codon Studio** unifies **22 validated codon, compositional, ORF, HGVS variant, and thermodynamic metrics** with interactive charts, an interactive 64-codon RSCU heatmap, and plain-language wet-lab interpretations inside one **free, zero-login, 100% client-side web studio** paired with an identical **zero-dependency Python CLI** (`< 1e-9` numerical parity verified automatically in CI).

Paste any DNA, RNA, or FASTA sequence — or drag &amp; drop a **FASTA, FASTQ, GFF3, VCF, or TXT** file — choose a Kazusa reference host (*H. sapiens*, *E. coli*, *S. cerevisiae*, or *A. thaliana*), and export publication-ready **CSV**, **multi-FASTA**, and **Lab Summary (.txt)** reports instantly.

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## What It Computes

| Domain | Validated Metrics &amp; Capabilities |
| :--- | :--- |
| **Composition &amp; Windows** | Total GC%, positional **GC1 / GC2 / GC3**, synonymous **GC3s**, **CpG Observed/Expected** methylation signature, **GC skew &amp; AT skew**, and interactive **sliding-window GC%** canvas with hover coordinates |
| **Codon Usage &amp; RSCU** | 64-codon counts, percentages, mean &amp; standard deviation, **RSCU** divergence bar chart (`> 1.0` preferred), and an interactive **64-codon genetic code heatmap** |
| **Host Adaptation &amp; Selection** | **Sharp &amp; Li (1987) CAI**, stop-free **Wright (1990) ENC** compared against Wright's neutral `GC3s` curve (`2 + s + 29 / [s² + (1−s)²]`), **Fop**, self-referenced **Codon Pair Bias (CPB)**, and 4-host cross-comparison |
| **Translation &amp; 6-Frame ORFs** | **NCBI Standard Genetic Code (Table 1)** frame `+1` translation, reverse complement (`5′ → 3′`), and 6-frame `ATG → stop` ORF finder mapped to **1-based forward genomic coordinates** |
| **HGVS Variant Consequence** | Deterministic coding prediction for `c.` SNVs (Synonymous, Missense, Nonsense, Start-lost, Stop-lost), `del`, `ins`, `dup`, `delins` (in-frame vs. frameshift), and canonical intronic splice notation (`c.92+1G>A`, `c.93-2A>G`) |
| **Thermodynamics &amp; Files** | **SantaLucia (1998)** nearest-neighbour Tm (`50 mM Na⁺`, `250 nM` oligo) with `ΔH°`, `ΔS°`, annealing temp (`Tm − 5 °C`), `3′` GC clamp, salt-adjusted Tm, Wallace rule, plus **FASTA / FASTQ (Phred Q) / GFF3 / VCF** parsers |

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Reproducible Open Benchmark Results (`v2.0.0`)

Re-run locally anytime with `python benchmarks/benchmark_suite.py --verify` (full machine-readable JSON output in [`benchmarks/benchmark_results.json`](benchmarks/benchmark_results.json)):

| Benchmark Tier | Metric | Verified Result |
| :--- | :--- | :--- |
| **Tier 1 · Mathematical Invariants** | RSCU family conservation max error (`∑ RSCU = degeneracy`) | **`0.00e+00`** |
| **Tier 1 · Mathematical Invariants** | Wright (1990) neutral ENC curve analytical identity error | **`8.55e-15`** |
| **Tier 1 · Thermodynamics (40 Oligos)** | Wallace Rule MAE vs. SantaLucia NN (`18–26 nt`, `50 mM Na⁺`) | **10.48 °C** (max **19.04 °C**) · Salt monotonic **100%** |
| **Tier 1 · HGVS Consequence Panel** | Accuracy across 10 variant classes (including clinical *HBB*) | **10 / 10 (100%)** |
| **Tier 2 · Use Case 1 (Human *INS* → *E. coli*)** | Heterologous optimization: *E. coli* CAI &amp; Fop (100% protein identity) | CAI **0.6537 → 1.0000** (`+0.3463`) · Fop **49.5% → 99.1%** |
| **Tier 2 · Use Case 2 (Human *HBB* Panel)** | HbS `c.20A>T`, β-thalassemia `c.118C>T`, IVS-I-1 `c.92+1G>A` | **Missense** (Glu7Val), **Nonsense** (Gln40\*), **Splice donor** |
| **Tier 3 · Zero-Dependency Throughput** | Pure-Python `hasan_analyse()` runtime (`1 kb` / `10 kb` CDS) | **~1.3–2.1 ms** (`1 kb`) · **~11–13 ms** (`10 kb`) |
| **Parity Gate (`tests/test_parity.py`)** | Python ↔ Live `index.html` JS agreement (14 cases, 22+ metrics, 64 RSCU) | **`8.88e-16` (`< 1e-9`)** |

### Multi-Kingdom Canonical CDS Reference Profile

| Canonical Target | Organism | Length | GC% | ENC (Wright Exp) | Human CAI | *E. coli* CAI | Yeast CAI | *Arabidopsis* CAI |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| ***INS*** (`NM_000207.3`) | *Homo sapiens* | 333 bp | 64.6% | 37.66 (46.01) | **0.843** | 0.654 | 0.496 | 0.716 |
| ***HBB*** (`NM_000518.5`) | *Homo sapiens* | 315 bp | 56.2% | 32.17 (55.66) | **0.865** | 0.625 | 0.610 | 0.802 |
| ***GAPDH*** (`NM_002046.7`) | *Homo sapiens* | 240 bp | 48.8% | 46.27 (57.91) | 0.794 | 0.622 | 0.621 | 0.820 |
| ***lacZ*** (`NC_000913.3`) | *Escherichia coli* | 222 bp | 56.8% | 44.00 (60.49) | 0.690 | **0.719** | 0.558 | 0.745 |
| ***ACT1*** (`NM_001179927.1`) | *S. cerevisiae* | 240 bp | 47.1% | 33.31 (55.36) | 0.677 | 0.604 | **0.811** | 0.867 |
| ***RBCS1A*** (`NM_105379.4`) | *A. thaliana* | 240 bp | 52.5% | 39.95 (59.88) | 0.786 | 0.538 | 0.664 | **0.861** |

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Quick Start

- **Web Studio (Zero Install / Zero Login):** Open **[https://tahir-hasan-farooqi.github.io/hasan-codon-studio/](https://tahir-hasan-farooqi.github.io/hasan-codon-studio/)** or double-click [`index.html`](index.html) offline.
- **Python CLI (Zero External Dependencies — Python 3.10+):**

```bash
# Run on a FASTA/FASTQ file with host comparison, HGVS variant check & CSV export
python hasan_codon_studio.py gene.fasta --host human --variant c.20A>T --csv report.csv

# Full machine-readable JSON output for pipelines
python hasan_codon_studio.py ATGGCTAGCTAA --host ecoli --json
```

- **Run Automated Unit Tests, Python ↔ JS Parity & Benchmarks:**

```bash
python -m unittest discover -s tests -p "test_codon_studio.py" -v
python tests/test_parity.py
python benchmarks/benchmark_suite.py --verify
```

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Honest Scope &amp; Scientific Limitations

> [!NOTE]
> **Research &amp; Educational Use Only**
> - **Kazusa Genome-Wide CAI Reference:** CAI weights are derived from Kazusa genome-wide codon usage tables (*H. sapiens*, *E. coli*, *S. cerevisiae*, *A. thaliana*) rather than organism-specific highly-expressed ribosomal gene sets; cross-species CAI comparisons should consider differences in reference-table uniformity (e.g., *A. thaliana* has a flatter genome-wide distribution than *S. cerevisiae*).
> - **Self-Referenced Codon Pair Bias (CPB):** CPB measures internal adjacent pair enrichment (`mean log(P_obs(a,b) / [P(a)·P(b)])`) against the input sequence's own single-codon frequencies rather than an external organism-wide dicodon matrix.
> - **Fop Denominator Definition:** Optimal codons comprise the single highest-frequency codon per sense amino acid (including single-codon `ATG` Met and `TGG` Trp), divided by all complete triplets in frame `+1` (including any terminal stop codon).
> - **Canonical Splice Notation Only:** Intronic HGVS inputs (e.g., `c.92+1G>A`) flag canonical donor/acceptor positions from HGVS coordinate syntax without validating genomic intronic consensus sequences (`GT…AG`).
> - **ATG-Only 6-Frame ORFs:** Complete ORFs require canonical `ATG` initiation (`ATG → TAA/TAG/TGA`); alternative prokaryotic start codons (`GTG`, `TTG`) are excluded.

<details>
<summary><b>Scientific References (click to expand)</b></summary>
<br>

1. Sharp PM &amp; Li WH (1987). The codon Adaptation Index — a measure of directional synonymous codon usage bias, and its potential applications. *Nucleic Acids Research* 15(3):1281–1295.
2. Wright F (1990). The 'effective number of codons' used in a gene. *Gene* 87(1):23–29.
3. Nakamura Y, Gojobori T &amp; Ikemura T (2000). Codon usage tabulated from international DNA sequence databases: status for the year 2000 (Kazusa Codon Usage Database). *Nucleic Acids Research* 28(1):292.
4. SantaLucia J Jr (1998). Unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *PNAS* 95(4):1460–1465.
5. den Dunnen JT et al. (2016). HGVS Recommendations for the Description of Sequence Variants: 2016 Update. *Human Mutation* 37(6):564–569.

</details>

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

<div align="center">

Use GitHub's **Cite this repository** button or [`CITATION.cff`](CITATION.cff) to cite **Hasan Codon Studio v2.0.0**.

**Hasan Codon Studio** · Crafted by **Tahir Hasan** · `WE SEEK · WE GAIN · WE GIVE` · والسلام

</div>
