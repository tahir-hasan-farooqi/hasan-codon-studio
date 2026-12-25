# Changelog

All notable changes to **Hasan Codon Studio** are documented here. This project adheres to [Semantic Versioning](https://semver.org/).

## [2.0.0] — 2026-12-25

### Publication-Grade Validation, Reproducibility & Performance Release
- **Automated Verification & Parity CI (`.github/workflows/ci.yml`):** Added continuous integration running Python unit tests, live `index.html` JavaScript syntax + `< 1e-9` Python ↔ JavaScript numerical parity verification, and open benchmark verification on every push.
- **Comprehensive Unit Test Suite (`tests/test_codon_studio.py`):** Added 24 unit, biophysical invariant, clinical HGVS (*HBB* `c.20A>T`, `c.92+1G>A`, `c.118C>T`), ORF coordinate, file parser (`FASTA`/`FASTQ`/`VCF`/`GFF3`), and CLI tests.
- **Live Browser-Engine Parity Gate (`tests/test_parity.py`):** Extracts the live `<script>` directly from `index.html`, runs `node --check`, and verifies `< 1e-9` numerical agreement against `hasan_codon_studio.py` across 12 biological and edge-case inputs covering all 22+ metrics.
- **Reproducible Open Benchmark Suite (`benchmarks/benchmark_suite.py`):** Added 3-tier reproducible validation (Tier 1 mathematical invariants, Tier 2 multi-kingdom cross-host adaptation & *HBB*/*INS* biological use cases, Tier 3 1 kb–10 kb pure-Python throughput) outputting `benchmarks/benchmark_results.json`.
- **120fps Scroll & Rendering Optimization (`index.html`):** Eliminated `<feTurbulence>` noise overlays, sticky topbar `backdrop-filter` recomposition, and main-thread `background-position`/`stroke-dashoffset` repaints; isolated GPU-only disc spin in `contain: strict` and added `content-visibility: auto` on below-the-fold sections.
- **Transparent Scope & Limitations Panel:** Added an in-app **Validation, Benchmarks & Honest Limitations** section documenting Kazusa genome-wide CAI references, self-referenced CPB, exact Fop denominator, canonical splice notation scope, ATG-only 6-frame ORFs, and Research-Use-Only boundaries.
- **Open Research Metadata:** Added OSI `LICENSE` (MIT), `CITATION.cff` (`v2.0.0`), `CHANGELOG.md`, custom SVG cosmic-glass README banner/divider, and cross-linking with **Hasan Primer Studio**.

## [1.0.0] — 2026-12-24

### Initial Unified Studio & Python CLI Release
- Unified **Hasan Signature Theme** (Cosmic Dark + Light toggle, `Rajdhani` / `Inter` / `JetBrains Mono`, spinning disc emblem).
- 22 validated sequence and codon metrics (GC/GC1–3/GC3s, Sharp & Li CAI, Wright ENC + neutral curve, RSCU + 64-codon interactive heatmap, Fop, CPB, CpG O/E, GC/AT skew, 6-frame ORFs, HGVS c. variants, SantaLucia NN / Salt / Wallace Tm).
- Interactive high-DPI canvas visualizations and CSV, multi-FASTA, and Lab Report exports alongside zero-dependency `hasan_codon_studio.py` CLI.
