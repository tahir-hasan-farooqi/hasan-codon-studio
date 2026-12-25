"""Reproducible Open Benchmark & Biological Use-Case Suite for Hasan Codon Studio v2.0.0.

Usage:
    python benchmarks/benchmark_suite.py            # Run benchmarks & save benchmark_results.json
    python benchmarks/benchmark_suite.py --verify   # Run benchmarks & assert all publication gates pass
"""

from __future__ import annotations

import argparse
import json
import pathlib
import random
import sys
import time
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import hasan_codon_studio as hcs  # noqa: E402

# Canonical multi-kingdom coding sequences (public NCBI RefSeq / model CDS benchmarks)
BENCHMARK_GENES: list[dict[str, str]] = [
    {
        "id": "H_sapiens_INS",
        "organism": "Homo sapiens",
        "expected_best_host": "human",
        "accession": "NM_000207.3",
        "seq": (
            "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGAC"
            "CCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTAC"
            "CTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGAC"
            "CTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTG"
            "GCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACCAGCATCTGC"
            "TCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
        ),
    },
    {
        "id": "H_sapiens_HBB",
        "organism": "Homo sapiens",
        "expected_best_host": "human",
        "accession": "NM_000518.5 (exons 1-2)",
        "seq": (
            "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC"
            "GTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAG"
            "AGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAG"
            "GTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGAC"
            "AACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGAT"
            "CCTGAGAACTTCAGG"
        ),
    },
    {
        "id": "H_sapiens_GAPDH",
        "organism": "Homo sapiens",
        "expected_best_host": "human",
        "accession": "NM_002046.7 (N-term)",
        "seq": (
            "ATGGGGAAGGTGAAGGTCGGAGTCAACGGATTTGGTCGTATTGGGCGCCTGGTCACCAGG"
            "GCTGCTTTTAACTCTGGTAAAGTGGATATTGTTGCCATCAATGACCCCTTCATTGACCTC"
            "AACTACATGGTTTACATGTTCCAATATGATTCCACCCATGGCAAATTCCATGGCACCGTC"
            "AAGGCTGAGAACGGGAAGCTTGTCATCAATGGAAATCCCATCACCATCTTCCAGGAGCGA"
        ),
    },
    {
        "id": "E_coli_lacZ",
        "organism": "Escherichia coli",
        "expected_best_host": "ecoli",
        "accession": "NC_000913.3 (alpha-frag)",
        "seq": (
            "ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCT"
            "GGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGC"
            "GAAGAGGCCCGCACCGATCGCCCTTCCCAACAGTTGCGCAGCCTGAATGGCGAATGGCGC"
            "TTTGCCTGGTTTCCGGCACCAGAAGCGGTGCCGGAAAGCTAA"
        ),
    },
    {
        "id": "S_cerevisiae_ACT1",
        "organism": "Saccharomyces cerevisiae",
        "expected_best_host": "yeast",
        "accession": "NM_001179927.1 (N-term)",
        "seq": (
            "ATGGATTCTGAGGTTGCTGCTTTGGTTATTGATAACGGTTCTGGTATGTGTAAAGCCGGT"
            "TTTGCCGGTGACGACGCTCCTCGTGCTGTCTTCCCATCTATCGTCGGTAGACCAAGAGAC"
            "CAAGGTATTATGGTCGGTATGGGTCAAAAAGACTCCTACGTTGGTGATGAAGCTCAATCC"
            "AAGAGAGGTATCTTGACTTTACGTTACCCAATTGAACACGGTATTGTCACCAACTGGGAC"
        ),
    },
    {
        "id": "A_thaliana_RBCS1A",
        "organism": "Arabidopsis thaliana",
        "expected_best_host": "arabidopsis",
        "accession": "NM_105379.4 (N-term)",
        "seq": (
            "ATGGCTTCCTCTATGCTCTCTTCCGCTACTATGGTTGCCTCTCCGGCTCAGGCCACTATG"
            "GTCGCTCCTTTCAACGGACTTAAGTCCTCCGCTGCCTTCCCAGCCACCCGCAAGGCTAAC"
            "AACGACATTACTTCCATCACAAGCAACGGCGGAAGAGTTAACTGCATGCAGGTGTGGCCA"
            "CCGATTGGAAAGAAGAAGTTTGAGACTCTCTCTTACCTTCCTGACCTTACCGATTCCGAA"
        ),
    },
]


def _optimize_for_host(protein: str, host: str) -> str:
    """Deterministic maximum-frequency Kazusa back-translation for heterologous expression benchmark."""
    table = hcs.HASAN_HOSTS[host]
    aa_to_best: dict[str, str] = {}
    for aa, members in hcs._HASAN_FAMILIES.items():
        if aa == "*":
            aa_to_best[aa] = "TAA"
        else:
            aa_to_best[aa] = max(members, key=lambda c: table.get(c, 0.0))
    return "".join(aa_to_best[aa] for aa in protein)


def run_tier1_invariants() -> dict[str, Any]:
    """Tier 1: Exact mathematical, biophysical, and HGVS invariant verification."""
    # 1. RSCU family conservation across all benchmark genes
    max_rscu_err = 0.0
    for g in BENCHMARK_GENES:
        codons = hcs.hasan_codons(g["seq"])
        rscu = hcs.hasan_rscu(codons)
        present = set(codons)
        for aa, members in hcs._HASAN_FAMILIES.items():
            if any(c in present for c in members):
                err = abs(sum(rscu[c] for c in members) - float(len(members)))
                max_rscu_err = max(max_rscu_err, err)

    # 2. Wright (1990) neutral ENC curve analytical identity: 2 + s + 29/(s^2 + (1-s)^2)
    enc_mid_err = abs(hcs.hasan_enc_expected(0.5) - 60.5)
    enc_identity_err = max(
        abs((hcs.hasan_enc_expected(1.0 - s) - hcs.hasan_enc_expected(s)) - (1.0 - 2.0 * s))
        for s in (0.05, 0.15, 0.25, 0.35, 0.45)
    )

    # 3. SantaLucia NN vs Wallace Rule MAE across 40 deterministic diverse oligos (18-26 bp)
    rng = random.Random(20261225)
    wallace_abs_diffs: list[float] = []
    salt_monotonic_ok = True
    for _ in range(40):
        length = rng.randint(18, 26)
        gc_prob = rng.uniform(0.30, 0.72)
        oligo = "".join(
            rng.choice("GC") if rng.random() < gc_prob else rng.choice("AT")
            for _ in range(length)
        )
        t50 = hcs.hasan_tm(oligo, na_mm=50.0, primer_nm=250.0)
        t500 = hcs.hasan_tm(oligo, na_mm=500.0, primer_nm=250.0)
        if not (t500["nn"] > t50["nn"]):
            salt_monotonic_ok = False
        wallace_abs_diffs.append(abs(t50["wallace"] - t50["nn"]))

    # 4. HGVS 10-class accuracy benchmark on canonical HBB + test CDS
    hbb_seq = BENCHMARK_GENES[1]["seq"]
    hgvs_cases = [
        (hbb_seq, "c.20A>T", "Missense"),
        (hbb_seq, "c.118C>T", "Nonsense (stop-gained)"),
        (hbb_seq, "c.92+1G>A", "Splice donor"),
        (hbb_seq, "c.93-2A>G", "Splice acceptor"),
        ("ATGGCTGCTTAG", "c.6T>C", "Synonymous"),
        ("ATGGCTGCTTAG", "c.1A>G", "Start-lost"),
        ("ATGGCTGCTTAG", "c.10T>C", "Stop-lost"),
        ("ATGGCTGCTTAG", "c.4del", "Frameshift del"),
        ("ATGGCTGCTTAG", "c.4_5insATG", "In-frame ins"),
        ("ATGGCTGCTTAG", "c.4_6delinsAAA", "In-frame delins"),
    ]
    hgvs_correct = sum(1 for s, v, exp in hgvs_cases if hcs.hasan_variant(s, v)["type"] == exp)

    return {
        "max_rscu_family_error": max_rscu_err,
        "enc_midpoint_error": enc_mid_err,
        "enc_identity_error": enc_identity_err,
        "oligo_count": len(wallace_abs_diffs),
        "salt_monotonic_100pct": salt_monotonic_ok,
        "wallace_vs_santalucia_mae_c": round(sum(wallace_abs_diffs) / len(wallace_abs_diffs), 2),
        "wallace_vs_santalucia_max_err_c": round(max(wallace_abs_diffs), 2),
        "hgvs_classes_passed": hgvs_correct,
        "hgvs_classes_total": len(hgvs_cases),
    }


def run_tier2_biological_use_cases() -> dict[str, Any]:
    """Tier 2: Multi-kingdom host adaptation + clinical HBB & heterologous INS use cases."""
    gene_rows: list[dict[str, Any]] = []
    for g in BENCHMARK_GENES:
        res = hcs.hasan_analyse(g["seq"], host=g["expected_best_host"])
        top_host = max(res["host_cai"].items(), key=lambda kv: kv[1])[0]
        gene_rows.append({
            "id": g["id"],
            "organism": g["organism"],
            "accession": g["accession"],
            "length_bp": res["length"],
            "gc_pct": round(res["gc"], 2),
            "gc3s_pct": round(res["gc3s"], 2),
            "enc": round(res["enc"], 2),
            "enc_expected": round(res["enc_expected"], 2),
            "cpg_oe": round(res["cpg_oe"], 3),
            "cai_human": round(res["host_cai"]["human"], 4),
            "cai_ecoli": round(res["host_cai"]["ecoli"], 4),
            "cai_yeast": round(res["host_cai"]["yeast"], 4),
            "cai_arabidopsis": round(res["host_cai"]["arabidopsis"], 4),
            "top_kazusa_host": top_host,
        })

    # Real Use Case 1: Heterologous expression audit — Native Human INS vs E. coli-optimized INS
    ins_native = BENCHMARK_GENES[0]["seq"]
    ins_prot = hcs.hasan_translate(ins_native)
    ins_ecoli_opt = _optimize_for_host(ins_prot, "ecoli")
    res_nat = hcs.hasan_analyse(ins_native, host="ecoli")
    res_opt = hcs.hasan_analyse(ins_ecoli_opt, host="ecoli")

    use_case_ins = {
        "protein_identity_preserved": res_nat["protein"] == res_opt["protein"],
        "length_bp": res_nat["length"],
        "protein_aa": len(res_nat["protein"]),
        "native_human_cai": round(res_nat["host_cai"]["human"], 4),
        "native_ecoli_cai": round(res_nat["cai"], 4),
        "optimized_ecoli_cai": round(res_opt["cai"], 4),
        "ecoli_cai_gain": round(res_opt["cai"] - res_nat["cai"], 4),
        "native_ecoli_fop_pct": round(res_nat["fop"], 2),
        "optimized_ecoli_fop_pct": round(res_opt["fop"], 2),
        "native_enc": round(res_nat["enc"], 2),
        "optimized_enc": round(res_opt["enc"], 2),
    }

    # Real Use Case 2: Clinical Human HBB Hemoglobinopathy Variant Panel
    hbb_seq = BENCHMARK_GENES[1]["seq"]
    use_case_hbb = {
        "sickle_cell_c20A_T": hcs.hasan_variant(hbb_seq, "c.20A>T"),
        "thalassemia_c118C_T": hcs.hasan_variant(hbb_seq, "c.118C>T"),
        "thalassemia_IVS_I_1": hcs.hasan_variant(hbb_seq, "c.92+1G>A"),
    }

    return {
        "genes": gene_rows,
        "use_case_heterologous_ins": use_case_ins,
        "use_case_clinical_hbb": use_case_hbb,
    }


def run_tier3_throughput() -> dict[str, Any]:
    """Tier 3: Pure-Python zero-dependency analysis throughput at 1 kb and 10 kb."""
    base_cds = BENCHMARK_GENES[0]["seq"]
    seq_1kb = (base_cds * 4)[:1002]
    seq_10kb = (base_cds * 31)[:10002]

    t0 = time.perf_counter()
    r1 = hcs.hasan_analyse(seq_1kb, host="human", variant="c.18C>T")
    ms_1kb = (time.perf_counter() - t0) * 1000.0

    t1 = time.perf_counter()
    r10 = hcs.hasan_analyse(seq_10kb, host="human", variant="c.18C>T")
    ms_10kb = (time.perf_counter() - t1) * 1000.0

    return {
        "seq_1kb_bp": r1["length"],
        "runtime_1kb_ms": round(ms_1kb, 2),
        "seq_10kb_bp": r10["length"],
        "runtime_10kb_ms": round(ms_10kb, 2),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Hasan Codon Studio Open Benchmark Suite")
    parser.add_argument("--verify", action="store_true", help="Assert all benchmark publication thresholds pass")
    args = parser.parse_args(argv)

    t1 = run_tier1_invariants()
    t2 = run_tier2_biological_use_cases()
    t3 = run_tier3_throughput()

    results = {
        "tool": "Hasan Codon Studio",
        "version": "2.0.0",
        "tier1_invariants": t1,
        "tier2_biological_cases": t2,
        "tier3_throughput": t3,
    }

    out_path = ROOT / "benchmarks" / "benchmark_results.json"
    if not args.verify:
        out_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Verification assertions
    assert t1["max_rscu_family_error"] < 1e-11, f"RSCU invariant error too high: {t1['max_rscu_family_error']}"
    assert t1["enc_midpoint_error"] < 1e-12, f"ENC midpoint error: {t1['enc_midpoint_error']}"
    assert t1["enc_identity_error"] < 1e-12, f"ENC identity error: {t1['enc_identity_error']}"
    assert t1["salt_monotonic_100pct"], "SantaLucia salt monotonicity failed"
    assert t1["hgvs_classes_passed"] == t1["hgvs_classes_total"], "HGVS benchmark failed"

    ins_uc = t2["use_case_heterologous_ins"]
    assert ins_uc["protein_identity_preserved"], "Optimized INS protein diverged"
    assert ins_uc["optimized_ecoli_cai"] == 1.0, f"Expected optimal E. coli CAI=1.0, got {ins_uc['optimized_ecoli_cai']}"
    assert ins_uc["ecoli_cai_gain"] > 0.25, f"Unexpectedly small E. coli CAI gain: {ins_uc['ecoli_cai_gain']}"

    hbb_uc = t2["use_case_clinical_hbb"]
    assert hbb_uc["sickle_cell_c20A_T"]["type"] == "Missense"
    assert hbb_uc["thalassemia_c118C_T"]["type"] == "Nonsense (stop-gained)"
    assert hbb_uc["thalassemia_IVS_I_1"]["type"] == "Splice donor"

    assert t3["runtime_10kb_ms"] < 2000.0, f"10 kb runtime exceeded budget: {t3['runtime_10kb_ms']} ms"

    print("==========================================================================")
    print("  HASAN CODON STUDIO v2.0.0 — REPRODUCIBLE OPEN BENCHMARK SUITE")
    print("==========================================================================")
    print(f"Tier 1 · RSCU family conservation max error : {t1['max_rscu_family_error']:.2e}")
    print(f"Tier 1 · Wright ENC analytical identity err : {t1['enc_identity_error']:.2e}")
    print(
        f"Tier 1 · Wallace vs SantaLucia NN (40 oligos): MAE {t1['wallace_vs_santalucia_mae_c']:.2f} C "
        f"(max {t1['wallace_vs_santalucia_max_err_c']:.2f} C) · Salt monotonic: 100%"
    )
    print(f"Tier 1 · HGVS 10-class benchmark            : {t1['hgvs_classes_passed']}/{t1['hgvs_classes_total']} (100%)")
    print("--------------------------------------------------------------------------")
    print("Tier 2 · Multi-Kingdom Canonical CDS Benchmark:")
    for g in t2["genes"]:
        print(
            f"  {g['id']:18s} | {g['length_bp']:3d} bp | GC {g['gc_pct']:5.1f}% | "
            f"ENC {g['enc']:5.2f} (exp {g['enc_expected']:5.2f}) | "
            f"CAI H:{g['cai_human']:.3f} E:{g['cai_ecoli']:.3f} Y:{g['cai_yeast']:.3f} A:{g['cai_arabidopsis']:.3f}"
        )
    print(
        f"Tier 2 · Use Case 1 (Human INS -> E. coli)  : E. coli CAI {ins_uc['native_ecoli_cai']:.4f} -> "
        f"{ins_uc['optimized_ecoli_cai']:.4f} (+{ins_uc['ecoli_cai_gain']:.4f}), "
        f"Fop {ins_uc['native_ecoli_fop_pct']:.1f}% -> {ins_uc['optimized_ecoli_fop_pct']:.1f}%, protein 100% identical"
    )
    print(
        f"Tier 2 · Use Case 2 (Human HBB variants)    : c.20A>T={hbb_uc['sickle_cell_c20A_T']['type']}, "
        f"c.118C>T={hbb_uc['thalassemia_c118C_T']['type']}, c.92+1G>A={hbb_uc['thalassemia_IVS_I_1']['type']}"
    )
    print("--------------------------------------------------------------------------")
    print(f"Tier 3 · Pure-Python throughput             : 1 kb = {t3['runtime_1kb_ms']:.2f} ms · 10 kb = {t3['runtime_10kb_ms']:.2f} ms")
    print("==========================================================================")
    print("ALL BENCHMARK VERIFICATION GATES PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
