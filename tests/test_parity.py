"""Verify < 1e-9 numerical parity between Python core and live index.html JavaScript engine."""

from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import hasan_codon_studio as hcs  # noqa: E402

HBB_CDS = (
    "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC"
    "GTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAG"
    "AGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAG"
    "GTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGAC"
    "AACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGAT"
    "CCTGAGAACTTCAGG"
)

INS_CDS = (
    "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGAC"
    "CCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTAC"
    "CTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGAC"
    "CTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTG"
    "GCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACCAGCATCTGC"
    "TCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
)

LACZ_CDS = (
    "ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCT"
    "GGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGC"
    "GAAGAGGCCCGCACCGATCGCCCTTCCCAACAGTTGCGCAGCCTGAATGGCGAATGGCGC"
    "TTTGCCTGGTTTCCGGCACCAGAAGCGGTGCCGGAAAGCTAA"
)


def extract_live_script(html_path: pathlib.Path) -> str:
    html = html_path.read_text(encoding="utf-8")
    scripts = re.findall(r"<script(?![^>]*ld\+json)[^>]*>(.*?)</script>", html, flags=re.S | re.I)
    if not scripts:
        raise RuntimeError(f"No executable <script> block found in {html_path}")
    return max(scripts, key=len)


def main() -> int:
    html_path = ROOT / "index.html"
    js_source = extract_live_script(html_path)

    cases = [
        ("ATGGCTAGCTAGCTAGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCTAA", "human", "c.6T>C"),
        (INS_CDS, "human", "c.18C>T"),
        (INS_CDS, "ecoli", "c.18C>T"),
        (HBB_CDS, "human", "c.20A>T"),
        (HBB_CDS, "human", "c.118C>T"),
        (HBB_CDS, "human", "c.92+1G>A"),
        (LACZ_CDS, "yeast", "c.9G>A"),
        ("ATGCGCTAGCTGATCGATCGC", "arabidopsis", "c.7_9delinsATG"),
        ("ATGCGCTAGCTGATCGATCGC", "human", "c.7dup"),
        ("ATGCGCTAGCTGATCGATCGC", "human", "c.1A>G"),
        ("ATGCGCTAGCTGATCGATCGC", "human", "c.7_8insA"),
        ("ATGCGCTAGCTGATCGATCGC", "human", "c.7del"),
        (">RNA_Test\nAUGGCUUGCUAA", "ecoli", "c.4G>A"),
        ("", "human", ""),
    ]

    with tempfile.TemporaryDirectory() as td:
        js_file = pathlib.Path(td) / "codon_live_engine.js"
        js_file.write_text(js_source, encoding="utf-8")

        # 1. Verify zero JavaScript syntax errors in live index.html script
        subprocess.run(["node", "--check", str(js_file)], check=True)

        # 2. Evaluate all parity cases in Node.js
        runner = (
            "const c = require(process.argv[1]);\n"
            "const cases = JSON.parse(process.argv[2]);\n"
            "const out = cases.map(([s, h, v]) => c.hasanCompute(s, h, v));\n"
            "const fq = c.hasanParseUploadedFile('test.fastq', '@r1\\nATGGCT\\n+\\nIIIIII\\n');\n"
            "const vcf = c.hasanParseUploadedFile('test.vcf', '##fileformat=VCFv4.2\\n1\\t20\\t.\\tA\\tT\\n');\n"
            "process.stdout.write(JSON.stringify({ out, fq, vcf }));\n"
        )
        raw = subprocess.check_output(
            ["node", "-e", runner, str(js_file), json.dumps(cases)],
            text=True,
            encoding="utf-8",
        )
        payload = json.loads(raw)

    max_err = 0.0
    for i, ((seq, host, var), js) in enumerate(zip(cases, payload["out"])):
        py = hcs.hasan_analyse(seq, host=host, variant=var)
        numeric_pairs = [
            ("length", py["length"], js["n"]),
            ("gc", py["gc"], js["gc"]),
            ("gc1", py["gc1"], js["gc1"]),
            ("gc2", py["gc2"], js["gc2"]),
            ("gc3", py["gc3"], js["gc3"]),
            ("gc3s", py["gc3s"], js["gc3s"]),
            ("mean", py["codon_mean_pct"], js["mean"]),
            ("sd", py["codon_sd_pct"], js["sd"]),
            ("cai", py["cai"], js["cai"]),
            ("enc", py["enc"], js["enc"]),
            ("enc_expected", py["enc_expected"], js["encExpected"]),
            ("fop", py["fop"], js["fop"]),
            ("cpb", py["cpb"], js["cpb"]),
            ("cpg_oe", py["cpg_oe"], js["cpgOE"]),
            ("gc_skew", py["gc_skew"], js["gcSkew"]),
            ("at_skew", py["at_skew"], js["atSkew"]),
            ("tm_nn", py["tm"]["nn"], js["tm"]["nn"]),
            ("tm_salt", py["tm"]["salt"], js["tm"]["salt"]),
            ("tm_wallace", py["tm"]["wallace"], js["tm"]["wallace"]),
            ("tm_dH", py["tm"]["dH"], js["tm"]["dH"]),
            ("tm_dS", py["tm"]["dS"], js["tm"]["dS"]),
        ]
        for name, pv, jv in numeric_pairs:
            err = abs(pv - jv)
            if err > max_err:
                max_err = err
            assert err < 1e-9, f"Case {i} {name}: py={pv} != js={jv} (err={err})"

        for codon, py_rscu in py["rscu"].items():
            err = abs(py_rscu - js["rscu"][codon])
            if err > max_err:
                max_err = err
            assert err < 1e-9, f"Case {i} RSCU[{codon}]: py={py_rscu} != js={js['rscu'][codon]}"

        assert py["protein"] == js["protein"], f"Case {i} protein mismatch"
        assert py["revcomp"] == js["rev"], f"Case {i} revcomp mismatch"
        assert py["variant"] == js["variant"], f"Case {i} variant mismatch: {py['variant']} vs {js['variant']}"
        assert len(py["orfs"]) == len(js["orfs"]), f"Case {i} ORF count mismatch"
        for po, jo in zip(py["orfs"], js["orfs"]):
            assert (
                po["frame"] == jo["frame"] and po["start"] == jo["start"] and po["end"] == jo["end"]
            ), f"Case {i} ORF coord mismatch"

    # Verify JS & Python file parser agreement (after sequence cleaning)
    py_fq = hcs.hasan_parse_file("test.fastq", "@r1\nATGGCT\n+\nIIIIII\n")
    assert hcs.hasan_clean(py_fq["sequence"]) == hcs.hasan_clean(payload["fq"]["sequence"]) == "ATGGCT"
    py_vcf = hcs.hasan_parse_file("test.vcf", "##fileformat=VCFv4.2\n1\t20\t.\tA\tT\n")
    assert py_vcf["variant"] == payload["vcf"]["variant"] == "c.20A>T"

    print(
        f"PARITY OK: 100% Python <-> Live index.html JS agreement across "
        f"{len(cases)} cases, 22+ metrics & 64 RSCU codons (max diff = {max_err:.3e} < 1e-9)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
