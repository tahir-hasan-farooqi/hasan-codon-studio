"""Comprehensive unit, invariant, clinical HGVS & CLI tests for Hasan Codon Studio."""

from __future__ import annotations

import json
import math
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import hasan_codon_studio as hcs  # noqa: E402

# Canonical Homo sapiens HBB coding exons 1-2 (NM_000518.5, c.1..315, 105 codons)
HBB_CDS = (
    "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC"
    "GTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAG"
    "AGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAG"
    "GTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGAC"
    "AACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGAT"
    "CCTGAGAACTTCAGG"
)

# Canonical Homo sapiens INS full preproinsulin CDS (NM_000207.3, 333 bp)
INS_CDS = (
    "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGAC"
    "CCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTAC"
    "CTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGAC"
    "CTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTG"
    "GCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACCAGCATCTGC"
    "TCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
)


class TestSequenceUtilities(unittest.TestCase):
    def test_clean_strips_fasta_and_converts_rna(self) -> None:
        raw = ">Sample_RNA\nAUG gcu uaa\n>Header2\nNNN---123ccc"
        self.assertEqual(hcs.hasan_clean(raw), "ATGGCTTAACCC")

    def test_revcomp_is_involution(self) -> None:
        self.assertEqual(hcs.hasan_revcomp(hcs.hasan_revcomp(INS_CDS)), INS_CDS)
        self.assertEqual(hcs.hasan_revcomp("ATGCGTA"), "TACGCAT")

    def test_translate_human_ins_starts_met_ends_stop(self) -> None:
        prot = hcs.hasan_translate(INS_CDS)
        self.assertEqual(len(prot), 111)
        self.assertTrue(prot.startswith("MALWMRLLPLLALLALWGPDPAAA"))
        self.assertTrue(prot.endswith("ENYCN*"))

    def test_empty_sequence_handled_cleanly(self) -> None:
        res = hcs.hasan_analyse("")
        self.assertEqual(res["length"], 0)
        self.assertEqual(res["codons"], 0)
        self.assertEqual(res["gc"], 0.0)
        self.assertEqual(res["cai"], 0.0)
        self.assertEqual(res["orfs"], [])


class TestCodonBiasMath(unittest.TestCase):
    def test_rscu_family_sum_equals_degeneracy(self) -> None:
        codons = hcs.hasan_codons(INS_CDS)
        rscu = hcs.hasan_rscu(codons)
        counts = set(codons)
        for aa, members in hcs._HASAN_FAMILIES.items():
            if any(c in counts for c in members):
                self.assertAlmostEqual(sum(rscu[c] for c in members), float(len(members)), places=11)
            else:
                self.assertAlmostEqual(sum(rscu[c] for c in members), 0.0, places=11)

    def test_cai_equals_one_for_host_optimal_sequence(self) -> None:
        for host, table in hcs.HASAN_HOSTS.items():
            best_codons = [
                max(members, key=lambda c: table.get(c, 0.0))
                for aa, members in hcs._HASAN_FAMILIES.items()
                if aa not in ("*", "M", "W")
            ]
            self.assertAlmostEqual(hcs.hasan_cai(best_codons, host=host), 1.0, places=12)

    def test_cai_human_ins_exceeds_yeast_adaptation(self) -> None:
        res = hcs.hasan_analyse(INS_CDS, host="human")
        self.assertGreater(res["host_cai"]["human"], res["host_cai"]["yeast"])
        self.assertGreater(res["host_cai"]["human"], 0.80)

    def test_wright_enc_neutral_curve_properties(self) -> None:
        # Wright (1990): ENC_exp(s) = 2 + s + 29 / (s^2 + (1-s)^2)
        # At s=0.5: 2 + 0.5 + 29/0.5 = 60.5; and ENC_exp(1-s) - ENC_exp(s) = 1 - 2s
        self.assertAlmostEqual(hcs.hasan_enc_expected(0.5), 60.5, places=12)
        self.assertAlmostEqual(hcs.hasan_enc_expected(0.0), 31.0, places=12)
        self.assertAlmostEqual(hcs.hasan_enc_expected(1.0), 32.0, places=12)
        for s in (0.1, 0.25, 0.35, 0.75, 0.9):
            self.assertAlmostEqual(
                hcs.hasan_enc_expected(1.0 - s) - hcs.hasan_enc_expected(s),
                1.0 - 2.0 * s,
                places=12,
            )

    def test_enc_extreme_single_codon_bias_hits_twenty(self) -> None:
        # 2 repeats of one codon per multi-codon amino acid -> homozygosity F=1 -> ENC=20
        extreme = []
        for aa, members in hcs._HASAN_FAMILIES.items():
            if aa not in ("*", "M", "W"):
                extreme.extend([members[0]] * 4)
        self.assertAlmostEqual(hcs.hasan_enc(extreme), 20.0, places=9)

    def test_enc_ignores_stop_codons(self) -> None:
        codons_no_stop = hcs.hasan_codons(INS_CDS[:-3])
        codons_with_stop = hcs.hasan_codons(INS_CDS)
        self.assertAlmostEqual(hcs.hasan_enc(codons_no_stop), hcs.hasan_enc(codons_with_stop), places=12)

    def test_cpb_short_sequence_is_zero(self) -> None:
        self.assertEqual(hcs.hasan_cpb([]), 0.0)
        self.assertEqual(hcs.hasan_cpb(["ATG"]), 0.0)

    def test_gc_and_at_skew_antisymmetry_on_revcomp(self) -> None:
        r_fwd = hcs.hasan_analyse(HBB_CDS)
        r_rev = hcs.hasan_analyse(hcs.hasan_revcomp(HBB_CDS))
        self.assertAlmostEqual(r_fwd["gc"], r_rev["gc"], places=12)
        self.assertAlmostEqual(r_fwd["gc_skew"], -r_rev["gc_skew"], places=12)
        self.assertAlmostEqual(r_fwd["at_skew"], -r_rev["at_skew"], places=12)


class TestThermodynamics(unittest.TestCase):
    def test_santalucia_nn_monotonic_salt_and_oligo(self) -> None:
        oligo = "GAGTCAACGGATTTGGTCGT"
        t_low_salt = hcs.hasan_tm(oligo, na_mm=50.0, primer_nm=250.0)["nn"]
        t_high_salt = hcs.hasan_tm(oligo, na_mm=500.0, primer_nm=250.0)["nn"]
        t_low_oligo = hcs.hasan_tm(oligo, na_mm=50.0, primer_nm=50.0)["nn"]
        t_high_oligo = hcs.hasan_tm(oligo, na_mm=50.0, primer_nm=1000.0)["nn"]
        self.assertGreater(t_high_salt, t_low_salt)
        self.assertGreater(t_high_oligo, t_low_oligo)
        self.assertTrue(50.0 < t_low_salt < 65.0)

    def test_gc_clamp_detection(self) -> None:
        self.assertTrue(hcs.hasan_tm("ATCGATCGATCGATCGATCG")["gc_clamp"])
        self.assertFalse(hcs.hasan_tm("ATCGATCGATCGATCGATCA")["gc_clamp"])

    def test_wallace_exact(self) -> None:
        # 10 A/T (20) + 10 G/C (40) = 60 C
        self.assertEqual(hcs.hasan_tm("ATGCATGCATGCATGCATGC")["wallace"], 60)


class TestORFsAndClinicalHGVS(unittest.TestCase):
    def test_six_frame_orfs_both_strands_map_genomic_coordinates(self) -> None:
        # Forward ORF (9 bp + stop = 12 bp) followed by reverse-strand ORF
        fwd_orf = "ATGGCTGCTTAA"
        rev_coding = "ATGAAATTTGGGTAG"
        seq = "CCC" + fwd_orf + "TTT" + hcs.hasan_revcomp(rev_coding) + "GGG"
        orfs = hcs.hasan_orfs(seq, min_aa=3)
        frames = {o["frame"]: o for o in orfs}
        self.assertIn("+1", frames)
        self.assertEqual(frames["+1"]["protein"], "MAA")
        self.assertEqual(seq[frames["+1"]["start"] - 1 : frames["+1"]["end"]], fwd_orf)
        minus_orfs = [o for o in orfs if o["strand"] == "-"]
        self.assertTrue(any(o["protein"] == "MKFG" for o in minus_orfs))
        for mo in minus_orfs:
            if mo["protein"] == "MKFG":
                genomic_slice = seq[mo["start"] - 1 : mo["end"]]
                self.assertEqual(hcs.hasan_revcomp(genomic_slice), rev_coding)

    def test_hbb_clinical_variants_sickle_and_thalassemia(self) -> None:
        # HbS sickle-cell missense: c.20A>T (GAG Glu -> GTG Val, codon 7)
        hbs = hcs.hasan_variant(HBB_CDS, "c.20A>T")
        self.assertEqual(hbs["type"], "Missense")
        self.assertIn("Codon 7: GAG (E) → GTG (V)", hbs["detail"])

        # Mediterranean beta-thalassemia nonsense: c.118C>T (CAG Gln -> TAG *, codon 40)
        q40x = hcs.hasan_variant(HBB_CDS, "c.118C>T")
        self.assertEqual(q40x["type"], "Nonsense (stop-gained)")
        self.assertIn("Codon 40: CAG (Q) → TAG (*)", q40x["detail"])

        # Canonical IVS-I-1 splice donor: c.92+1G>A
        splice_d = hcs.hasan_variant(HBB_CDS, "c.92+1G>A")
        self.assertEqual(splice_d["type"], "Splice donor")

        # Canonical acceptor splice
        splice_a = hcs.hasan_variant(HBB_CDS, "c.93-2A>G")
        self.assertEqual(splice_a["type"], "Splice acceptor")

    def test_hgvs_all_classes_and_errors(self) -> None:
        seq = "ATGGCTGCTTAG"
        self.assertEqual(hcs.hasan_variant(seq, "c.1A>G")["type"], "Start-lost")
        self.assertEqual(hcs.hasan_variant(seq, "c.6T>C")["type"], "Synonymous")
        self.assertEqual(hcs.hasan_variant(seq, "c.10T>C")["type"], "Stop-lost")
        self.assertEqual(hcs.hasan_variant(seq, "c.6A>G")["type"], "Reference mismatch")
        self.assertEqual(hcs.hasan_variant(seq, "c.6T>T")["type"], "No change")
        self.assertEqual(hcs.hasan_variant(seq, "c.99A>G")["type"], "Out of range")
        self.assertEqual(hcs.hasan_variant(seq, "c.4del")["type"], "Frameshift del")
        self.assertEqual(hcs.hasan_variant(seq, "c.4_6del")["type"], "In-frame del")
        self.assertEqual(hcs.hasan_variant(seq, "c.4_5insA")["type"], "Frameshift ins")
        self.assertEqual(hcs.hasan_variant(seq, "c.4_5insATG")["type"], "In-frame ins")
        self.assertEqual(hcs.hasan_variant(seq, "c.4dup")["type"], "Frameshift dup")
        self.assertEqual(hcs.hasan_variant(seq, "c.4_6dupGCT")["type"], "In-frame dup")
        self.assertEqual(hcs.hasan_variant(seq, "c.4_6delinsAAA")["type"], "In-frame delins")
        self.assertEqual(hcs.hasan_variant(seq, "c.4_5delinsAAA")["type"], "Frameshift delins")


class TestFileParsersAndCLI(unittest.TestCase):
    def test_parse_fastq_phred(self) -> None:
        fq = "@read1\nATGGCT\n+\nIIIIII\n@read2\nGCTTAA\n+\nIIIIII\n"
        parsed = hcs.hasan_parse_file("reads.fastq", fq)
        self.assertEqual(parsed["format"], "fastq")
        self.assertEqual(parsed["reads"], 2)
        self.assertEqual(parsed["sequence"], "ATGGCTGCTTAA")
        self.assertEqual(parsed["avg_phred"], 40.0)

    def test_parse_vcf_snv_and_indel(self) -> None:
        vcf_snv = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nchr11\t20\trs334\tA\tT\n"
        self.assertEqual(hcs.hasan_parse_file("hbs.vcf", vcf_snv)["variant"], "c.20A>T")
        vcf_del = "##fileformat=VCFv4.2\nchr11\t7\t.\tCTG\tC\n"
        self.assertEqual(hcs.hasan_parse_file("del.vcf", vcf_del)["variant"], "c.7del")

    def test_parse_gff3_with_embedded_fasta(self) -> None:
        gff = "##gff-version 3\nchr1\t.\tCDS\t1\t12\t.\t+\t0\tID=cds1\n##FASTA\n>chr1\nATGGCTGCTTAA\n"
        parsed = hcs.hasan_parse_file("gene.gff3", gff)
        self.assertEqual(parsed["format"], "gff3")
        self.assertEqual(parsed["sequence"], "ATGGCTGCTTAA")

    def test_cli_json_and_csv_output(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            csv_path = pathlib.Path(td) / "report.csv"
            fa_path = pathlib.Path(td) / "hbb.fasta"
            fa_path.write_text(f">HBB_human\n{HBB_CDS}\n", encoding="utf-8")
            rc = hcs.main([str(fa_path), "--host", "human", "--variant", "c.20A>T", "--csv", str(csv_path)])
            self.assertEqual(rc, 0)
            self.assertTrue(csv_path.is_file())
            csv_text = csv_path.read_text(encoding="utf-8")
            self.assertIn("Hasan Codon Studio report by Tahir Hasan", csv_text)
            self.assertIn("Missense", csv_text)


if __name__ == "__main__":
    unittest.main()
