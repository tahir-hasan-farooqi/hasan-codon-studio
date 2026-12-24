"""Hasan Codon Studio — Precision Codon & Sequence Analysis Core.

Author: Tahir Hasan (MSc Molecular & Medical Biotechnology, University of Verona)
Standards: NCBI Standard Genetic Code (Table 1), Kazusa codon-usage tables,
Sharp & Li (1987) CAI, Wright (1990) ENC & expected GC3s curve,
Relative Synonymous Codon Usage (RSCU), SantaLucia (1998) nearest-neighbour Tm.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import re
import sys
from collections import Counter
from typing import Any

HASAN_CODE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

HASAN_HOSTS: dict[str, dict[str, float]] = {
    "human": {
        "TTT": 17.6, "TTC": 20.3, "TTA": 7.2, "TTG": 12.9, "CTT": 13.2, "CTC": 19.6,
        "CTA": 7.2, "CTG": 39.6, "ATT": 16.0, "ATC": 20.8, "ATA": 7.5, "ATG": 22.0,
        "GTT": 11.0, "GTC": 14.5, "GTA": 7.1, "GTG": 28.1, "TCT": 15.2, "TCC": 17.7,
        "TCA": 12.2, "TCG": 4.4, "CCT": 17.5, "CCC": 19.8, "CCA": 16.9, "CCG": 6.9,
        "ACT": 13.1, "ACC": 18.9, "ACA": 15.1, "ACG": 6.1, "GCT": 18.4, "GCC": 27.7,
        "GCA": 15.8, "GCG": 7.4, "TAT": 12.2, "TAC": 15.3, "CAT": 10.9, "CAC": 15.1,
        "CAA": 12.3, "CAG": 34.2, "AAT": 17.0, "AAC": 19.1, "AAA": 24.4, "AAG": 31.9,
        "GAT": 21.8, "GAC": 25.1, "GAA": 29.0, "GAG": 39.6, "TGT": 10.6, "TGC": 12.6,
        "TGG": 13.2, "CGT": 4.5, "CGC": 10.4, "CGA": 6.2, "CGG": 11.4, "AGT": 12.1,
        "AGC": 19.5, "AGA": 12.2, "AGG": 12.0, "GGT": 10.8, "GGC": 22.2, "GGA": 16.5,
        "GGG": 16.5,
    },
    "ecoli": {
        "TTT": 22.3, "TTC": 16.5, "TTA": 13.9, "TTG": 13.6, "CTT": 11.0, "CTC": 11.0,
        "CTA": 3.9, "CTG": 52.8, "ATT": 30.5, "ATC": 24.5, "ATA": 4.4, "ATG": 27.7,
        "GTT": 18.3, "GTC": 15.3, "GTA": 10.9, "GTG": 26.3, "TCT": 8.5, "TCC": 8.6,
        "TCA": 7.1, "TCG": 8.9, "CCT": 7.0, "CCC": 5.5, "CCA": 8.4, "CCG": 23.3,
        "ACT": 9.0, "ACC": 23.4, "ACA": 7.0, "ACG": 14.4, "GCT": 15.3, "GCC": 25.5,
        "GCA": 20.1, "GCG": 33.7, "TAT": 16.2, "TAC": 12.2, "CAT": 12.9, "CAC": 9.7,
        "CAA": 15.3, "CAG": 29.5, "AAT": 17.6, "AAC": 21.9, "AAA": 33.6, "AAG": 10.3,
        "GAT": 32.1, "GAC": 19.1, "GAA": 39.6, "GAG": 17.8, "TGT": 5.2, "TGC": 6.4,
        "TGG": 15.2, "CGT": 20.9, "CGC": 22.0, "CGA": 3.6, "CGG": 5.4, "AGT": 8.8,
        "AGC": 16.0, "AGA": 2.1, "AGG": 1.4, "GGT": 24.4, "GGC": 29.6, "GGA": 7.9,
        "GGG": 11.3,
    },
    "yeast": {
        "TTT": 26.1, "TTC": 17.8, "TTA": 26.2, "TTG": 27.2, "CTT": 12.3, "CTC": 5.4,
        "CTA": 13.4, "CTG": 10.5, "ATT": 30.1, "ATC": 17.2, "ATA": 17.8, "ATG": 20.9,
        "GTT": 22.1, "GTC": 11.8, "GTA": 11.8, "GTG": 10.9, "TCT": 23.5, "TCC": 14.2,
        "TCA": 18.7, "TCG": 8.6, "CCT": 13.5, "CCC": 6.8, "CCA": 18.3, "CCG": 5.3,
        "ACT": 20.3, "ACC": 12.7, "ACA": 17.8, "ACG": 8.0, "GCT": 21.2, "GCC": 12.6,
        "GCA": 16.2, "GCG": 6.2, "TAT": 18.8, "TAC": 14.8, "CAT": 13.6, "CAC": 7.8,
        "CAA": 27.3, "CAG": 12.1, "AAT": 24.8, "AAC": 14.3, "AAA": 41.9, "AAG": 30.8,
        "GAT": 37.6, "GAC": 20.2, "GAA": 45.6, "GAG": 19.2, "TGT": 8.0, "TGC": 6.4,
        "TGG": 10.4, "CGT": 6.4, "CGC": 2.6, "CGA": 3.0, "CGG": 1.7, "AGT": 14.2,
        "AGC": 9.8, "AGA": 21.3, "AGG": 9.2, "GGT": 23.9, "GGC": 9.8, "GGA": 21.1,
        "GGG": 6.0,
    },
    "arabidopsis": {
        "TTT": 21.8, "TTC": 21.4, "TTA": 11.1, "TTG": 14.7, "CTT": 21.6, "CTC": 14.3,
        "CTA": 7.9, "CTG": 10.7, "ATT": 19.7, "ATC": 15.2, "ATA": 11.6, "ATG": 23.9,
        "GTT": 18.3, "GTC": 11.7, "GTA": 8.6, "GTG": 13.3, "TCT": 17.8, "TCC": 15.6,
        "TCA": 15.2, "TCG": 8.9, "CCT": 17.3, "CCC": 10.8, "CCA": 13.4, "CCG": 8.2,
        "ACT": 14.8, "ACC": 12.2, "ACA": 12.3, "ACG": 7.3, "GCT": 22.9, "GCC": 15.5,
        "GCA": 15.9, "GCG": 9.8, "TAT": 15.4, "TAC": 14.4, "CAT": 12.6, "CAC": 11.0,
        "CAA": 15.3, "CAG": 12.7, "AAT": 21.9, "AAC": 20.0, "AAA": 25.8, "AAG": 29.5,
        "GAT": 29.8, "GAC": 17.3, "GAA": 34.3, "GAG": 23.8, "TGT": 11.0, "TGC": 10.7,
        "TGG": 12.8, "CGT": 8.5, "CGC": 6.4, "CGA": 5.4, "CGG": 7.5, "AGT": 15.3,
        "AGC": 12.9, "AGA": 14.8, "AGG": 12.4, "GGT": 19.4, "GGC": 12.9, "GGA": 17.2,
        "GGG": 12.0,
    },
}

HASAN_NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7), "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0), "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4), "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}

_HASAN_FAMILIES: dict[str, list[str]] = {}
for _codon, _aa in HASAN_CODE.items():
    _HASAN_FAMILIES.setdefault(_aa, []).append(_codon)


def hasan_clean(seq: str) -> str:
    """Strip FASTA headers, convert RNA uracil to thymine, and retain A/C/G/T."""
    cleaned = re.sub(r"^>.*$", "", str(seq or "").upper(), flags=re.M)
    return re.sub(r"[^ACGT]", "", cleaned.replace("U", "T"))


def hasan_parse_file(filename: str, text: str) -> dict[str, Any]:
    """Parse FASTA, FASTQ, VCF, GFF3, or plain-text sequence files safely."""
    ext = pathlib.Path(filename).suffix.lstrip(".").lower()
    lines = text.replace("\r\n", "\n").split("\n")

    if ext in ("fastq", "fq") or (
        len(lines) >= 4 and lines[0].startswith("@") and lines[2].startswith("+")
    ):
        seqs: list[str] = []
        q_sum = 0
        q_count = 0
        for i in range(0, len(lines) - 3, 4):
            if lines[i].startswith("@"):
                read_seq = lines[i + 1].strip()
                qual = lines[i + 3].strip()
                if read_seq:
                    seqs.append(read_seq)
                for ch in qual:
                    q_sum += ord(ch) - 33
                    q_count += 1
        avg_q = round(q_sum / q_count, 1) if q_count else None
        return {
            "format": "fastq",
            "sequence": "".join(seqs),
            "reads": len(seqs),
            "avg_phred": avg_q,
        }

    if ext == "vcf" or text.startswith("##fileformat=VCF"):
        data_lines = [line for line in lines if line.strip() and not line.startswith("#")]
        extracted: str | None = None
        for line in data_lines:
            cols = line.split("\t")
            if len(cols) >= 5:
                pos = cols[1]
                ref = cols[3].upper()
                alt = cols[4].split(",")[0].upper()
                if len(ref) == 1 and len(alt) == 1 and re.fullmatch(r"[ACGT]", ref) and re.fullmatch(r"[ACGT]", alt):
                    extracted = f"c.{pos}{ref}>{alt}"
                    break
                if len(ref) > len(alt):
                    extracted = f"c.{pos}del"
                    break
                if len(alt) > len(ref):
                    extracted = f"c.{pos}_{int(pos) + 1}ins{alt[len(ref):]}"
                    break
        return {"format": "vcf", "records": len(data_lines), "variant": extracted}

    if ext in ("gff", "gff3") or text.startswith("##gff-version"):
        fasta_idx = text.find("##FASTA")
        if fasta_idx != -1:
            return {"format": "gff3", "sequence": hasan_clean(text[fasta_idx + 7 :])}
        cds_count = sum(1 for line in lines if not line.startswith("#") and "\tCDS\t" in line)
        return {"format": "gff3", "cds_annotations": cds_count, "sequence": ""}

    return {"format": ext or "text", "sequence": hasan_clean(text)}


def hasan_codons(seq: str) -> list[str]:
    return [seq[i : i + 3] for i in range(0, len(seq) - 2, 3)]


def hasan_gc(seq: str) -> float:
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def hasan_translate(seq: str) -> str:
    return "".join(HASAN_CODE.get(c, "X") for c in hasan_codons(seq))


def hasan_revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def hasan_rscu(codons: list[str]) -> dict[str, float]:
    counts = Counter(codons)
    out: dict[str, float] = {}
    for members in _HASAN_FAMILIES.values():
        total = sum(counts[c] for c in members)
        for c in members:
            out[c] = counts[c] * len(members) / total if total else 0.0
    return out


def hasan_cai(codons: list[str], host: str = "human") -> float:
    table = HASAN_HOSTS.get(host, HASAN_HOSTS["human"])
    weights: dict[str, float] = {}
    for aa, members in _HASAN_FAMILIES.items():
        if aa == "*":
            continue
        top = max(table.get(c, 0.1) for c in members)
        for c in members:
            weights[c] = table.get(c, 0.1) / top
    vals = [weights[c] for c in codons if HASAN_CODE.get(c) not in ("*", "M", "W") and c in weights]
    if not vals:
        return 0.0
    return math.exp(sum(math.log(max(v, 1e-9)) for v in vals) / len(vals))


def hasan_gc3s(codons: list[str]) -> float:
    """GC fraction (0-1) at synonymous third codon positions (excluding Met, Trp, Stop)."""
    syn = [c for c in codons if HASAN_CODE.get(c) not in ("*", "M", "W")]
    if not syn:
        return 0.0
    return sum(1 for c in syn if c[2] in "GC") / len(syn)


def hasan_enc_expected(gc3s: float) -> float:
    """Wright (1990) neutral expected ENC curve from synonymous GC3 fraction s."""
    s = max(0.0, min(1.0, gc3s))
    val = 2.0 + s + 29.0 / (s * s + (1.0 - s) ** 2)
    return min(61.0, max(20.0, val))


def hasan_enc(codons: list[str]) -> float:
    """Wright (1990) Effective Number of Codons excluding stop codons."""
    counts = Counter(c for c in codons if HASAN_CODE.get(c) != "*")
    by_k: dict[int, list[float]] = {}
    for aa, members in _HASAN_FAMILIES.items():
        if aa == "*":
            continue
        n = sum(counts[c] for c in members)
        if n > 1:
            f = (n * sum((counts[c] / n) ** 2 for c in members) - 1.0) / (n - 1.0)
            if f > 0:
                by_k.setdefault(len(members), []).append(f)

    def mean(k: int, fallback: float) -> float:
        return sum(by_k[k]) / len(by_k[k]) if by_k.get(k) else fallback

    f2 = mean(2, 0.5)
    f4 = mean(4, 0.25)
    f6 = mean(6, 1.0 / 6.0)
    f3 = mean(3, (f2 + f4) / 2.0)
    enc = 2.0 + 9.0 / f2 + 1.0 / f3 + 5.0 / f4 + 3.0 / f6
    return min(61.0, max(20.0, enc))


def hasan_tm(seq: str, na_mm: float = 50.0, primer_nm: float = 250.0) -> dict[str, Any]:
    """Wallace, salt-adjusted, and SantaLucia (1998) nearest-neighbour melting temperature."""
    seq = hasan_clean(seq)
    if not seq:
        return {"wallace": 0, "salt": 0.0, "nn": 0.0, "dH": 0.2, "dS": -5.7, "annealing": -5.0, "gc_clamp": False}
    na_m = max(1e-6, na_mm / 1000.0)
    oligo_m = max(1e-12, primer_nm / 1e9)
    gc = seq.count("G") + seq.count("C")
    wallace = 2 * (len(seq) - gc) + 4 * gc
    salt = 64.9 + 41.0 * (gc - 16.4) / len(seq)
    dh, ds = 0.2, -5.7
    for i in range(len(seq) - 1):
        pair = HASAN_NN.get(seq[i : i + 2])
        if pair:
            dh += pair[0]
            ds += pair[1]
    for end in (seq[0], seq[-1]):
        if end in "AT":
            dh += 2.2
            ds += 6.9
    ds += 0.368 * (len(seq) - 1) * math.log(na_m)
    nn = dh * 1000.0 / (ds + 1.987 * math.log(oligo_m / 4.0)) - 273.15 if len(seq) > 1 else 0.0
    return {
        "wallace": wallace,
        "salt": salt,
        "nn": nn,
        "dH": dh,
        "dS": ds,
        "annealing": nn - 5.0,
        "gc_clamp": seq[-1] in "GC",
    }


def hasan_orfs(seq: str, min_aa: int = 1) -> list[dict[str, Any]]:
    """Find complete ATG->stop ORFs across all 6 frames with 1-based forward genomic coordinates."""
    found: list[dict[str, Any]] = []
    n = len(seq)
    for strand, s in (("+", seq), ("-", hasan_revcomp(seq))):
        for frame in range(3):
            codons = [s[i : i + 3] for i in range(frame, len(s) - 2, 3)]
            start: int | None = None
            for idx, c in enumerate(codons):
                if c == "ATG" and start is None:
                    start = idx
                elif HASAN_CODE.get(c) == "*" and start is not None:
                    if idx - start >= min_aa:
                        a = frame + start * 3
                        b = frame + idx * 3 + 3
                        if strand == "-":
                            a, b = n - b, n - a
                        found.append({
                            "strand": strand,
                            "frame": f"{strand}{frame + 1}",
                            "start": a + 1,
                            "end": b,
                            "length_bp": b - a,
                            "protein": hasan_translate(s[frame + start * 3 : frame + idx * 3]),
                        })
                    start = None
    return sorted(found, key=lambda o: (-o["length_bp"], o["start"]))


def hasan_variant(seq: str, variant: str) -> dict[str, str]:
    """Predict coding consequence from HGVS c. notation (SNV, del, ins, dup, delins, splice)."""
    v = str(variant or "").strip()
    if not v:
        return {"type": "—", "detail": "Enter a variant above"}
    m = re.fullmatch(r"splice\s+(donor|acceptor)", v, re.I)
    if m:
        return {"type": f"Splice {m.group(1).lower()}", "detail": "Splicing signal affected — check exon boundary"}
    m = re.fullmatch(r"c\.(\d+)([+-]\d+)([ACGT])>([ACGT])", v, re.I)
    if m:
        kind = "donor" if m.group(2).startswith("+") else "acceptor"
        return {
            "type": f"Splice {kind}",
            "detail": f"Intronic variant at c.{m.group(1)}{m.group(2)} — {kind} splicing signal affected",
        }
    m = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", v, re.I)
    if m:
        pos, ref, alt = int(m.group(1)), m.group(2).upper(), m.group(3).upper()
        ci = (pos - 1) // 3
        old = seq[ci * 3 : ci * 3 + 3]
        if pos < 1 or len(old) < 3:
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        if seq[pos - 1] != ref:
            return {"type": "Reference mismatch", "detail": f"Sequence has {seq[pos - 1]} at c.{pos}, not {ref}"}
        if ref == alt:
            return {"type": "No change", "detail": f"Reference and alternate base are both {ref} at c.{pos}"}
        new = old[: (pos - 1) % 3] + alt + old[(pos - 1) % 3 + 1 :]
        oa, na = HASAN_CODE[old], HASAN_CODE[new]
        if oa == na:
            consequence = "Synonymous"
        elif na == "*":
            consequence = "Nonsense (stop-gained)"
        elif oa == "*":
            consequence = "Stop-lost"
        elif ci == 0 and oa == "M":
            consequence = "Start-lost"
        else:
            consequence = "Missense"
        return {"type": consequence, "detail": f"Codon {ci + 1}: {old} ({oa}) → {new} ({na})"}
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?delins([ACGT]+)", v, re.I)
    if m:
        start = int(m.group(1))
        end = int(m.group(2)) if m.group(2) else start
        if start < 1 or end < start or end > len(seq):
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        net = len(m.group(3)) - (end - start + 1)
        kind = "Frameshift delins" if net % 3 else "In-frame delins"
        return {
            "type": kind,
            "detail": f"{end - start + 1} base(s) replaced by {len(m.group(3))} at c.{start} — reading frame {'shifts' if net % 3 else 'kept'}",
        }
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?dup([ACGT]*)", v, re.I)
    if m:
        start = int(m.group(1))
        end = int(m.group(2)) if m.group(2) else start
        span = end - start + 1
        if start < 1 or end < start or end > len(seq):
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        if m.group(3) and m.group(3).upper() != seq[start - 1 : end]:
            return {
                "type": "Reference mismatch",
                "detail": f"Sequence has {seq[start - 1 : end]} at c.{start}{'_' + str(end) if m.group(2) else ''}, not {m.group(3).upper()}",
            }
        kind = "Frameshift dup" if span % 3 else "In-frame dup"
        return {
            "type": kind,
            "detail": f"{span} base(s) duplicated at c.{start} — reading frame {'shifts' if span % 3 else 'kept'}",
        }
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?(del|ins)([ACGT]*)", v, re.I)
    if m:
        start = int(m.group(1))
        end = int(m.group(2)) if m.group(2) else start
        kind_raw, bases = m.group(3).lower(), m.group(4).upper()
        if kind_raw == "ins":
            if not m.group(2) or end != start + 1 or not bases:
                return {"type": "Unrecognised", "detail": "Insertion needs two flanking positions, e.g. c.7_8insA"}
            if start < 1 or end > len(seq):
                return {"type": "Out of range", "detail": "Position beyond coding sequence"}
            label = "Frameshift ins" if len(bases) % 3 else "In-frame ins"
            return {
                "type": label,
                "detail": f"{len(bases)} base(s) inserted at c.{start}_{end} — reading frame {'shifts' if len(bases) % 3 else 'kept'}",
            }
        span = end - start + 1
        if start < 1 or end < start or end > len(seq):
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        if bases and bases != seq[start - 1 : end]:
            return {
                "type": "Reference mismatch",
                "detail": f"Sequence has {seq[start - 1 : end]} at c.{start}{'_' + str(end) if m.group(2) else ''}, not {bases}",
            }
        label = "Frameshift del" if span % 3 else "In-frame del"
        return {
            "type": label,
            "detail": f"{span} base(s) deleted at c.{start} — reading frame {'shifts' if span % 3 else 'kept'}",
        }
    return {
        "type": "Unrecognised",
        "detail": "Use c.4A>G, c.7del, c.7_8insA, c.7dup, c.7_9delinsATG, c.100+1G>A or splice donor",
    }


def hasan_cpb(codons: list[str]) -> float:
    """Mean log(observed/expected) internal adjacent codon pair bias."""
    if len(codons) < 2:
        return 0.0
    counts = Counter(codons)
    pairs = Counter(zip(codons, codons[1:]))
    total, seen = 0.0, 0
    for (a, b), count in pairs.items():
        exp = (counts[a] / len(codons)) * (counts[b] / len(codons))
        if exp > 0:
            total += count * math.log((count / (len(codons) - 1)) / exp)
            seen += count
    return total / seen if seen else 0.0


def hasan_analyse(
    seq: str,
    host: str = "human",
    variant: str = "",
    na_mm: float = 50.0,
    primer_nm: float = 250.0,
) -> dict[str, Any]:
    """Run the complete 22-metric Hasan Codon Studio analysis pipeline."""
    seq = hasan_clean(seq)
    codons = hasan_codons(seq)
    counts = Counter(codons)
    pct = [100.0 * counts[c] / len(codons) if codons else 0.0 for c in HASAN_CODE]
    mean = sum(pct) / len(pct)
    sd = math.sqrt(sum((x - mean) ** 2 for x in pct) / len(pct))

    table = HASAN_HOSTS.get(host, HASAN_HOSTS["human"])
    optimal = {
        max(members, key=lambda c: table.get(c, 0.0))
        for aa, members in _HASAN_FAMILIES.items()
        if aa != "*"
    }

    cpg_obs = seq.count("CG")
    cpg_exp = seq.count("C") * seq.count("G") / len(seq) if seq else 0.0
    gc3s = hasan_gc3s(codons)
    enc = hasan_enc(codons)

    win = max(5, min(50, len(seq) // 10 or 5))
    step = max(1, win // 2)
    windows = [hasan_gc(seq[i : i + win]) for i in range(0, len(seq) - win + 1, step)]

    result: dict[str, Any] = {
        "length": len(seq),
        "codons": len(codons),
        "gc": hasan_gc(seq),
        "gc1": 100.0 * sum(c[0] in "GC" for c in codons) / len(codons) if codons else 0.0,
        "gc2": 100.0 * sum(c[1] in "GC" for c in codons) / len(codons) if codons else 0.0,
        "gc3": 100.0 * sum(c[2] in "GC" for c in codons) / len(codons) if codons else 0.0,
        "gc3s": gc3s * 100.0,
        "codon_mean_pct": mean,
        "codon_sd_pct": sd,
        "cai": hasan_cai(codons, host),
        "enc": enc,
        "enc_expected": hasan_enc_expected(gc3s),
        "fop": 100.0 * sum(c in optimal for c in codons) / len(codons) if codons else 0.0,
        "rscu": hasan_rscu(codons),
        "protein": hasan_translate(seq),
        "revcomp": hasan_revcomp(seq),
        "tm": hasan_tm(seq, na_mm=na_mm, primer_nm=primer_nm),
        "cpg_count": cpg_obs,
        "cpg_oe": cpg_obs / cpg_exp if cpg_exp else 0.0,
        "gc_skew": (seq.count("G") - seq.count("C")) / max(1, seq.count("G") + seq.count("C")),
        "at_skew": (seq.count("A") - seq.count("T")) / max(1, seq.count("A") + seq.count("T")),
        "cpb": hasan_cpb(codons),
        "host_cai": {h: hasan_cai(codons, h) for h in HASAN_HOSTS},
        "orfs": hasan_orfs(seq),
        "windows": windows,
        "win_size": win,
        "win_step": step,
        "variant": hasan_variant(seq, variant) if variant else {"type": "—", "detail": "Enter a variant above"},
    }
    return result


def hasan_export_csv(result: dict[str, Any], host: str, output_path: pathlib.Path) -> None:
    rows: list[tuple[str, Any]] = [
        ("Hasan Codon Studio report by Tahir Hasan", ""),
        ("metric", "value"),
        ("length", result["length"]),
        ("GC%", f"{result['gc']:.2f}"),
        ("GC1%", f"{result['gc1']:.2f}"),
        ("GC2%", f"{result['gc2']:.2f}"),
        ("GC3%", f"{result['gc3']:.2f}"),
        ("GC3s%", f"{result['gc3s']:.2f}"),
        (f"CAI_{host}", f"{result['cai']:.4f}"),
        ("ENC", f"{result['enc']:.2f}"),
        ("ENC_expected_Wright", f"{result['enc_expected']:.2f}"),
        ("Fop%", f"{result['fop']:.2f}"),
        ("codon_pair_bias", f"{result['cpb']:.4f}"),
        ("Tm_wallace_C", result["tm"]["wallace"]),
        ("Tm_salt_C", f"{result['tm']['salt']:.2f}"),
        ("Tm_NN_C", f"{result['tm']['nn']:.2f}"),
        ("CpG_count", result["cpg_count"]),
        ("CpG_OE", f"{result['cpg_oe']:.3f}"),
        ("GC_skew", f"{result['gc_skew']:.3f}"),
        ("AT_skew", f"{result['at_skew']:.3f}"),
        ("protein", result["protein"]),
        ("reverse_complement", result["revcomp"]),
        ("variant", f"{result['variant']['type']} — {result['variant']['detail']}"),
    ]
    with output_path.open("w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="hasan_codon_studio",
        description="Hasan Codon Studio — Precision codon usage, adaptation, ORF, variant & Tm CLI by Tahir Hasan.",
    )
    parser.add_argument("input", nargs="?", help="DNA/RNA sequence or path to FASTA/FASTQ/GFF3/VCF/TXT file")
    parser.add_argument("--host", choices=tuple(HASAN_HOSTS.keys()), default="human", help="Kazusa reference host")
    parser.add_argument("--variant", default="", help="HGVS c. variant (e.g. c.6T>C, c.7del, c.7_8insA, c.100+1G>A)")
    parser.add_argument("--na", type=float, default=50.0, help="Na+ concentration in mM (default: 50)")
    parser.add_argument("--primer", type=float, default=250.0, help="Oligo concentration in nM (default: 250)")
    parser.add_argument("--json", action="store_true", help="Output complete result as formatted JSON")
    parser.add_argument("--csv", type=pathlib.Path, help="Write CSV report to the given path")
    args = parser.parse_args(argv)

    raw_seq = "ATGGCTAGCTAGCTAGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCTAA"
    variant = args.variant or ("c.6T>C" if not args.input else "")

    if args.input:
        candidate = pathlib.Path(args.input)
        if candidate.is_file():
            parsed = hasan_parse_file(candidate.name, candidate.read_text(encoding="utf-8", errors="replace"))
            if parsed.get("sequence"):
                raw_seq = parsed["sequence"]
            if parsed.get("variant") and not args.variant:
                variant = parsed["variant"]
        else:
            raw_seq = args.input

    res = hasan_analyse(raw_seq, host=args.host, variant=variant, na_mm=args.na, primer_nm=args.primer)

    if args.csv:
        hasan_export_csv(res, args.host, args.csv)

    if args.json:
        sys.stdout.write(json.dumps(res, indent=2, ensure_ascii=False) + "\n")
    else:
        summary = [
            f"Hasan Codon Studio ({args.host}) — {res['length']} bp ({res['codons']} codons)",
            f"GC: {res['gc']:.2f}% (GC1 {res['gc1']:.1f}% · GC2 {res['gc2']:.1f}% · GC3 {res['gc3']:.1f}%)",
            f"CAI: {res['cai']:.4f} · ENC: {res['enc']:.2f} (Wright expected: {res['enc_expected']:.2f}) · Fop: {res['fop']:.1f}%",
            f"Tm (SantaLucia NN): {res['tm']['nn']:.2f} °C · Salt: {res['tm']['salt']:.2f} °C · Wallace: {res['tm']['wallace']} °C",
            f"CpG O/E: {res['cpg_oe']:.3f} · GC Skew: {res['gc_skew']:.3f} · ORFs: {len(res['orfs'])}",
            f"Variant: {res['variant']['type']} — {res['variant']['detail']}",
            f"Protein ({len(res['protein'])} aa): {res['protein'][:90]}{'...' if len(res['protein']) > 90 else ''}",
        ]
        sys.stdout.write("\n".join(summary) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
