"""Hasan Codon Studio - Python core by Tahir Hasan.
Same calculations as the web studio: GC, codon usage, CAI, ENC, RSCU,
GC1/2/3, Fop, translation, ORF finder, melting temperature, variant effect.
"""
import math, re
from collections import Counter

HASAN_CODE = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
HASAN_HOSTS = {'human': {'TTT': 17.6, 'TTC': 20.3, 'TTA': 7.2, 'TTG': 12.9, 'CTT': 13.2, 'CTC': 19.6, 'CTA': 7.2, 'CTG': 39.6, 'ATT': 16.0, 'ATC': 20.8, 'ATA': 7.5, 'ATG': 22.0, 'GTT': 11.0, 'GTC': 14.5, 'GTA': 7.1, 'GTG': 28.1, 'TCT': 15.2, 'TCC': 17.7, 'TCA': 12.2, 'TCG': 4.4, 'CCT': 17.5, 'CCC': 19.8, 'CCA': 16.9, 'CCG': 6.9, 'ACT': 13.1, 'ACC': 18.9, 'ACA': 15.1, 'ACG': 6.1, 'GCT': 18.4, 'GCC': 27.7, 'GCA': 15.8, 'GCG': 7.4, 'TAT': 12.2, 'TAC': 15.3, 'CAT': 10.9, 'CAC': 15.1, 'CAA': 12.3, 'CAG': 34.2, 'AAT': 17.0, 'AAC': 19.1, 'AAA': 24.4, 'AAG': 31.9, 'GAT': 21.8, 'GAC': 25.1, 'GAA': 29.0, 'GAG': 39.6, 'TGT': 10.6, 'TGC': 12.6, 'TGG': 13.2, 'CGT': 4.5, 'CGC': 10.4, 'CGA': 6.2, 'CGG': 11.4, 'AGT': 12.1, 'AGC': 19.5, 'AGA': 12.2, 'AGG': 12.0, 'GGT': 10.8, 'GGC': 22.2, 'GGA': 16.5, 'GGG': 16.5}, 'ecoli': {'TTT': 22.3, 'TTC': 16.5, 'TTA': 13.9, 'TTG': 13.6, 'CTT': 11.0, 'CTC': 11.0, 'CTA': 3.9, 'CTG': 52.8, 'ATT': 30.5, 'ATC': 24.5, 'ATA': 4.4, 'ATG': 27.7, 'GTT': 18.3, 'GTC': 15.3, 'GTA': 10.9, 'GTG': 26.3, 'TCT': 8.5, 'TCC': 8.6, 'TCA': 7.1, 'TCG': 8.9, 'CCT': 7.0, 'CCC': 5.5, 'CCA': 8.4, 'CCG': 23.3, 'ACT': 9.0, 'ACC': 23.4, 'ACA': 7.0, 'ACG': 14.4, 'GCT': 15.3, 'GCC': 25.5, 'GCA': 20.1, 'GCG': 33.7, 'TAT': 16.2, 'TAC': 12.2, 'CAT': 12.9, 'CAC': 9.7, 'CAA': 15.3, 'CAG': 29.5, 'AAT': 17.6, 'AAC': 21.9, 'AAA': 33.6, 'AAG': 10.3, 'GAT': 32.1, 'GAC': 19.1, 'GAA': 39.6, 'GAG': 17.8, 'TGT': 5.2, 'TGC': 6.4, 'TGG': 15.2, 'CGT': 20.9, 'CGC': 22.0, 'CGA': 3.6, 'CGG': 5.4, 'AGT': 8.8, 'AGC': 16.0, 'AGA': 2.1, 'AGG': 1.4, 'GGT': 24.4, 'GGC': 29.6, 'GGA': 7.9, 'GGG': 11.3}, 'yeast': {'TTT': 26.1, 'TTC': 17.8, 'TTA': 26.2, 'TTG': 27.2, 'CTT': 12.3, 'CTC': 5.4, 'CTA': 13.4, 'CTG': 10.5, 'ATT': 30.1, 'ATC': 17.2, 'ATA': 17.8, 'ATG': 20.9, 'GTT': 22.1, 'GTC': 11.8, 'GTA': 11.8, 'GTG': 10.9, 'TCT': 23.5, 'TCC': 14.2, 'TCA': 18.7, 'TCG': 8.6, 'CCT': 13.5, 'CCC': 6.8, 'CCA': 18.3, 'CCG': 5.3, 'ACT': 20.3, 'ACC': 12.7, 'ACA': 17.8, 'ACG': 8.0, 'GCT': 21.2, 'GCC': 12.6, 'GCA': 16.2, 'GCG': 6.2, 'TAT': 18.8, 'TAC': 14.8, 'CAT': 13.6, 'CAC': 7.8, 'CAA': 27.3, 'CAG': 12.1, 'AAT': 24.8, 'AAC': 14.3, 'AAA': 41.9, 'AAG': 30.8, 'GAT': 37.6, 'GAC': 20.2, 'GAA': 45.6, 'GAG': 19.2, 'TGT': 8.0, 'TGC': 6.4, 'TGG': 10.4, 'CGT': 6.4, 'CGC': 2.6, 'CGA': 3.0, 'CGG': 1.7, 'AGT': 14.2, 'AGC': 9.8, 'AGA': 21.3, 'AGG': 9.2, 'GGT': 23.9, 'GGC': 9.8, 'GGA': 21.1, 'GGG': 6.0}, 'arabidopsis': {'TTT': 21.8, 'TTC': 21.4, 'TTA': 11.1, 'TTG': 14.7, 'CTT': 21.6, 'CTC': 14.3, 'CTA': 7.9, 'CTG': 10.7, 'ATT': 19.7, 'ATC': 15.2, 'ATA': 11.6, 'ATG': 23.9, 'GTT': 18.3, 'GTC': 11.7, 'GTA': 8.6, 'GTG': 13.3, 'TCT': 17.8, 'TCC': 15.6, 'TCA': 15.2, 'TCG': 8.9, 'CCT': 17.3, 'CCC': 10.8, 'CCA': 13.4, 'CCG': 8.2, 'ACT': 14.8, 'ACC': 12.2, 'ACA': 12.3, 'ACG': 7.3, 'GCT': 22.9, 'GCC': 15.5, 'GCA': 15.9, 'GCG': 9.8, 'TAT': 15.4, 'TAC': 14.4, 'CAT': 12.6, 'CAC': 11.0, 'CAA': 15.3, 'CAG': 12.7, 'AAT': 21.9, 'AAC': 20.0, 'AAA': 25.8, 'AAG': 29.5, 'GAT': 29.8, 'GAC': 17.3, 'GAA': 34.3, 'GAG': 23.8, 'TGT': 11.0, 'TGC': 10.7, 'TGG': 12.8, 'CGT': 8.5, 'CGC': 6.4, 'CGA': 5.4, 'CGG': 7.5, 'AGT': 15.3, 'AGC': 12.9, 'AGA': 14.8, 'AGG': 12.4, 'GGT': 19.4, 'GGC': 12.9, 'GGA': 17.2, 'GGG': 12.0}}
HASAN_NN = {"AA":(-7.9,-22.2),"TT":(-7.9,-22.2),"AT":(-7.2,-20.4),"TA":(-7.2,-21.3),
 "CA":(-8.5,-22.7),"TG":(-8.5,-22.7),"GT":(-8.4,-22.4),"AC":(-8.4,-22.4),
 "CT":(-7.8,-21.0),"AG":(-7.8,-21.0),"GA":(-8.2,-22.2),"TC":(-8.2,-22.2),
 "CG":(-10.6,-27.2),"GC":(-9.8,-24.4),"GG":(-8.0,-19.9),"CC":(-8.0,-19.9)}

def hasan_clean(seq):
    seq = re.sub(r"^>.*$", "", seq.upper(), flags=re.M)
    return re.sub(r"[^ACGT]", "", seq.replace("U", "T"))

def hasan_codons(seq):
    return [seq[i:i+3] for i in range(0, len(seq) - 2, 3)]

def hasan_gc(seq):
    return 100 * sum(seq.count(b) for b in "GC") / len(seq) if seq else 0.0

def hasan_translate(seq):
    return "".join(HASAN_CODE.get(c, "X") for c in hasan_codons(seq))

def hasan_revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def hasan_rscu(codons):
    counts, fam = Counter(codons), {}
    for c, aa in HASAN_CODE.items():
        fam.setdefault(aa, []).append(c)
    out = {}
    for aa, members in fam.items():
        total = sum(counts[c] for c in members)
        for c in members:
            out[c] = counts[c] * len(members) / total if total else 0.0
    return out

def hasan_cai(codons, host="human"):
    table = HASAN_HOSTS[host]
    fam = {}
    for c, aa in HASAN_CODE.items():
        if aa != "*":
            fam.setdefault(aa, []).append(c)
    weights = {}
    for aa, members in fam.items():
        top = max(table.get(c, 0.1) for c in members)
        for c in members:
            weights[c] = table.get(c, 0.1) / top
    vals = [weights[c] for c in codons if HASAN_CODE.get(c) not in ("*", "M", "W")]
    if not vals:
        return 0.0
    return math.exp(sum(math.log(max(v, 1e-9)) for v in vals) / len(vals))

def hasan_enc(codons):
    counts = Counter(c for c in codons if HASAN_CODE.get(c) != "*")
    fam = {}
    for c, aa in HASAN_CODE.items():
        if aa != "*":
            fam.setdefault(aa, []).append(c)
    by_k = {}
    for aa, members in fam.items():
        n = sum(counts[c] for c in members)
        if n > 1:
            f = (n * sum((counts[c] / n) ** 2 for c in members) - 1) / (n - 1)
            if f > 0:
                by_k.setdefault(len(members), []).append(f)
    def mean(k, fallback):
        return sum(by_k[k]) / len(by_k[k]) if by_k.get(k) else fallback
    f2, f4, f6 = mean(2, 0.5), mean(4, 0.25), mean(6, 1/6)
    f3 = mean(3, (f2 + f4) / 2)
    enc = 2 + 9/f2 + 1/f3 + 5/f4 + 3/f6
    return min(61.0, max(20.0, enc))

def hasan_tm(seq, na_mm=50, primer_nm=250):
    if not seq:
        return {}
    gc = sum(seq.count(b) for b in "GC")
    wallace = 2 * (len(seq) - gc) + 4 * gc
    salt = 64.9 + 41 * (gc - 16.4) / len(seq)
    dh, ds = 0.2, -5.7
    for i in range(len(seq) - 1):
        h, s = HASAN_NN[seq[i:i+2]]
        dh += h; ds += s
    for end in (seq[0], seq[-1]):
        if end in "AT":
            dh += 2.2; ds += 6.9
    ds += 0.368 * (len(seq) - 1) * math.log(na_mm / 1000)
    nn = dh * 1000 / (ds + 1.987 * math.log(primer_nm / 1e9 / 4)) - 273.15 if len(seq) > 1 else 0.0
    return {"wallace": wallace, "salt": salt, "nn": nn, "dH": dh, "dS": ds,
            "annealing": nn - 5, "gc_clamp": seq[-1] in "GC"}

def hasan_orfs(seq, min_aa=1):
    found = []
    for strand, s in (("+", seq), ("-", hasan_revcomp(seq))):
        for frame in range(3):
            codons = [s[i:i+3] for i in range(frame, len(s) - 2, 3)]
            start = None
            for idx, c in enumerate(codons):
                if c == "ATG" and start is None:
                    start = idx
                elif HASAN_CODE.get(c) == "*" and start is not None:
                    if idx - start >= min_aa:
                        a, b = frame + start * 3, frame + idx * 3 + 3
                        if strand == "-":
                            a, b = len(seq) - b, len(seq) - a
                        found.append({"strand": strand, "frame": frame + 1,
                                      "start": a + 1, "end": b,
                                      "protein": hasan_translate(s[frame+start*3:frame+idx*3])})
                    start = None
    return sorted(found, key=lambda o: -len(o["protein"]))

def hasan_variant(seq, variant):
    v = variant.strip()
    m = re.fullmatch(r"splice\s+(donor|acceptor)", v, re.I)
    if m:
        return {"type": f"Splice {m.group(1).lower()}", "detail": "Splicing signal affected — check exon boundary"}
    m = re.fullmatch(r"c\.(\d+)([+-]\d+)([ACGT])>([ACGT])", v, re.I)
    if m:
        donor = m.group(2).startswith("+")
        kind = "donor" if donor else "acceptor"
        return {"type": f"Splice {kind}", "detail": f"Intronic variant at c.{m.group(1)}{m.group(2)} — {kind} splicing signal affected"}
    m = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", v, re.I)
    if m:
        pos, ref, alt = int(m.group(1)), m.group(2).upper(), m.group(3).upper()
        ci = (pos - 1) // 3
        old = seq[ci*3:ci*3+3]
        if pos < 1 or len(old) < 3:
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        if seq[pos-1] != ref:
            return {"type": "Reference mismatch", "detail": f"Sequence has {seq[pos-1]} at c.{pos}, not {ref}"}
        if ref == alt:
            return {"type": "No change", "detail": f"Reference and alternate base are both {ref} at c.{pos}"}
        new = old[: (pos-1) % 3] + alt + old[(pos-1) % 3 + 1:]
        oa, na = HASAN_CODE[old], HASAN_CODE[new]
        if oa == na:
            t = "Synonymous"
        elif na == "*":
            t = "Nonsense (stop-gained)"
        elif oa == "*":
            t = "Stop-lost"
        elif ci == 0 and oa == "M":
            t = "Start-lost"
        else:
            t = "Missense"
        return {"type": t, "detail": f"Codon {ci+1}: {old} ({oa}) → {new} ({na})"}
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?delins([ACGT]+)", v, re.I)
    if m:
        start = int(m.group(1)); end = int(m.group(2)) if m.group(2) else start
        if start < 1 or end < start or end > len(seq):
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        net = len(m.group(3)) - (end - start + 1)
        t = "Frameshift delins" if net % 3 else "In-frame delins"
        return {"type": t, "detail": f"{end-start+1} base(s) replaced by {len(m.group(3))} at c.{start} — reading frame {'shifts' if net % 3 else 'kept'}"}
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?dup([ACGT]*)", v, re.I)
    if m:
        start = int(m.group(1)); end = int(m.group(2)) if m.group(2) else start
        n = end - start + 1
        if start < 1 or end < start or end > len(seq):
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        if m.group(3) and m.group(3).upper() != seq[start-1:end]:
            return {"type": "Reference mismatch", "detail": f"Sequence has {seq[start-1:end]} at c.{start}{'_' + str(end) if m.group(2) else ''}, not {m.group(3).upper()}"}
        t = "Frameshift dup" if n % 3 else "In-frame dup"
        return {"type": t, "detail": f"{n} base(s) duplicated at c.{start} — reading frame {'shifts' if n % 3 else 'kept'}"}
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?(del|ins)([ACGT]*)", v, re.I)
    if m:
        start = int(m.group(1)); end = int(m.group(2)) if m.group(2) else start
        kind, bases = m.group(3).lower(), m.group(4).upper()
        if kind == "ins":
            if not m.group(2) or end != start + 1 or not bases:
                return {"type": "Unrecognised", "detail": "Insertion needs two flanking positions, e.g. c.7_8insA"}
            if start < 1 or end > len(seq):
                return {"type": "Out of range", "detail": "Position beyond coding sequence"}
            t = "Frameshift ins" if len(bases) % 3 else "In-frame ins"
            return {"type": t, "detail": f"{len(bases)} base(s) inserted at c.{start}_{end} — reading frame {'shifts' if len(bases) % 3 else 'kept'}"}
        n = end - start + 1
        if start < 1 or end < start or end > len(seq):
            return {"type": "Out of range", "detail": "Position beyond coding sequence"}
        if bases and bases != seq[start-1:end]:
            return {"type": "Reference mismatch", "detail": f"Sequence has {seq[start-1:end]} at c.{start}{'_' + str(end) if m.group(2) else ''}, not {bases}"}
        t = "Frameshift del" if n % 3 else "In-frame del"
        return {"type": t, "detail": f"{n} base(s) deleted at c.{start} — reading frame {'shifts' if n % 3 else 'kept'}"}
    return {"type": "Unrecognised", "detail": "Use c.4A>G, c.7del, c.7_8insA, c.7dup, c.7_9delinsATG, c.100+1G>A or splice donor"}

def hasan_cpb(codons):
    if len(codons) < 2:
        return 0.0
    counts = Counter(codons)
    pairs = Counter(zip(codons, codons[1:]))
    total, seen = 0.0, 0
    for (a, b), v in pairs.items():
        exp = counts[a] / len(codons) * counts[b] / len(codons)
        if exp > 0:
            total += v * math.log((v / (len(codons) - 1)) / exp)
            seen += v
    return total / seen if seen else 0.0

def hasan_analyse(seq, host="human", variant=""):
    seq = hasan_clean(seq)
    codons = hasan_codons(seq)
    counts = Counter(codons)
    pct = [100 * counts[c] / len(codons) if codons else 0 for c in HASAN_CODE]
    mean = sum(pct) / len(pct)
    sd = math.sqrt(sum((x - mean) ** 2 for x in pct) / len(pct))
    table = HASAN_HOSTS[host]
    fam = {}
    for c, aa in HASAN_CODE.items():
        if aa != "*":
            fam.setdefault(aa, []).append(c)
    optimal = {max(m, key=lambda c: table.get(c, 0)) for m in fam.values()}
    cpg_obs = seq.count("CG")
    cpg_exp = seq.count("C") * seq.count("G") / len(seq) if seq else 0
    result = {
        "length": len(seq), "gc": hasan_gc(seq),
        "gc1": 100 * sum(c[0] in "GC" for c in codons) / len(codons) if codons else 0,
        "gc2": 100 * sum(c[1] in "GC" for c in codons) / len(codons) if codons else 0,
        "gc3": 100 * sum(c[2] in "GC" for c in codons) / len(codons) if codons else 0,
        "codon_mean_pct": mean, "codon_sd_pct": sd,
        "cai": hasan_cai(codons, host), "enc": hasan_enc(codons),
        "fop": 100 * sum(c in optimal for c in codons) / len(codons) if codons else 0,
        "rscu": hasan_rscu(codons), "protein": hasan_translate(seq),
        "revcomp": hasan_revcomp(seq), "tm": hasan_tm(seq),
        "cpg_oe": cpg_obs / cpg_exp if cpg_exp else 0,
        "gc_skew": (seq.count("G") - seq.count("C")) / max(1, seq.count("G") + seq.count("C")),
        "at_skew": (seq.count("A") - seq.count("T")) / max(1, seq.count("A") + seq.count("T")),
        "cpb": hasan_cpb(codons),
        "host_cai": {h: hasan_cai(codons, h) for h in HASAN_HOSTS},
        "orfs": hasan_orfs(seq),
    }
    win = max(5, min(50, len(seq) // 10 or 5))
    step = max(1, win // 2)
    result["windows"] = [hasan_gc(seq[i:i+win]) for i in range(0, len(seq) - win + 1, step)]
    result["win_size"] = win
    result["win_step"] = step
    if variant:
        result["variant"] = hasan_variant(seq, variant)
    return result

if __name__ == "__main__":
    demo = hasan_analyse("ATGGCTAGCTAGCTAGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCTAA",
                         variant="c.6T>C")
    for key in ("length", "gc", "gc3", "cai", "enc", "fop", "protein", "variant"):
        print(key, demo[key])
