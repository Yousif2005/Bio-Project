from biotoolkit.lab1_dna import complement, find_sites

CODON_TABLE = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def transcribe(dna_seq):
    return dna_seq.strip().upper().replace("T", "U")


def translate(seq):
    rna = seq.strip().upper().replace("T", "U")
    start = rna.find("AUG")
    if start == -1:
        return ""
    protein = []
    for i in range(start, len(rna) - 2, 3):
        codon = rna[i:i + 3]
        aa = CODON_TABLE.get(codon, "")
        if aa == "*":
            break
        if aa:
            protein.append(aa)
    return "".join(protein)


def classify(orig_seq, mut_seq):
    orig = orig_seq.strip().upper().replace("T", "U")
    mut = mut_seq.strip().upper().replace("T", "U")
    if len(orig) != len(mut):
        return "frameshift"
    diffs = sum(1 for a, b in zip(orig, mut) if a != b)
    if diffs == 0:
        return "silent"
    p_orig = translate(orig)
    p_mut = translate(mut)
    if p_orig == p_mut:
        return "silent"
    if diffs == 1:
        start = orig.find("AUG")
        if start != -1:
            for i in range(start, len(orig) - 2, 3):
                c_orig = CODON_TABLE.get(orig[i:i + 3], "")
                c_mut = CODON_TABLE.get(mut[i:i + 3], "")
                if c_mut == "*" and c_orig != "*":
                    return "nonsense"
        return "missense"
    return "frameshift"


def pcr_copies(cycles, efficiency=1.0):
    return (1 + efficiency) ** cycles


def cycles_needed(target, efficiency=1.0):
    if target <= 1:
        return 0
    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq, site, cut_offset=1):
    s = seq.strip().upper()
    positions_1based = find_sites(s, site)
    if not positions_1based:
        return [s]
    cuts = []
    for pos in positions_1based:
        cut_idx = (pos - 1) + cut_offset
        if 0 <= cut_idx <= len(s):
            cuts.append(cut_idx)
    cuts = sorted(set(cuts))
    if not cuts:
        return [s]
    fragments = []
    prev = 0
    for c in cuts:
        fragments.append(s[prev:c])
        prev = c
    fragments.append(s[prev:])
    return fragments


def copy_sequential(length):
    return length


def copy_doubling(length):
    if length <= 1:
        return 0
    steps = 0
    current = 1
    while current < length:
        current *= 2
        steps += 1
    return steps