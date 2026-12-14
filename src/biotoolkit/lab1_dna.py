COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def complement(seq):
    """Return the DNA complement strand (0-based sequence indexing)."""
    s = seq.upper()
    if any(b not in COMPLEMENT for b in s):
        raise ValueError("Invalid DNA base")
    return "".join(COMPLEMENT[b] for b in s)


def reverse_complement(seq):
    """Return the reverse complement strand (0-based sequence indexing)."""
    return complement(seq)[::-1]


def gc_content(seq):
    """Return the G/C fraction of seq, or 0.0 for empty sequences."""
    s = seq.upper()
    valid = [base for base in s if base in COMPLEMENT]
    if not valid:
        return 0.0
    # Ambiguous symbols (for example N) are excluded from the denominator.
    return (valid.count("G") + valid.count("C")) / len(valid)


def hydrogen_bonds(seq):
    """Return total hydrogen bonds (A-T=2, C-G=3)."""
    s = seq.upper()
    if any(b not in COMPLEMENT for b in s):
        raise ValueError("Invalid DNA base")
    return sum(2 if b in "AT" else 3 for b in s)


def is_palindromic_site(s):
    """Return True if DNA site equals its reverse complement."""
    seq = s.upper()
    return bool(seq) and seq == reverse_complement(seq)


def find_sites(seq, site):
    """Return 1-based start positions of site in seq (overlapping allowed)."""
    s = seq.upper()
    target = site.upper()
    if not s or not target or len(target) > len(s):
        return []
    return [
        i + 1
        for i in range(len(s) - len(target) + 1)
        if s[i : i + len(target)] == target
    ]


def most_gc_rich_window(seq, w=20):
    """Return (0-based start_index, window, gc_fraction) for the most GC-rich window."""
    s = seq.upper()
    if not s or w <= 0:
        return 0, "", 0.0
    if w >= len(s):
        return 0, s, gc_content(s)
    best_i, best = 0, -1.0
    for i in range(len(s) - w + 1):
        g = gc_content(s[i : i + w])
        if g > best:
            best_i, best = i, g
    return best_i, s[best_i : best_i + w], best


def parse_fasta(text):
    """Parse FASTA text into {record_name: uppercase_sequence}."""
    recs, name, buf = {}, None, []
    for line in text.strip().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name:
                recs[name] = "".join(buf)
            parts = line[1:].split()
            name = parts[0] if parts else "record"
            buf = []
        elif line:
            buf.append(line.upper())
    if name:
        recs[name] = "".join(buf)
    return recs


def storage_mb(n_bases, bits=2):
    """Return storage size in megabytes (1 MB = 10^6 bytes)."""
    return n_bases * bits / 8 / 1e6