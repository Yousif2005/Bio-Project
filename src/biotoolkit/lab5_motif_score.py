from collections import Counter
from math import log2


def profile(sub):
    """Return profile matrix dict mapping A, C, G, T to per-column counts (0-based columns)."""
    seqs = [s.upper() for s in sub if s]
    if not seqs:
        return {b: [] for b in "ACGT"}
    k = len(seqs[0])
    return {
        b: [sum(1 for s in seqs if i < len(s) and s[i] == b) for i in range(k)]
        for b in "ACGT"
    }


def consensus(sub):
    """Return consensus string across aligned substrings (0-based columns)."""
    seqs = [s.upper() for s in sub if s]
    if not seqs:
        return ""
    k = len(seqs[0])
    out = []
    for i in range(k):
        col = [s[i] for s in seqs if i < len(s) and s[i] in "ACGT"]
        if not col:
            out.append("A")
        else:
            counts = Counter(col)
            best_base = max("ACGT", key=lambda b: (counts[b], -ord(b)))
            out.append(best_base)
    return "".join(out)


def score(sub):
    """Return sum of maximum base counts across columns of aligned substrings."""
    seqs = [s.upper() for s in sub if s]
    if not seqs:
        return 0
    p = profile(seqs)
    k = len(seqs[0])
    return sum(max(p[b][i] for b in "ACGT") for i in range(k))


def info_content(counts):
    """Return information content in bits for a column count list."""
    vals = [c for c in counts if c is not None and c > 0]
    total = sum(vals)
    if total == 0:
        return 0.0
    return 2.0 + sum((c / total) * log2(c / total) for c in vals)


def consensus_score(dna, s, l):
    """Return consensus score for 1-based start positions s and motif length l."""
    seqs = [seq.upper() for seq in dna]
    if not seqs or l <= 0:
        return 0
    if any(l > len(seq) for seq in seqs):
        return 0
    sub = []
    for seq, pos in zip(seqs, s):
        start = pos - 1
        if start < 0 or start + l > len(seq):
            return 0
        sub.append(seq[start : start + l])
    return score(sub)


def windows(s, l):
    """Return all length-l substrings of sequence s (0-based slice order)."""
    seq = s.upper()
    if l <= 0 or l > len(seq):
        return []
    return [seq[i : i + l] for i in range(len(seq) - l + 1)]


def greedy_motif_search(dna, l):
    """Find candidate motif list of length l using greedy search across dna."""
    seqs = [s.upper() for s in dna]
    if not seqs or l <= 0 or any(l > len(s) for s in seqs):
        return []
    if len(seqs) == 1:
        w0 = windows(seqs[0], l)
        return [max(w0, key=lambda w: score([w]))] if w0 else []
    w0 = windows(seqs[0], l)
    w1 = windows(seqs[1], l)
    if not w0 or not w1:
        return []
    bp = max(
        ((a, b) for a in w0 for b in w1),
        key=lambda ab: score(list(ab)),
    )
    ch = list(bp)
    for s in seqs[2:]:
        ws = windows(s, l)
        if not ws:
            return []
        ch.append(max(ws, key=lambda w: score(ch + [w])))
    return ch


def brute_force_motif(dna, l):
    """Return (best_1based_start_vector, best_score) by exact branch-and-bound.

    Partial start vectors are pruned only when their optimistic maximum score
    cannot beat the best complete result. Ties keep the first start vector.
    """
    seqs = [s.upper() for s in dna]
    if not seqs or l <= 0 or any(l > len(s) for s in seqs):
        return (), 0
    all_windows = [windows(seq, l) for seq in seqs]
    best_starts, best_score = (), -1
    selected = []
    counts = [{base: 0 for base in "ACGT"} for _ in range(l)]

    def visit(index, current_score):
        nonlocal best_starts, best_score
        remaining = len(seqs) - index
        if current_score + remaining * l <= best_score:
            return
        if index == len(seqs):
            if current_score > best_score:
                best_score = current_score
                best_starts = tuple(selected)
            return
        for start, word in enumerate(all_windows[index], 1):
            updated = current_score
            for col, base in enumerate(word):
                before = max(counts[col].values())
                counts[col][base] += 1
                updated += max(counts[col].values()) - before
            selected.append(start)
            visit(index + 1, updated)
            selected.pop()
            for col, base in enumerate(word):
                counts[col][base] -= 1

    visit(0, 0)
    return best_starts, max(best_score, 0)
