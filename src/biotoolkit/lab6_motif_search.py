from itertools import product

ALPHABET = "ACGT"


def hamming(a, b):
    """Return number of mismatching positions between equal-length strings a and b."""
    s1, s2 = a.upper(), b.upper()
    n = min(len(s1), len(s2))
    return sum(1 for i in range(n) if s1[i] != s2[i]) + abs(len(s1) - len(s2))


def total_distance(w, dna):
    """Return sum over sequences of minimum Hamming distance to any length-|w| window."""
    pattern = w.upper()
    k = len(pattern)
    if k == 0 or not dna:
        return 0
    total = 0
    for seq in dna:
        s = seq.upper()
        if len(s) < k:
            total += k
            continue
        best_d = min(hamming(pattern, s[i : i + k]) for i in range(len(s) - k + 1))
        total += best_d
    return total


def brute_force_median(dna, l):
    """Return (best_motif, best_total_distance) over all ACGT l-mers."""
    seqs = [s.upper() for s in dna]
    if not seqs or l <= 0 or any(l > len(s) for s in seqs):
        return "", 0
    best_word = None
    best_dist = None
    for tup in product(ALPHABET, repeat=l):
        word = "".join(tup)
        d = total_distance(word, seqs)
        if best_dist is None or d < best_dist:
            best_dist = d
            best_word = word
    return best_word or "", best_dist if best_dist is not None else 0


def nearest_windows(v, dna):
    """Return 1-based start indices of closest window for pattern v in each sequence."""
    pattern = v.upper()
    k = len(pattern)
    if k == 0:
        return [1 for _ in dna]
    out = []
    for seq in dna:
        s = seq.upper()
        if len(s) < k:
            out.append(1)
            continue
        dists = [hamming(pattern, s[i : i + k]) for i in range(len(s) - k + 1)]
        out.append(dists.index(min(dists)) + 1)
    return out


def median_string_bb(dna, l):
    """Return (best_pattern, best_distance, visited_vertices, leaves_examined) via B&B."""
    seqs = [s.upper() for s in dna]
    if not seqs or l <= 0 or any(l > len(s) for s in seqs):
        return "", 0, 0, 0

    best = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(prefix):
        visited[0] += 1
        if prefix and total_distance(prefix, seqs) >= best[1]:
            return
        if len(prefix) == l:
            leaves[0] += 1
            d = total_distance(prefix, seqs)
            if d < best[1]:
                best[1] = d
                best[0] = prefix
            return
        for c in ALPHABET:
            visit(prefix + c)

    visit("")
    return best[0] or "", int(best[1]), visited[0], leaves[0]