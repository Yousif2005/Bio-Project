from collections import Counter
from itertools import combinations


def delta_multiset(X):
    """Return Counter multiset of pairwise distances for points X (0-based coordinates)."""
    pts = list(X)
    return Counter(abs(a - b) for a, b in combinations(pts, 2))


def n_from_len(m):
    """Return site count n if m = n*(n-1)/2 for integer n >= 2, else None."""
    if not isinstance(m, int) or m <= 0:
        return None
    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n >= 2 and n * (n - 1) // 2 == m else None


def brute_force_pdp(L):
    """Return sorted list of valid restriction site sets for distance multiset L."""
    vals = list(L)
    if not vals:
        return []
    w = max(vals)
    target = Counter(vals)
    n = n_from_len(len(vals))
    if n is None:
        return []
    cand = sorted({v for v in vals if 0 < v < w})
    if len(cand) < n - 2:
        return []
    solutions = []
    for inner in combinations(cand, n - 2):
        candidate = sorted((0, w) + inner)
        if delta_multiset(candidate) == target:
            solutions.append(candidate)
    return solutions


def mirror(X):
    """Return mirror-reflected coordinates of X relative to its maximum value."""
    pts = list(X)
    if not pts:
        return []
    w = max(pts)
    return sorted(w - x for x in pts)