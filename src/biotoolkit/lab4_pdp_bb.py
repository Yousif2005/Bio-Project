from collections import Counter
from itertools import product


def distances(y, X):
    """Return Counter multiset of distances from point y to each point in X."""
    return Counter(abs(y - x) for x in X)


def partial_digest(L):
    """Solve PDP via branch-and-bound and return (solutions, stats_dict)."""
    vals = list(L)
    if not vals:
        return [], {"calls": 0, "tested": 0}
    L_counter = Counter(vals)
    w = max(L_counter)
    if w <= 0:
        return [], {"calls": 0, "tested": 0}
    L_counter[w] -= 1
    if L_counter[w] == 0:
        del L_counter[w]
    sols = []
    stats = {"calls": 0, "tested": 0}
    place(L_counter, [0, w], w, sols, stats)
    return sols, stats


def place(L_counter, X, w, sols, stats):
    """Recursively place candidate sites using branch-and-bound pruning."""
    stats["calls"] += 1
    if not L_counter:
        sol = sorted(X)
        if sol not in sols:
            sols.append(sol)
        return
    y = max(L_counter)
    for c in sorted({y, w - y}, reverse=True):
        if c < 0 or c > w:
            continue
        stats["tested"] += 1
        d = distances(c, X)
        if all(L_counter[k] >= v for k, v in d.items()):
            next_L = Counter(L_counter)
            for k, v in d.items():
                next_L[k] -= v
                if next_L[k] <= 0:
                    del next_L[k]
            place(next_L, X + [c], w, sols, stats)


def spdp(gamma, lam):
    """Solve Simplified Partial Digest Problem from short digest gamma and long digest lam."""
    g = sorted(gamma)
    if len(g) < 2 or len(g) % 2 != 0:
        return 0, [], []
    N = len(g) // 2
    w = g[0] + g[-1]
    pairs = [(g[i], g[-1 - i]) for i in range(N)]
    target = Counter(lam)
    out = []
    for ch in product(*pairs):
        pts = sorted((0, w, *ch))
        frags = Counter(b - a for a, b in zip(pts, pts[1:]))
        if frags == target:
            out.append(pts)
    return w, pairs, out