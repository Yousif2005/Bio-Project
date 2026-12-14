from collections import deque


def reverse(p, i, j):
    """Reverse elements in tuple/sequence p from 1-based position i to j inclusive."""
    seq = tuple(p)
    n = len(seq)
    if n == 0 or i < 1 or j > n or i >= j:
        return seq
    return seq[: i - 1] + seq[i - 1 : j][::-1] + seq[j:]


def simple_reversal_sort(p):
    """Sort permutation p greedily by reversals and return [(move_1based, perm_after), ...]."""
    perm = tuple(p)
    steps = []
    n = len(perm)
    for k in range(1, n + 1):
        if perm[k - 1] != k:
            j = perm.index(k) + 1
            perm = reverse(perm, k, j)
            steps.append(((k, j), perm))
    return steps


def bfs_distances(n, prefix_only=False):
    """Compute exact reversal distances from identity (1..n) using BFS."""
    if not isinstance(n, int) or n <= 0:
        return {}
    ident = tuple(range(1, n + 1))
    dist = {ident: 0}
    queue = deque([ident])
    while queue:
        cur = queue.popleft()
        starts = [1] if prefix_only else range(1, n)
        for i in starts:
            for j in range(i + 1, n + 1):
                nxt = reverse(cur, i, j)
                if nxt not in dist:
                    dist[nxt] = dist[cur] + 1
                    queue.append(nxt)
    return dist


def pancake_sort(p):
    """Sort sequence p using prefix reversals and return list of prefix lengths flipped."""
    perm = tuple(p)
    flips = []
    for size in range(len(perm), 1, -1):
        pos = perm.index(size) + 1
        if pos == size:
            continue
        if pos != 1:
            perm = reverse(perm, 1, pos)
            flips.append(pos)
        perm = reverse(perm, 1, size)
        flips.append(size)
    return flips