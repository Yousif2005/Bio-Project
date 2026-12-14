from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
import random
import time

from biotoolkit import lab3_pdp_brute, lab6_motif_search, lab7_rearrangements


def _pdp_worker(args):
    cand, w, target, index_chunk = args
    matches = []
    for idxs in index_chunk:
        inner = [cand[i] for i in idxs]
        candidate = sorted((0, w) + tuple(inner))
        if lab3_pdp_brute.delta_multiset(candidate) == target:
            matches.append(candidate)
    return matches


def parallel_brute_force_pdp(L, jobs=1):
    vals = list(L)
    if not vals:
        return []
    w = max(vals)
    target = Counter(vals)
    n = lab3_pdp_brute.n_from_len(len(vals))
    if n is None:
        return []
    cand = sorted({v for v in vals if 0 < v < w})
    if len(cand) < n - 2:
        return []

    all_idx = list(combinations(range(len(cand)), n - 2))
    if jobs is None or jobs <= 1 or len(all_idx) < 32:
        return lab3_pdp_brute.brute_force_pdp(vals)

    workers = min(jobs, len(all_idx))
    chunk_size = max(1, (len(all_idx) + workers - 1) // workers)
    chunks = [all_idx[i : i + chunk_size] for i in range(0, len(all_idx), chunk_size)]
    tasks = [(cand, w, target, ch) for ch in chunks]

    solutions = []
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for part in executor.map(_pdp_worker, tasks):
            solutions.extend(part)
    return solutions


def _motif_worker(args):
    seqs, word_chunk = args
    best_word = None
    best_dist = None
    for word in word_chunk:
        dist = lab6_motif_search.total_distance(word, seqs)
        if best_dist is None or dist < best_dist:
            best_dist = dist
            best_word = word
    return best_word, best_dist


def parallel_brute_force_motif(dna, l, jobs=1):
    seqs = [s.upper() for s in dna]
    if not seqs or l <= 0 or any(l > len(s) for s in seqs):
        return "", 0

    words = ["".join(tup) for tup in product(lab6_motif_search.ALPHABET, repeat=l)]
    if not words:
        return "", 0

    if jobs is None or jobs <= 1 or len(words) < 32:
        return lab6_motif_search.brute_force_median(seqs, l)

    workers = min(jobs, len(words))
    chunk_size = max(1, (len(words) + workers - 1) // workers)
    chunks = [words[i : i + chunk_size] for i in range(0, len(words), chunk_size)]
    tasks = [(seqs, ch) for ch in chunks]

    best_word = None
    best_dist = None
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for cand_word, cand_dist in executor.map(_motif_worker, tasks):
            if cand_word is None or cand_dist is None:
                continue
            if best_dist is None or cand_dist < best_dist:
                best_dist = cand_dist
                best_word = cand_word

    return best_word or "", best_dist if best_dist is not None else 0


def _reversal_level_worker(args):
    states, n, prefix_only = args
    starts = [1] if prefix_only else range(1, n)
    discovered = set()
    for cur in states:
        for i in starts:
            for j in range(i + 1, n + 1):
                discovered.add(lab7_rearrangements.reverse(cur, i, j))
    return discovered


def reversal_distance_counts(n, prefix_only=False, jobs=1):
    if not isinstance(n, int) or n <= 0:
        return {}

    ident = tuple(range(1, n + 1))
    visited = {ident}
    frontier = [ident]
    counts = {0: 1}
    step = 0

    while frontier:
        step += 1
        if jobs is None or jobs <= 1 or len(frontier) < 24:
            next_frontier = []
            starts = [1] if prefix_only else range(1, n)
            for cur in frontier:
                for i in starts:
                    for j in range(i + 1, n + 1):
                        nxt = lab7_rearrangements.reverse(cur, i, j)
                        if nxt not in visited:
                            visited.add(nxt)
                            next_frontier.append(nxt)
        else:
            workers = min(jobs, len(frontier))
            chunk_size = max(1, (len(frontier) + workers - 1) // workers)
            chunks = [frontier[i : i + chunk_size] for i in range(0, len(frontier), chunk_size)]
            tasks = [(ch, n, prefix_only) for ch in chunks]
            candidates = set()
            with ProcessPoolExecutor(max_workers=workers) as executor:
                for part in executor.map(_reversal_level_worker, tasks):
                    candidates.update(part)
            next_frontier = [st for st in candidates if st not in visited]
            visited.update(next_frontier)

        if next_frontier:
            counts[step] = len(next_frontier)
        frontier = next_frontier

    return counts


def run_benchmark(jobs_list=(1, 2, 4, 8)):
    rng = random.Random(42)
    bases = list(lab6_motif_search.ALPHABET)
    sample_seqs = ["".join(rng.choice(bases) for _ in range(18)) for _ in range(5)]
    sample_l = 6

    pdp_sites = [0, 3, 7, 12, 19, 25, 31, 38, 45]
    pdp_L = list(lab3_pdp_brute.delta_multiset(pdp_sites))

    workloads = [
        (
            "PDP brute-force (9 sites)",
            lambda k: parallel_brute_force_pdp(pdp_L, jobs=k),
            lab3_pdp_brute.brute_force_pdp(pdp_L),
        ),
        (
            "Motif brute-force (5 seqs, l=6)",
            lambda k: parallel_brute_force_motif(sample_seqs, sample_l, jobs=k),
            lab6_motif_search.brute_force_median(sample_seqs, sample_l),
        ),
        (
            "Reversal distance counts (n=7)",
            lambda k: reversal_distance_counts(7, jobs=k),
            dict(
                (d, sum(1 for v in lab7_rearrangements.bfs_distances(7).values() if v == d))
                for d in set(lab7_rearrangements.bfs_distances(7).values())
            ),
        ),
    ]

    for title, runner, expected in workloads:
        print(f"\n=== {title} ===")
        baseline = None
        for k in jobs_list:
            start = time.perf_counter()
            result = runner(k)
            elapsed = time.perf_counter() - start
            if k == 1:
                baseline = elapsed
            speedup = (baseline / elapsed) if elapsed > 0 and baseline else 0.0
            parity = result == expected
            print(f"jobs={k}: time={elapsed:.4f}s | speedup={speedup:.2f}x | parity={parity}")


if __name__ == "__main__":
    run_benchmark((1, 2, 4, 8))