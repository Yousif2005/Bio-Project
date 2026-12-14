"""Deterministic six-stage BioKit analysis pipeline."""
from pathlib import Path
from math import comb

from biotoolkit import (
    lab1_dna,
    lab2_ops,
    lab3_pdp_brute,
    lab4_pdp_bb,
    lab5_motif_score,
    lab6_motif_search,
    lab7_rearrangements,
)

DEFAULT_PERMUTATION = (6, 1, 2, 3, 4, 5)


def _default_data_path(filename):
    """Find bundled data from a source checkout or an installed editable project."""
    here = Path(__file__).resolve()
    candidates = [here.parents[2] / "data" / filename, Path.cwd() / "data" / filename]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def _distance_multiset_from_sites(site_positions_1based, sequence_length, cut_offset=1):
    """Build the PDP distance multiset from actual restriction coordinates."""
    # A recognition site starts at 1-based position p. The assignment reference uses the reported 1-based cut coordinate as the
    # internal map point, with 0 and sequence_length as endpoints.
    points = sorted({0, sequence_length, *((p - 1 + cut_offset) for p in site_positions_1based if 0 <= p - 1 + cut_offset <= sequence_length)})
    return points, sorted(lab3_pdp_brute.delta_multiset(points).elements())


def _format_solutions(solutions):
    return repr(sorted((list(sorted(s)) for s in solutions), key=lambda x: tuple(x)))


def run_pipeline(
    fasta_text,
    enzyme="GAATTC",
    cut_offset=1,
    motif_len=4,
    window=20,
    pdp_lengths=None,
    permutation=None,
    input_label="data/example.fasta",
):
    """Run the six required stages and return a deterministic report string."""
    if motif_len <= 0:
        raise ValueError("motif_len must be positive")
    if window <= 0:
        raise ValueError("window must be positive")

    label_path = Path(str(input_label))
    safe_input_label = label_path.name if label_path.is_absolute() else str(input_label).replace("\\", "/")
    records = lab1_dna.parse_fasta(fasta_text)
    seqs = list(records.values())
    primary_seq = seqs[0] if seqs else ""

    # Stage 1: FASTA summary.
    lines = [
        "BioKit report",
        "=============",
        f"input: {safe_input_label}",
        f"        enzyme={enzyme} cut_offset={cut_offset}   motif_len={motif_len}   window={window}",
        f"records: {len(records)}",
        "",
        "[1] FASTA summary",
        "    name length GC",
    ]
    for name, seq in records.items():
        lines.append(f"    {name:<10} {len(seq):>6} {lab1_dna.gc_content(seq):.3f}")

    # Stage 2: restriction sites, always reported in biological 1-based coordinates.
    site_positions = lab1_dna.find_sites(primary_seq, enzyme)
    lines.extend(["", "[2] Restriction sites (1-based)", f"    enzyme:    {enzyme}", f"    positions: {site_positions}"])

    # Stage 3: digest simulation. Digest returns fragment strings, not lengths.
    fragments = lab2_ops.digest(primary_seq, enzyme, cut_offset)
    frag_lengths = [len(fragment) for fragment in fragments]
    lines.extend(["", "[3] Digest fragments", f"    lengths: {frag_lengths}"])

    # Stage 4: derive the distance multiset from the actual restriction map.
    if pdp_lengths is None:
        original_x, derived_lengths = _distance_multiset_from_sites(site_positions, len(primary_seq), cut_offset)
        lengths = derived_lengths
    else:
        lengths = sorted(int(value) for value in pdp_lengths)
        original_x = []

    if len(primary_seq) and not site_positions and pdp_lengths is None:
        # The no-cut map is the trivial two-endpoint map.
        brute_solutions = [[0, len(primary_seq)]]
        bb_solutions = [[0, len(primary_seq)]]
        bb_stats = {"calls": 1, "tested": 0}
        brute_candidates_tested = 1
    else:
        brute_solutions = lab3_pdp_brute.brute_force_pdp(lengths)
        bb_solutions, bb_stats = lab4_pdp_bb.partial_digest(lengths)
        site_count = lab3_pdp_brute.n_from_len(len(lengths))
        unique_candidates = len({v for v in lengths if 0 < v < max(lengths, default=0)})
        brute_candidates_tested = comb(unique_candidates, site_count - 2) if site_count is not None and unique_candidates >= site_count - 2 else 0

    if not original_x and pdp_lengths is not None:
        # For explicit PDP input, the original map is not known; do not claim recovery.
        recovered = None
    else:
        recovered = original_x in bb_solutions if original_x else False

    lines.extend([
        "",
        "[4] Partial digest reconstruction",
        f"    sites X (from [2]): {original_x if original_x else 'not supplied'}",
        f"    L = sorted Delta X: {lengths}",
        "    brute_force_pdp",
        f"        candidates tested: {brute_candidates_tested}",
        f"        solutions:         {_format_solutions(brute_solutions)}",
        "    partial_digest",
        f"        recursive calls:   {bb_stats.get('calls', 0)}",
        f"        candidates tested: {bb_stats.get('tested', 0)}",
        f"        solutions:         {_format_solutions(bb_solutions)}",
        f"    reconstructed: {'yes (X is among the solutions)' if recovered else ('not evaluated (explicit L)' if recovered is None else 'no')}",
    ])

    # Stage 5: use input sequences only when at least two records are present.
    motif_source = "input FASTA"
    motif_seqs = seqs if len(seqs) >= 2 else None
    if motif_seqs is None:
        fallback = _default_data_path("motif_example.txt")
        if fallback:
            motif_seqs = [line.strip().upper() for line in fallback.read_text(encoding="utf-8").splitlines() if line.strip()]
            motif_source = "data/motif_example.txt"
        else:
            motif_seqs = ["ACGTACGT", "ACGTTCGT"]
            motif_source = "built-in safe fallback (data file unavailable)"

    if any(len(s) < motif_len for s in motif_seqs):
        greedy_motifs = []
        brute_starts, brute_score = (), 0
        consensus_str, motif_score_val = "", 0
        median_str, min_dist, nodes_visited, leaves_visited = "", 0, 0, 0
    else:
        greedy_motifs = lab5_motif_score.greedy_motif_search(motif_seqs, motif_len)
        consensus_str = lab5_motif_score.consensus(greedy_motifs) if greedy_motifs else ""
        motif_score_val = lab5_motif_score.score(greedy_motifs)
        brute_starts, brute_score = lab5_motif_score.brute_force_motif(motif_seqs, motif_len)
        median_str, min_dist, nodes_visited, leaves_visited = lab6_motif_search.median_string_bb(motif_seqs, motif_len)

    lines.extend([
        "",
        "[5] Motif analysis",
        f"    source: {motif_source} ({len(motif_seqs)} sequences)",
        f"    greedy motifs:       {greedy_motifs}",
        f"    consensus:           {consensus_str}",
        f"    consensus score:     {motif_score_val}",
        f"    brute-force starts:  {brute_starts}",
        f"    brute-force score:   {brute_score}",
        f"    median string:       {median_str}",
        f"    total distance:      {min_dist}",
        f"    vertices visited:    {nodes_visited}",
        f"    leaves examined:     {leaves_visited}",
    ])

    # Stage 6: exact reversal distance, greedy reversal sequence, and pancake sort.
    if permutation is not None:
        perm = tuple(permutation)
        perm_source = "explicit permutation"
    else:
        perm_file = _default_data_path("permutation.txt")
        if perm_file:
            try:
                perm = tuple(int(value) for value in perm_file.read_text(encoding="utf-8").split())
                perm_source = "data/permutation.txt"
            except ValueError:
                perm = DEFAULT_PERMUTATION
                perm_source = "built-in default (invalid data/permutation.txt)"
        else:
            perm = DEFAULT_PERMUTATION
            perm_source = "built-in default (data/permutation.txt unavailable)"
    if sorted(perm) != list(range(1, len(perm) + 1)):
        raise ValueError("permutation must contain each integer from 1 through n exactly once")
    rev_steps = lab7_rearrangements.simple_reversal_sort(perm)
    bfs_map = lab7_rearrangements.bfs_distances(len(perm))
    exact_dist = bfs_map.get(perm, 0)
    approx_ratio = (len(rev_steps) / exact_dist) if exact_dist else (1.0 if not rev_steps else float("inf"))
    pancake_flips = lab7_rearrangements.pancake_sort(perm)
    lines.extend([
        "",
        "[6] Rearrangement demo",
        f"    source: {perm_source}",
        f"    permutation:        {perm}",
        f"    BFS exact distance: {exact_dist}",
        "    simple_reversal_sort:",
        f"        moves: {rev_steps}",
        f"        steps: {len(rev_steps)}",
        f"    approximation ratio: {len(rev_steps)} / {exact_dist} = {approx_ratio:.3g}" if exact_dist else f"    approximation ratio: undefined (exact distance is 0; greedy steps={len(rev_steps)})",
        f"    pancake_sort flips: {pancake_flips}",
    ])
    lines.extend(["", "end of report"])
    return "\n".join(lines) + "\n"
