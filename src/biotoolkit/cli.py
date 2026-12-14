import argparse
from pathlib import Path

from biotoolkit import (
    bonus_parallel,
    lab1_dna,
    lab2_ops,
    lab4_pdp_bb,
    lab5_motif_score,
    lab6_motif_search,
    lab7_rearrangements,
    pipeline,
)


def build_parser():
    parser = argparse.ArgumentParser(prog="toolkit", description="BioKit command-line interface")
    sub = parser.add_subparsers(dest="command", required=True)

    p_fasta = sub.add_parser("fasta", help="Parse FASTA and show lengths and GC content")
    p_fasta.add_argument("--fasta", required=True)

    p_trans = sub.add_parser("translate", help="Translate sequence")
    p_trans.add_argument("--seq", required=True)

    p_mut = sub.add_parser("mutate", help="Classify mutation between original and mutated sequence")
    p_mut.add_argument("--orig", required=True)
    p_mut.add_argument("--mut", required=True)

    p_dig = sub.add_parser("digest", help="Digest sequence at restriction site")
    p_dig.add_argument("--seq", required=True)
    p_dig.add_argument("--site", required=True)
    p_dig.add_argument("--cut-offset", type=int, default=1)

    p_pdp_bf = sub.add_parser("pdp-brute", help="Brute-force PDP from distance list")
    p_pdp_bf.add_argument("--lengths", nargs="+", type=int, required=True)
    p_pdp_bf.add_argument("--jobs", type=int, default=1)

    p_pdp_bb = sub.add_parser("pdp-bb", help="Branch-and-bound PDP from distance list")
    p_pdp_bb.add_argument("--lengths", nargs="+", type=int, required=True)

    p_mscore = sub.add_parser("motif-score", help="Score motif start vector")
    p_mscore.add_argument("--seqs", nargs="+", required=True)
    p_mscore.add_argument("--starts", nargs="+", type=int, required=True)
    p_mscore.add_argument("--l", type=int, default=None)

    p_median = sub.add_parser("motif-search", aliases=["median-search"], help="Search median string / motif")
    p_median.add_argument("--seqs", nargs="+", required=True)
    p_median.add_argument("--k", type=int, required=True)
    p_median.add_argument("--mode", choices=["brute", "bb"], default="bb")
    p_median.add_argument("--jobs", type=int, default=1)

    p_rev = sub.add_parser("reversals", help="Greedy reversal sort")
    p_rev.add_argument("--perm", nargs="+", type=int, required=True)

    p_rcount = sub.add_parser("reversals-count", help="Count permutations by exact reversal distance")
    p_rcount.add_argument("--n", type=int, required=True)
    p_rcount.add_argument("--prefix-only", action="store_true")
    p_rcount.add_argument("--jobs", type=int, default=1)

    p_pan = sub.add_parser("pancake", help="Pancake prefix reversal sort")
    p_pan.add_argument("--perm", nargs="+", type=int, required=True)

    p_pipe = sub.add_parser("pipeline", help="Run 6-stage pipeline and write report")
    p_pipe.add_argument("--fasta", required=True)
    p_pipe.add_argument("--enzyme", default="GAATTC")
    p_pipe.add_argument("--cut-offset", type=int, default=1)
    p_pipe.add_argument("--motif-len", type=int, default=4)
    p_pipe.add_argument("--window", type=int, default=20)
    p_pipe.add_argument("--pdp-lengths", nargs="+", type=int, default=None)
    p_pipe.add_argument("--permutation", nargs="+", type=int, default=None)
    p_pipe.add_argument("--out", default="report.txt")

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "fasta":
        text = Path(args.fasta).read_text(encoding="utf-8")
        records = lab1_dna.parse_fasta(text)
        for name, seq in records.items():
            print(f"{name}: length={len(seq)} gc={lab1_dna.gc_content(seq):.3f}")
        return 0

    if args.command == "translate":
        print(lab2_ops.translate(args.seq))
        return 0

    if args.command == "mutate":
        print(lab2_ops.classify(args.orig, args.mut))
        return 0

    if args.command == "digest":
        frags = lab2_ops.digest(args.seq, args.site, args.cut_offset)
        print(f"fragments={len(frags)} lengths={[len(f) for f in frags]}")
        return 0

    if args.command == "pdp-brute":
        print(bonus_parallel.parallel_brute_force_pdp(args.lengths, jobs=args.jobs))
        return 0

    if args.command == "pdp-bb":
        sols, stats = lab4_pdp_bb.partial_digest(args.lengths)
        print(f"solutions={sols} stats={stats}")
        return 0

    if args.command == "motif-score":
        motif_len = args.l if args.l is not None else len(args.starts)
        print(lab5_motif_score.consensus_score(args.seqs, args.starts, motif_len))
        return 0

    if args.command in {"motif-search", "median-search"}:
        if args.mode == "brute":
            print(bonus_parallel.parallel_brute_force_motif(args.seqs, args.k, jobs=args.jobs))
        else:
            print(lab6_motif_search.median_string_bb(args.seqs, args.k))
        return 0

    if args.command == "reversals":
        print(lab7_rearrangements.simple_reversal_sort(args.perm))
        return 0

    if args.command == "reversals-count":
        print(
            bonus_parallel.reversal_distance_counts(
                args.n, prefix_only=args.prefix_only, jobs=args.jobs
            )
        )
        return 0

    if args.command == "pancake":
        print(lab7_rearrangements.pancake_sort(args.perm))
        return 0

    if args.command == "pipeline":
        fasta_path = Path(args.fasta)
        fasta_text = fasta_path.read_text(encoding="utf-8")
        resolved_path = fasta_path.resolve()
        resolved_cwd = Path.cwd().resolve()
        if resolved_path.is_relative_to(resolved_cwd):
            label = str(resolved_path.relative_to(resolved_cwd)).replace("\\", "/")
        else:
            label = fasta_path.name
        report = pipeline.run_pipeline(
            fasta_text,
            enzyme=args.enzyme,
            cut_offset=args.cut_offset,
            motif_len=args.motif_len,
            window=args.window,
            pdp_lengths=args.pdp_lengths,
            permutation=args.permutation,
            input_label=label,
        )
        Path(args.out).write_text(report, encoding="utf-8")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())