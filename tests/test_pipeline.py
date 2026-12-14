from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from biotoolkit import bonus_parallel, cli, lab3_pdp_brute, lab6_motif_search, lab7_rearrangements as lab7, pipeline, repl


class TestPipeline(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).resolve().parent.parent
        self.fasta_path = self.root / "data" / "example.fasta"
        self.fasta_text = self.fasta_path.read_text(encoding="utf-8")

    def test_reference_pipeline_values_and_six_sections(self):
        report = pipeline.run_pipeline(self.fasta_text)
        self.assertIn("[1] FASTA summary", report)
        self.assertIn("[2] Restriction sites (1-based)", report)
        self.assertIn("[3] Digest fragments", report)
        self.assertIn("[4] Partial digest reconstruction", report)
        self.assertIn("[5] Motif analysis", report)
        self.assertIn("[6] Rearrangement demo", report)
        self.assertIn("positions: [18]", report)
        self.assertIn("lengths: [18, 40]", report)
        self.assertIn("L = sorted Delta X: [18, 40, 58]", report)
        self.assertIn("reconstructed: yes", report)
        self.assertIn("approximation ratio: 5 / 2 = 2.5", report)

    def test_pipeline_is_deterministic(self):
        first = pipeline.run_pipeline(self.fasta_text)
        second = pipeline.run_pipeline(self.fasta_text)
        self.assertEqual(first.encode("utf-8"), second.encode("utf-8"))

    def test_absolute_input_path_is_not_written_to_report(self):
        report = pipeline.run_pipeline(self.fasta_text, input_label=str(self.fasta_path.resolve()))
        self.assertIn(f"input: {self.fasta_path.name}", report)
        self.assertNotIn(str(self.fasta_path.resolve()), report)

    def test_no_cut_and_single_record_fallback(self):
        one_record = ">single\nATGCGTACGT\n"
        report = pipeline.run_pipeline(one_record, enzyme="TTTT", motif_len=4)
        self.assertIn("positions: []", report)
        self.assertIn("lengths: [10]", report)
        self.assertIn("reconstructed: yes", report)
        self.assertIn("source: data/motif_example.txt (5 sequences)", report)

    def test_custom_pipeline_parameters(self):
        report = pipeline.run_pipeline(
            self.fasta_text, enzyme="AAGCTT", cut_offset=1, motif_len=3,
            window=10, permutation=(3, 1, 2)
        )
        self.assertIn("enzyme=AAGCTT cut_offset=1   motif_len=3   window=10", report)
        self.assertIn("permutation:        (3, 1, 2)", report)

    def test_repl_and_cli_produce_byte_identical_report(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            cli_out = tmp / "cli_report.txt"
            repl_out = tmp / "repl_report.txt"
            rc = cli.main([
                "pipeline", "--fasta", str(self.fasta_path), "--enzyme", "GAATTC",
                "--motif-len", "4", "--window", "20", "--out", str(cli_out),
            ])
            self.assertEqual(rc, 0)
            session = {}
            repl.handle_line(
                f'pipeline("{str(self.fasta_path).replace(chr(92), "/")}", "GAATTC", 4, 20, "{str(repl_out).replace(chr(92), "/")}")',
                session,
            )
            self.assertEqual(cli_out.read_bytes(), repl_out.read_bytes())

    def test_repl_required_set_equals_syntax(self):
        session = {}
        keep, output = repl.handle_line('set seq = "ATGCGTTAGC"', session)
        self.assertTrue(keep)
        self.assertEqual(session["seq"], "ATGCGTTAGC")
        keep, output = repl.handle_line("reverse_complement(seq)", session)
        self.assertEqual(output, "'GCTAACGCAT'")

    def test_cli_motif_search_name_and_legacy_alias(self):
        parser = cli.build_parser()
        self.assertEqual(parser.parse_args(["motif-search", "--seqs", "ACGT", "--k", "2"]).command, "motif-search")
        self.assertEqual(parser.parse_args(["median-search", "--seqs", "ACGT", "--k", "2"]).command, "median-search")

    def test_parallel_search_matches_serial(self):
        lengths = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        self.assertEqual(
            bonus_parallel.parallel_brute_force_pdp(lengths, jobs=2),
            lab3_pdp_brute.brute_force_pdp(lengths),
        )
        seqs = ["ACGTACGT", "TTGTACGT", "AGGTACGA"]
        self.assertEqual(
            bonus_parallel.parallel_brute_force_motif(seqs, 3, jobs=2),
            lab6_motif_search.brute_force_median(seqs, 3),
        )
        self.assertEqual(
            bonus_parallel.reversal_distance_counts(4, jobs=2),
            {distance: sum(1 for value in lab7.bfs_distances(4).values() if value == distance)
             for distance in set(lab7.bfs_distances(4).values())},
        )

    def test_python_m_biotoolkit_runs(self):
        proc = subprocess.run(
            [sys.executable, "-m", "biotoolkit"], cwd=str(self.root),
            input="quit\n", text=True, capture_output=True, timeout=15,
            env={key: value for key, value in __import__("os").environ.items() if key != "PYTHONPATH"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)


if __name__ == "__main__":
    unittest.main()
