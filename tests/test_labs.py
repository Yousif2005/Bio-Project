
import unittest

from biotoolkit import (
    lab1_dna,
    lab2_ops,
    lab3_pdp_brute,
    lab4_pdp_bb,
    lab5_motif_score,
    lab6_motif_search,
    lab7_rearrangements,
)


class TestLabs(unittest.TestCase):

    def test_lab1_dna_and_fasta(self):
        self.assertEqual(lab1_dna.complement("ATGCGTTAGC"), "TACGCAATCG")
        self.assertEqual(lab1_dna.reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")
        self.assertAlmostEqual(lab1_dna.gc_content("ATGCGTTAGC"), 0.5, places=3)
        self.assertEqual(lab1_dna.hydrogen_bonds("GATTACA"), 16)
        self.assertTrue(lab1_dna.is_palindromic_site("GAATTC"))
        self.assertFalse(lab1_dna.is_palindromic_site("GAATTG"))

        sample_seq = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"

        self.assertEqual(lab1_dna.find_sites(sample_seq, "GAATTC"), [18])
        self.assertEqual(lab1_dna.find_sites(sample_seq, "AAGCTT"), [24])
        self.assertEqual(lab1_dna.find_sites(sample_seq, "GGCC"), [11, 32])

        win = lab1_dna.most_gc_rich_window(sample_seq, 20)
        self.assertEqual(win[0], 17)
        self.assertEqual(win[1], "GAATTCAAGCTTGGGGCCCG")
        self.assertAlmostEqual(win[2], 0.6, places=3)

        fasta_text = (
            ">seq1 test\n"
            "ATGCGTTAGCGGCCATTGAATTCAAGCTTGG\n"
            "GGCCCGATATATTAGCGCGCGCGAATT\n"
            ">seq2\n"
            "TTTTAAAATATATATAGAATTCAAAA\n"
        )

        parsed = lab1_dna.parse_fasta(fasta_text)

        self.assertEqual(len(parsed["seq1"]), 58)
        self.assertAlmostEqual(lab1_dna.gc_content(parsed["seq1"]), 30 / 58, places=3)
        self.assertEqual(len(parsed["seq2"]), 26)
        self.assertAlmostEqual(lab1_dna.gc_content(parsed["seq2"]), 2 / 26, places=3)
        self.assertAlmostEqual(lab1_dna.storage_mb(3_100_000_000, 2), 775.0, places=3)

    def test_lab2_ops(self):
        # Translation
        self.assertEqual(lab2_ops.translate("AUGGCUUUGGGGUAA"), "MALG")

        # PCR
        self.assertAlmostEqual(
            lab2_ops.pcr_copies(30, 1.0),
            1073741824.0,
            places=3
        )

        self.assertEqual(lab2_ops.cycles_needed(1_000_000, 1.0), 20)
        self.assertEqual(lab2_ops.cycles_needed(1_000_000_000, 0.9), 33)

        # Restriction Digest
        frags1 = lab2_ops.digest("TTGAATTCAAGGGAATTCCCT", "GAATTC", 1)
        self.assertEqual([len(x) for x in frags1], [3, 10, 8])

        frags2 = lab2_ops.digest("AAGAATTCTTGAATTCGG", "GAATTC", 1)
        self.assertEqual([len(x) for x in frags2], [3, 8, 7])

        # Mutation Classification
        self.assertEqual(
            lab2_ops.classify("ATGGCTTGGGGCTAA", "ATGGCCUGGGGCTAA"),
            "silent"
        )

        self.assertEqual(
            lab2_ops.classify("ATGGCTTGGGGCTAA", "ATGGATTGGGGCTAA"),
            "missense"
        )

        self.assertEqual(
            lab2_ops.classify("ATGGCTTGGGGCTAA", "ATGGCTTGAGGCTAA"),
            "nonsense"
        )

        self.assertEqual(
            lab2_ops.classify("ATGGCTTGGGGCTAA", "ATGAGCTTGGGGCTAA"),
            "frameshift"
        )

    def test_lab3_and_lab4_pdp(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]

        expected_sols = [
            [0, 2, 4, 7, 10],
            [0, 3, 6, 8, 10]
        ]

        self.assertEqual(lab3_pdp_brute.brute_force_pdp(L), expected_sols)
        self.assertEqual(lab3_pdp_brute.n_from_len(10), 5)
        self.assertIsNone(lab3_pdp_brute.n_from_len(5))

        bb_sols, bb_stats = lab4_pdp_bb.partial_digest(L)

        self.assertEqual(sorted(bb_sols), expected_sols)
        self.assertEqual(bb_stats["calls"], 7)
        self.assertEqual(bb_stats["tested"], 10)

    def test_lab5_and_lab6_motifs(self):
        sites = [
            "AGGTACTT",
            "CCATACGT",
            "ACGTTAGT",
            "ACGTCCAT",
            "CCGTACGG"
        ]

        self.assertEqual(lab5_motif_score.consensus(sites), "ACGTACGT")
        self.assertEqual(lab5_motif_score.score(sites), 30)

        dna5 = [
            "AAAGACAATTACGTACTTACATAACATACACGTC",
            "GCACGAAACTTGTTGGCACGTACGTCCAGTGTGA",
            "TTAACCTACATAGGGTTAAGTAAGTGTGATGCAT",
            "CACGTCCGTTTTACTTGCTGTGTCCACCCCATCG",
            "CTGGCATTTACGTACGTTTATTACACTCAGAAAC",
        ]

        self.assertEqual(
            lab5_motif_score.consensus_score(dna5, (11, 18, 4, 2, 10), 8),
            36
        )

        sample4 = [
            "ACGTTTGACCGA",
            "TTACGTAGGCAT",
            "GGACGTCTATTC",
            "CCATACGTAGGA"
        ]

        self.assertEqual(
            lab6_motif_search.brute_force_median(sample4, 4),
            ("ACGT", 0)
        )

        self.assertEqual(
            lab6_motif_search.nearest_windows("ACGT", sample4),
            [1, 3, 3, 5]
        )

        self.assertEqual(
            lab6_motif_search.median_string_bb(sample4, 4),
            ("ACGT", 0, 33, 4)
        )

    def test_lab7_rearrangements(self):
        p = (6, 1, 2, 3, 4, 5)

        steps = lab7_rearrangements.simple_reversal_sort(p)
        self.assertEqual(len(steps), 5)

        dists = lab7_rearrangements.bfs_distances(6)
        self.assertEqual(dists[p], 2)
        self.assertEqual(max(dists.values()), 5)

        self.assertEqual(
            lab7_rearrangements.pancake_sort((3, 1, 4, 2)),
            [3, 4, 2, 3]
        )

    def test_edge_cases_no_crash(self):
        self.assertEqual(lab1_dna.gc_content(""), 0.0)
        self.assertEqual(lab1_dna.find_sites("atgc", "GAATTC"), [])

        self.assertEqual(lab2_ops.translate("GGGGGG"), "")
        self.assertEqual(lab2_ops.digest("ACGTACGT", "TTTT", 1), ["ACGTACGT"])

        self.assertEqual(lab3_pdp_brute.brute_force_pdp([]), [])

        self.assertEqual(
            lab4_pdp_bb.partial_digest([]),
            ([], {"calls": 0, "tested": 0})
        )

        self.assertEqual(
            lab5_motif_score.consensus_score(["ACGT"], (1,), 10),
            0
        )

        self.assertEqual(
            lab7_rearrangements.reverse((42,), 1, 1),
            (42,)
        )


    def test_additional_required_edge_cases(self):
        # Lowercase and ambiguous FASTA symbols are handled without crashing.
        self.assertEqual(lab1_dna.gc_content("atgn"), 1 / 3)
        self.assertEqual(lab1_dna.parse_fasta(">x\natgcnn\n")["x"], "ATGCNN")

        # Incomplete trailing codons are ignored; no start codon returns empty protein.
        self.assertEqual(lab2_ops.translate("AUGGCUUUGGGGUAA"), "MALG")
        self.assertEqual(lab2_ops.translate("AUGGCUU"), "MA")
        self.assertEqual(lab2_ops.translate("CCCCCC"), "")

        # Empty multiset and one-element permutation are valid edge cases.
        self.assertEqual(lab3_pdp_brute.delta_multiset([]), {})
        self.assertEqual(lab4_pdp_bb.partial_digest([]), ([], {"calls": 0, "tested": 0}))
        self.assertEqual(lab7_rearrangements.reverse((1,), 1, 1), (1,))
        self.assertEqual(lab7_rearrangements.bfs_distances(1), {(1,): 0})

        # Motif longer than the shortest sequence must return safe empty/zero results.
        self.assertEqual(lab5_motif_score.greedy_motif_search(["AC", "ACGT"], 3), [])
        self.assertEqual(lab5_motif_score.brute_force_motif(["AC", "ACGT"], 3), ((), 0))
        self.assertEqual(lab6_motif_search.median_string_bb(["AC", "ACGT"], 3), ("", 0, 0, 0))


if __name__ == "__main__":
    unittest.main()
