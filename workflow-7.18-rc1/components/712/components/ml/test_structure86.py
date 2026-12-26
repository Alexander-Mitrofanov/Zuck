"""Regression tests for the unordered family evidence module."""

import math
import unittest
from itertools import product

from structure86 import structure


def reverse(word):
    return word.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


class StructureTests(unittest.TestCase):
    def test_empty_singleton_and_ambiguous_types(self):
        empty = structure("AAAAGGGTTTT", set())
        self.assertEqual(len(empty), 20)
        self.assertEqual(empty["st_types"], 0)
        self.assertEqual(empty["st_length_cv"], 0)
        self.assertEqual(empty["st_unit_excess"], 0)
        self.assertGreater(empty["st_stem"], 0)
        one = structure("ACGT", {"AAA"})
        self.assertEqual(one["st_components"], 1)
        self.assertEqual(one["st_length_cv"], 0)
        self.assertEqual(one["st_shared_interior7"], 0)
        amb = structure("NNNNN", {"NAAA", "AAAA"})
        self.assertEqual(amb["st_components"], 2)
        self.assertEqual(amb["st_ambiguous_fraction"], 0.5)
        self.assertEqual(amb["st_unit_period"], 0)
        self.assertEqual(amb["st_stem_relaxed"], 0)
        for sample in (empty, one, amb):
            self.assertEqual(sample.keys(), empty.keys())
            self.assertTrue(all(math.isfinite(x) for x in sample.values()))

    def test_independent_strand_order_and_duplicate_invariance(self):
        repeat = "TCAGTACGTAGCGCTTAGAAA"
        words = ["ACTGAACGGGTTAC", "TCCCTGGGTGTGAG", "TTGTAAACTACGT"]
        expected = structure(repeat, words)
        inverted = [reverse(w) for w in reversed(words)]
        self.assertEqual(expected, structure(reverse(repeat), inverted))
        self.assertEqual(expected, structure(repeat, words + inverted))
        self.assertEqual(expected, structure(repeat, set(words)))

    def test_connected_components_and_orientation(self):
        # A to C is two substitutions. A to B and B to C are each one.
        a = "A" * 16
        b = "C" + a[1:]
        c = "CC" + a[2:]
        z = structure("ACGT", {a, b, c, "C" * 16})
        self.assertEqual(z["st_types"], 4)
        self.assertEqual(z["st_components"], 2)
        self.assertEqual(z["st_largest_fraction"], 0.75)
        self.assertEqual(z["st_diverse_fraction"], 0.5)
        # Mutating the first base flips the canonical orientation.
        z = structure("ACGT", {"A" + "C" * 10, "T" + "C" * 10})
        self.assertEqual(z["st_components"], 1)
        z = structure("ACGT", {"A" * 16, "A" * 17})
        self.assertEqual(z["st_components"], 2)

    def test_internal_sharing_excludes_clones(self):
        motif = "ACGACCT"
        a = "AAA" + motif + "AAA"
        b = "CCC" + reverse(motif) + "CCC"
        shared = structure("TTTGG", {a, b})
        self.assertEqual(shared["st_components"], 2)
        self.assertEqual(shared["st_shared_interior7"], 1)
        self.assertEqual(shared["st_recurrent_interior7"], 1)
        clone = structure("TTTGG", {a, "C" + a[1:]})
        self.assertEqual(clone["st_components"], 1)
        self.assertEqual(clone["st_shared_interior7"], 0)
        self.assertEqual(clone["st_recurrent_interior7"], 0)

    def test_repeat_overlap_and_lengths(self):
        z = structure("A" * 24, {"T" * 15, "C" * 21})
        self.assertEqual(z["st_repeat_overlap7"], 0.5)
        self.assertEqual(z["st_repeat_overlap5"], 0.5)
        self.assertEqual(z["st_length_center"], 18)
        self.assertAlmostEqual(z["st_length_cv"], 3 / 18)
        self.assertEqual(z["st_length_coherence"], 0)
        self.assertEqual(z["st_frame_fraction"], 1)

    def test_inverted_arms(self):
        z = structure("AAAAGGGTTTT", set())
        self.assertAlmostEqual(z["st_stem"], 8 / 11)
        self.assertEqual(z["st_stem"], z["st_stem_terminal"])
        z = structure("AAAAGGGTTCT", set())
        self.assertGreaterEqual(z["st_stem_relaxed"], 6 / 11)
        self.assertGreaterEqual(z["st_stem_relaxed"], z["st_stem"])
        self.assertEqual(structure("ACGT", set())["st_stem"], 0)

    def test_unit_period_and_composition(self):
        z = structure("AT" * 12, {"AT" * 8, "AT" * 9})
        self.assertEqual(z["st_unit_period"], 1)
        self.assertGreater(z["st_unit_excess"], 0.5)
        self.assertLessEqual(z["st_unit_excess"], 1)

    def test_diverse_catalog(self):
        # Duplicating each base rules out one-substitution neighbors.
        words = {
            "AA" + "".join(b * 2 for b in tup) + "AA"
            for tup in product("ACGT", repeat=4)
        }
        z = structure("ACGTACGT", words)
        self.assertEqual(z["st_components"], len(words))
        self.assertTrue(all(math.isfinite(x) for x in z.values()))
        self.assertEqual(z, structure("ACGTACGT", sorted(words, reverse=True)))

    def test_malformed_input_fails(self):
        for bad in ["", "AX", "a", None]:
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    structure(bad, set())
                with self.assertRaises(ValueError):
                    structure("ACGT", {bad})


if __name__ == "__main__":
    unittest.main()
