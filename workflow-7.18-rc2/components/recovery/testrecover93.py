"""Small independent examples for the two evidence tables."""

import unittest
from recover93 import RAPID, JOINT, VERSION, words, features, allow, resolve


class Recovery(unittest.TestCase):
    def setUp(self):
        self.prior = {("AC", "AAA"), ("CG", "CAC")}
        self.context = {("AC", "GTGT")}
        self.other = {("TT", "AAA"), ("GC", "AAC")}
        self.candidates = [
            dict(word="AAA", score=0.475, intact=0),
            dict(word="AAA", score=0.475, intact=2),
            dict(word="CAC", score=0.75, intact=0),
        ]
        self.rows = [("GG", "CAC", 0.425, 1)]
        self.args = (self.prior, self.context, self.other, self.candidates, self.rows)

    def test_inclusion(self):
        self.assertFalse(allow([11, 11]))
        self.assertTrue(allow([5, 13]))
        self.assertFalse(allow([4, 13]))
        self.assertRaises(ValueError, allow, [13, 12])

    def test_bands(self):
        x = features(*self.args)
        self.assertEqual(x["AAA"], ("RZ/1/0/0/2/1", ["AC", "TT"]))
        self.assertEqual(x["CAC"], ("R/0/1/1/3/0", ["CG"]))
        self.assertEqual(x["AAC"], ("Z/0/0/0/0/0", ["GC"]))

    def test_two_modes(self):
        model = dict(
            version=VERSION,
            tables={RAPID: {"R/1/0/0/2/1": [4, 12]}, JOINT: {"RZ/1/0/0/2/1": [6, 12]}},
        )
        q, seen = resolve(model, *self.args)
        self.assertEqual(q[RAPID], self.context)
        self.assertEqual(q[JOINT], self.context | {("AC", "AAA"), ("TT", "AAA")})
        self.assertNotIn("AAC", seen[RAPID])
        self.assertEqual(words(q[JOINT]), {"GTGT", "AAA"})

    def test_exact_identity(self):
        args = (
            self.prior,
            self.context | {("AT", "AAA")},
            self.other,
            self.candidates,
            self.rows,
        )
        self.assertNotIn("AAA", features(*args))

    def test_longer(self):
        q = features(
            set(), {("GC", "AAA")}, {("AT", "GTTTG"), ("GC", "CCCAAACCC")}, [], []
        )
        self.assertEqual(q["GTTTG"][0], "Z/0/0/1/0/0")
        self.assertEqual(q["CCCAAACCC"][0], "Z/1/0/0/0/0")
