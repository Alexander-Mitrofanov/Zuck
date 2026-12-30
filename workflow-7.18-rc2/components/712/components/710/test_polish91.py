"""Synthetic edge cases for fragment-consensus spacer corrections."""

import unittest
from polish91 import polish, _canon, _rc

R = _canon("AGCTTAGGGTCTAGACTTCTGGACTATC")
S = _canon("ATTCTGTCCATGCATAAGGTCGCTCTGAGC")
ALT = S[:14] + ("C" if S[14] != "C" else "A") + S[15:]
P = _canon(ALT)
MATE = "GACT" * 25


def read(i, word, pad, owner=R, right=True, reverse=False, q="I"):
    seq = "C" * pad + owner[-13:] + word + (owner[:13] if right else "TTTTT")
    if reverse:
        seq = _rc(seq)
    return (str(i), seq, q * len(seq), MATE, "I" * len(MATE))


def case():
    return [read(1, S, 1), read(2, ALT, 2), read(3, ALT, 3, reverse=True)]


def propose(reads, spacers=None):
    words = spacers or {S}
    return polish(words, {s: {R} for s in words}, reads)[S]


class PolishingTests(unittest.TestCase):
    def test_strands(self):
        reads = case()
        v = propose(reads)
        self.assertEqual(
            (v["proposal"], v["accept"], v["fragments"], v["both_ends"]), (P, 1, 2, 2)
        )
        self.assertEqual(v, propose(list(reversed(reads))))
        self.assertEqual(v["original_site"], 1)
        self.assertEqual(v["alternative_site"], 2)
        other = [
            read(1, S, 1, _rc(R)),
            read(2, ALT, 2, _rc(R)),
            read(3, ALT, 3, _rc(R)),
        ]
        self.assertEqual(propose(other)["accept"], 1)

    def test_duplicate_and_mates(self):
        reads = case()[:2]
        p, a, q, b, t = reads[-1]
        for duplicate in [reads[-1], ("other", a, q, b, t), ("other", b, t, a, q)]:
            row = propose(reads + [duplicate])
            self.assertEqual((row["accept"], row["fragments"]), (0, 1))
        mixed = case()
        mixed[0] = (mixed[0][0], mixed[0][1], mixed[0][2], a, q)
        self.assertEqual(propose(mixed)["accept"], 0)

    def test_protect_extra_original(self):
        for other in [
            read(4, S, 8),
            read(4, S[3:24], 7),
            read(4, S[3:24], 7, reverse=True),
        ]:
            row = propose(case() + [other])
            self.assertEqual(row["accept"], 0)
            self.assertEqual(row["original_site"], 2)

    def test_conflict(self):
        third = next(b for b in "ACGT" if b not in (S[14], ALT[14]))
        for seq in [
            S[:14] + third + S[15:],
            S[:13] + ("A" if S[13] != "A" else "C") + S[14:],
        ]:
            self.assertEqual(propose(case() + [read(4, seq, 8)])["accept"], 0)

    def test_quality_and_offsets(self):
        for x in [read(4, ALT, 8, q="!"), read(4, ALT, 2, right=False)]:
            self.assertEqual(propose(case()[:2] + [x])["accept"], 0)
        one_side = [
            read(1, S, 1),
            read(2, ALT, 2, right=False),
            read(3, ALT, 3, right=False),
        ]
        self.assertEqual(propose(one_side)["accept"], 0)

    def test_merge_and_collisions(self):
        reads = case()
        self.assertEqual(propose(reads, {S, P})["accept"], 0)
        reads.append(read(4, ALT, 5))
        x = polish({S, P}, {S: {R}, P: {R}}, reads)
        self.assertEqual(x[S]["reason"], "merge")
        self.assertEqual(x[P]["accept"], 0)
        self.assertEqual(polish({S, P}, {S: {R}, P: {"C" * 24}}, reads)[S]["accept"], 0)
        neighbor = ALT[:7] + ("C" if ALT[7] != "C" else "A") + ALT[8:]
        y = polish(
            {S, _canon(neighbor)},
            {S: {R}, _canon(neighbor): {R}},
            reads + [read(7, neighbor, 7)],
        )
        self.assertTrue(all(v["accept"] == 0 and v["collisions"] for v in y.values()))

    def test_unavailable(self):
        self.assertEqual(polish({S}, {S: {R, "A" * 19}}, case()), {})
        self.assertEqual(polish({S}, {S: {R}}, case()[1:]), {})
        with self.assertRaises(ValueError):
            propose(iter(case()))
        with self.assertRaises(ValueError):
            propose(case() + [read(1, S, 9)])
        with self.assertRaises(ValueError):
            propose([("x", "AT", "!", "C", "!")])
