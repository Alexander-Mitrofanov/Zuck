"""Parity checks against exhaustive Rapid votes, including ties and conflicting fragments."""

import unittest
from random import Random
from segments15 import Piece, Obs, separate
from fastfeatures17 import choose
from tallyfast import distinct, tally


def observation(base, fid, start, letters, quals, lo=0, mate=0):
    p = Piece(fid, mate, False, letters, quals, 0, len(letters), 12, 0)
    return Obs(
        p,
        start,
        lo,
        letters,
        quals,
        True,
        sum(x != base[j] for j, x in enumerate(letters, lo)),
        ("", ""),
    )


class Parity(unittest.TestCase):
    def check(self, s, rows):
        self.assertEqual(choose(s, rows), tally(s, rows))
        self.assertEqual(separate(rows), distinct(rows))

    def test_ties(self):
        for letters in ["ACTT", "GG", "ATCC", "A", "T", "TGC", "ACC", "CCC", "AGTGG"]:
            for q in ["!", "~", "I", "$"]:
                rows = [
                    observation("A", i, i // 2, b, q) for i, b in enumerate(letters)
                ]
                self.check("A", rows)

    def test_collisions(self):
        a = observation("AAA", 10, 4, "AGA", "!!!")
        b = observation("AAA", 10, 5, "AAA", "I!I", mate=1)
        c = observation("AAA", 11, 4, "AAA", "A#A")
        self.check("AAA", [a, b, c])
        self.check("AAA", [a, a, a, c, c])
        self.check("AAA", [a, c])
        self.check("AAA", [])

    def test_missing(self):
        self.check("TACG", [observation("TACG", 12, 0, "AAC", "I;!")])
        self.check("TACG", [observation("TACG", 5, 0, "AC", "!;", 1)])
        self.check(
            "TACG",
            [
                observation("TACG", 5, 0, "AC", "!;", 1),
                observation("TACG", 6, 2, "AA", "Ya", 2),
            ],
        )

    def test_generated(self):
        rng = Random(718104)
        for i in range(5000):
            n = rng.randrange(1, 55)
            s = "".join(rng.choices("ACGT", k=n))
            rows = []
            depth = 1 if i % 4 == 0 else rng.randrange(1, 14)
            for j in range(depth):
                lo = rng.randrange(n) if rng.random() < 0.25 else 0
                hi = rng.randrange(lo + 1, n + 1) if rng.random() < 0.25 else n
                rate = rng.choice([0, 0.01, 0.04, 0.5, 1.0])
                text = "".join(
                    rng.choice("ACGT") if rng.random() < rate else b for b in s[lo:hi]
                )
                q = "".join(chr(rng.randint(33, 126)) for _ in text)
                fid = j if i % 5 else rng.randrange(1, 6)
                shift = j if i % 6 else rng.randrange(-8, 8)
                rows.append(observation(s, fid, shift, text, q, lo, j % 2))
            self.check(s, rows)


if __name__ == "__main__":
    unittest.main()
