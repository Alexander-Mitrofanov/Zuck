"""Cross-check repeated, missing, overlapping and conflicting neighbor observations."""

from random import Random
import unittest
from segments15 import Piece, Obs
from dense18 import pack, MASK, same_pair, contacts, paired_hit
from features15 import context, paired


def make(seed, n, left=0):
    rng = Random(seed)

    def word(n):
        return "".join(rng.choices("ACGT", k=n))

    q = word(12)
    group = ["", q, q[1:] + q[0], word(12), word(12), q[:-1] + "G", "C" + q[1:]]
    rows = []
    for i in range(n):
        fid = rng.randrange(left + 1, left + 1 + max(2, n // 2))
        seq = word(150)
        contexts = tuple(
            rng.choice(group) if rng.random() < 0.8 else word(12) for _ in range(2)
        )
        x = Piece(
            fid,
            rng.randrange(2),
            bool(rng.getrandbits(1)),
            seq,
            "I" * 150,
            20,
            50,
            12,
            0,
        )
        rows.append(
            Obs(x, rng.randint(-48, 90), 0, x.text, "I" * 30, True, 0, contexts)
        )
    return rows


class Counts(unittest.TestCase):
    def test_bases(self):
        w = "AGACTCAGGGTT"
        for j in range(12):
            for u in "ATGC":
                other = w[:j] + u + w[j + 1 :]
                d = pack(w) ^ pack(other)
                self.assertEqual(((d | (d >> 1)) & MASK).bit_count(), int(w[j] != u))
        with self.assertRaises(ValueError):
            pack("N" * 12)

    def test_placements(self):
        for i in range(140):
            x = make(i, i % 60)
            y = make(i + 100, i % 40, i % 5)
            for a, b in [(x, y), (y, x), (x, x)]:
                self.assertEqual(context(a, b), contacts(a, b))
            self.assertEqual(paired(x, [1, 7]), paired_hit(x, [1, 7]))
            self.assertEqual(
                same_pair(x),
                any(
                    a.fid == b.fid and a.frag.mate != b.frag.mate for a in x for b in x
                ),
            )

    def test_exchange(self):
        x = make(81121, 20)
        a = x[0]._replace(start=10, frag=x[0].frag._replace(rev=False, mate=0))
        b = a._replace(frag=a.frag._replace(rev=True, mate=1))
        rows = [a] * 12 + [b]
        self.assertTrue(paired_hit(rows, [0, 3]))
        self.assertTrue(same_pair(rows))
        self.assertFalse(same_pair([a] * 10))
        self.assertEqual(context(rows, rows), contacts(rows, rows))
        self.assertEqual(contacts(rows, rows), (0, 0, 0))


if __name__ == "__main__":
    unittest.main()
