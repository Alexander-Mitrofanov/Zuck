"""Offline checks for the experimental two-pass path."""

from pathlib import Path
from random import Random
import tempfile
import unittest
from polish91 import _canon, _rc
from segments15 import Piece, Obs
from fastdetect17 import eligible, select, apart, near, discover, native
from fastfeatures17 import choose, extract, fragments, joins
from runrapid import score, choose as accepted

BASE = Path(__file__).resolve().parent


def word(seed, n=30):
    return _canon("".join(Random(seed).choices("ACGT", k=n)))


R = word(17, 29)
S = word(19)
T = word(20)
INFO = dict(
    pairs=6,
    words=5,
    ends=3,
    both=3,
    letters=3,
    diverse=4,
    length=len(R),
    left_max=0.4,
    right_max=0.4,
)


def record(pid, word_id, seq, locations):
    return "\t".join([str(pid), str(word_id), seq, "I" * len(seq), *locations])


def observation(fid, s):
    p = Piece(fid, 0, False, s, "I" * len(s), 0, len(s), 20, 0)
    return Obs(p, 0, 0, s, p.q, True, 0, ("", ""))


class Unit(unittest.TestCase):
    def test_fragment_support(self):
        rows = [observation(1, S), observation(1, S), observation(2, S)]
        want, x = choose(S, rows)
        self.assertEqual((want, x["mincov"], x["margin"]), (S, 2, 2))

    def test_opposed_mates(self):
        copy = ("A" if S[0] != "A" else "C") + S[1:]
        want, x = choose(S, [observation(1, S), observation(1, copy)])
        self.assertEqual((want, x["uncovered"], x["conflict"]), (S, 1, 1))

    def test_flipped(self):
        raw = R + S + R
        lines = [
            record(1, 1, raw, ["0,0,0", "0,59,0"]),
            record(2, 2, _rc(raw), ["1,0,0", "1,59,0"]),
        ]
        obs, m = fragments([R], [R], lines)
        self.assertEqual([x.text for x in obs[R][0]], [S, S])
        self.assertEqual(len(m), 2)
        calls = extract([R], [R], lines, {R: INFO})
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["word"], S)
        self.assertEqual(calls[0]["f"]["intact"], 1)
        self.assertEqual(calls[0]["f"]["full"], 2)

    def test_ignore_unselected(self):
        d, _ = fragments([R], [], [record(1, 1, R + S + R, ["0,0,0", "0,59,0"])])
        self.assertFalse(d)

    def test_invalid_span(self):
        with self.assertRaises(ValueError):
            fragments([R], [R], [record(1, 1, R, ["0,-25,0"])])

    def test_overlap(self):
        a, b = S[:23], S[9:]
        pieces = [
            Piece(i, 0, False, w, "I" * len(w), 0, len(w), 20, 0)
            for i, w in enumerate([a, b, a])
        ]
        self.assertTrue(S in joins([pieces[0]], [pieces[1]]))
        self.assertFalse(joins([pieces[0]], [pieces[1]._replace(fid=0)]))

    def test_end_diversity(self):
        self.assertEqual(apart([S, S[:-1] + "G", T]), 2)
        self.assertTrue(near(R, "AC" + R))
        self.assertTrue(near(R, _rc(R) + "AC"))
        self.assertFalse(near(R, T))
        self.assertTrue(eligible(INFO))
        self.assertFalse(eligible(dict(INFO, diverse=1)))
        self.assertEqual(select({R: INFO}), [R])

    def test_model(self):
        model = dict(
            format="zuck78-fp-forest-v1", fields=["v"], trees=[[0, 2, 0.75, 0.25], 0.5]
        )
        self.assertEqual(score(model, dict(v=2)), 0.375)
        self.assertEqual(score(model, dict(v=3)), 0.625)
        with self.assertRaises(ValueError):
            score(model, dict(v=float("nan")))
        rows = [dict(f={"mincov": z}, word=S) for z in [0, 1]]
        self.assertEqual(
            accepted(rows, [0.5, 0.9], {"cutoff": 0.5, "require_coverage": True}), [1]
        )

    def test_no_candidates(self):
        self.assertEqual(extract([], [], [], {}), [])
        self.assertEqual(accepted([], [], {"cutoff": 0.5}), [])


class Native(unittest.TestCase):
    def test_order_dedup_empty(self):
        rows = [(R + word(i + 200) + R, word(i + 300, 88)) for i in range(10)]
        x, y = rows[0]
        rows.extend([(x, y), (_rc(y), _rc(x))])
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            mate = [folder / "a", folder / "b"]
            for i, path in enumerate(mate):
                with path.open("x") as f:
                    for m, pair in enumerate(rows):
                        print(
                            f"@p{m}/{i + 1}",
                            pair[i],
                            "+",
                            "I" * len(pair[i]),
                            sep="\n",
                            file=f,
                        )
            binary = BASE / "rapid17"
            self.assertEqual(discover(binary, mate)[:2], (12, 10))
            self.assertEqual(native(binary, mate, [R])[:2], (12, 10))
            self.assertEqual(native(binary, mate, []), (12, 0, []))
            with self.assertRaises(ValueError):
                native(binary, mate[::-1])


if __name__ == "__main__":
    unittest.main()
