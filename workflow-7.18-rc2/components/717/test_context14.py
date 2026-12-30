"""Paired-fragment microcases. Only standard library and the frozen caller."""

from random import Random
import unittest
from polish91 import _rc, _canon
from context14 import collect, correct


def random_word(seed, n=32):
    return _canon("".join(Random(seed).choices("ACGT", k=n)))


R = random_word(1001)
S = random_word(1002)
T = S[:15] + ("A" if S[15] != "A" else "C") + S[16:]
L = random_word(1003)
F = random_word(1004)
G = random_word(1005)
B = random_word(1006)


def base(s=S):
    return dict(
        repeat=[R],
        spacer=[s],
        links=[dict(repeat=R, spacer=s, repeat_primary=1)],
        spacer_map={},
    )


def pair(j, x, y=None):
    if y is None:
        y = random_word(j + 300)
    return (str(j), x, "I" * len(x), y, "I" * len(y))


def fixture(alt=F):
    return [
        pair(1, L + R + S + R + F),
        pair(2, L[-19:] + R + T[:24]),
        pair(3, T[8:] + R + alt),
    ]


class Local(unittest.TestCase):
    def test_isolate(self):
        reads = fixture()
        old, meta = collect(base(), reads)
        self.assertEqual(old["chosen"]["spacer"], [S])
        self.assertEqual(old["decisions"][S]["reason"], "defer")
        self.assertEqual(meta[S]["shared"], 2)
        new = correct(base(), reads)["chosen"]
        self.assertEqual(new["spacer"], [_canon(T)])
        self.assertEqual(
            new["links"], [dict(repeat=R, spacer=_canon(T), repeat_primary=1)]
        )
        self.assertEqual(new["spacer_map"], {S: _canon(T)})
        # Identical observations also fit two genuine alleles. Record the displaced call.
        self.assertIn(S, new["spacer_map"])

    def test_controls(self):
        a, b, c = fixture()
        self.assertEqual(
            correct(base(), [a, b, pair(5, b[3], b[1])])["chosen"]["spacer"], [S]
        )
        self.assertEqual(
            correct(base(), [a, b, c, pair(4, S[9:] + R + F)])["chosen"]["spacer"], [S]
        )
        self.assertEqual(
            correct(base(), [a, b, pair(3, c[1], a[1])])["chosen"]["spacer"], [S]
        )
        self.assertEqual(
            correct(base(), [a, pair(2, R + T[:24]), pair(3, T[8:] + R)])["chosen"][
                "spacer"
            ],
            [S],
        )
        self.assertEqual(
            correct(
                base(),
                [a, pair(2, L[-18:] + R + T[:24]), pair(3, L[-18:] + R + T[:24])],
            )["chosen"]["spacer"],
            [S],
        )
        self.assertEqual(
            correct(base(), [a, pair(2, L[-18:] + R + S[:24]), pair(3, S[8:] + R + F)])[
                "chosen"
            ]["spacer"],
            [S],
        )

    def test_distinct_variant(self):
        reads = [fixture()[0], pair(2, B + R + T + R + G), pair(3, T[7:] + R + G)]
        old, meta = collect(base(), reads)
        self.assertEqual(old["chosen"]["spacer"], [_canon(T)])
        self.assertEqual(meta[S]["divergent"], 2)
        self.assertEqual(correct(base(), reads)["chosen"]["spacer"], [S])

    def test_ownership(self):
        for other in (S, _canon(T)):
            z = base()
            z["links"].append(dict(repeat=G, spacer=other, repeat_primary=0))
            z["spacer"] = sorted({S, other})
            self.assertFalse(correct(z, fixture())["chosen"]["spacer_map"])

    def test_presentations(self):
        obs = fixture()
        alt = [
            (str(j), _rc(y), p[::-1], _rc(x), q[::-1])
            for j, (_, x, q, y, p) in enumerate(reversed(obs))
        ]
        self.assertEqual(correct(base(), alt)["chosen"], correct(base(), obs)["chosen"])

    def test_owner_and_discordance(self):
        a, b, c = fixture()
        self.assertEqual(correct(base(), fixture(G))["chosen"]["spacer"], [S])
        # The same adjacent word across an unrelated intervening segment is insufficient.
        bad = [a, pair(2, L[-19:] + G + T[:24]), pair(3, T[8:] + R)]
        self.assertEqual(collect(base(), bad)[1][S]["shared"], 0)
        self.assertEqual(correct(base(), bad)["chosen"]["spacer"], [S])
        inv = [pair(j, x.replace(R, _rc(R))) for j, (_, x, *_) in enumerate(fixture())]
        self.assertEqual(correct(base(), inv)["chosen"]["spacer"], [_canon(T)])
        with self.assertRaises(ValueError):
            collect(base(), iter([a, b, c]))
