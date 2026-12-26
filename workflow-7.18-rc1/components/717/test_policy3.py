"""Small deterministic paired-string isolates and ambiguity controls."""

import unittest
from unittest.mock import patch
from test_context14 import R, S, T, L, F, B, G, base, pair
from polish91 import _canon, _rc
from context14 import collect as joint
from witness14 import correct as r2
from policy3 import correct, veto, resolve
from anchors3 import extend

X = S[:5] + ("A" if S[5] != "A" else "C") + S[6:]


def reads():
    return [
        pair(1, L + R + S + R + F),
        pair(2, L[-20:] + R + X[:22]),
        pair(3, L[-15:] + R + X[:9]),
    ]


class Tests(unittest.TestCase):
    def test_short_resolves_tie(self):
        rr = reads()
        self.assertEqual(joint(base(), rr)[0]["chosen"]["spacer"], [S])
        self.assertEqual(r2(base(), rr)["chosen"]["spacer"], [S])
        out = correct(base(), rr)
        self.assertEqual(out["chosen"]["spacer"], [_canon(X)])
        self.assertEqual(out["evidence"][S]["short"], 9)
        self.assertEqual(out["evidence"][S]["added"], 1)
        self.assertEqual(out["chosen"]["spacer_map"], {S: _canon(X)})
        self.assertEqual(out["decisions"][S]["reason"], "neighbor")
        self.assertEqual(out["chosen"]["links"], base(_canon(X))["links"])
        for n in (1, 2):
            row = dict(out["evidence"][S], mixed=n)
            self.assertEqual(veto(row), "mixture" if n == 2 else None)
        for k in ("widespread", "replicated_minority", "ties", "divergent"):
            self.assertTrue(veto(dict(out["evidence"][S], **{k: 1})))
        self.assertEqual(veto(dict(out["evidence"][S], aq=30)), "quality")

    def test_votes(self):
        a, b, c = reads()
        for rr in [
            [a, b],
            [a, b, pair(4, b[3], b[1])],
            [a, b, pair(5, L[-20:] + R + X[:9])],
            [a, b, pair(6, B + R + X[:9])],
            [a, b, c, pair(7, L[-16:] + R + S[:8])],
            [a, b, pair(9, c[1], L[-22:] + R + S[:9])],
        ]:
            self.assertEqual(correct(base(), rr)["chosen"]["spacer"], [S])
        with self.assertRaises(ValueError):
            correct(base(), iter([a, b, c]))

    def test_invariance(self):
        rr = reads()
        for rev in (True, False):
            alt = [
                (str(j), _rc(y), p[::-1], _rc(x), q[::-1])
                for j, (_, x, q, y, p) in enumerate(reversed(rr))
            ]
            if rev:
                alt = [pair(j, x.replace(R, _rc(R))) for j, (_, x, *_) in enumerate(rr)]
            self.assertEqual(
                correct(base(), alt)["chosen"], correct(base(), rr)["chosen"]
            )

    def test_distinct_alleles(self):
        rr = [
            reads()[0],
            pair(2, B + R + T + R + G),
            pair(3, T[7:] + R + G),
            pair(4, T[9:] + R + G),
        ]
        self.assertEqual(joint(base(), rr)[0]["chosen"]["spacer"], [_canon(T)])
        z = correct(base(), rr)
        self.assertEqual(z["chosen"]["spacer"], sorted([S, _canon(T)]))
        self.assertEqual(set(z["retained"]), {S})
        self.assertEqual(len(z["chosen"]["links"]), 2)
        self.assertEqual(z["chosen"]["spacer_map"], {})

    def test_unequal_lengths(self):
        probe = F[:12]
        seq = S[-7:] + R + probe
        frames = {0: {(seq, "I" * len(seq))}}
        for other in [(1, R, R, S[2:]), (0, _rc(R), R, _rc(S[2:]))]:
            index = {probe: {(1, R, R, S)}}
            with patch("anchors3.anchors", return_value=index):
                self.assertEqual(len(extend([], {S: set()}, frames)[S]), 1)
                index.setdefault(probe if other[0] else _rc(probe), set()).add(other)
                self.assertFalse(extend([], {S: set(), other[-1]: set()}, frames))

    def test_collision(self):
        a = base()
        a["links"].append(dict(repeat=G, spacer=B, repeat_primary=0))
        a["spacer"] = sorted([B, S])
        v = correct(base(), reads())["evidence"][S]
        j = {"chosen": {"spacer_map": {}}}
        z = resolve(a, j, {S: v, B: dict(v, owner=G)}, {})
        self.assertEqual(z["chosen"]["spacer"], a["spacer"])
        self.assertEqual({d["reason"] for d in z["decisions"].values()}, {"collision"})
