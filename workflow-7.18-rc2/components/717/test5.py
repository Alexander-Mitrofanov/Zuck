"""Small contrasting paired fixtures for R5."""

import unittest
from test_context14 import R, L, F, S, T, B, G, pair, base
from test_policy3 import X
from polish91 import _canon, _rc
from final4 import correct as r4
from final5 import correct, decision
from geometry5 import double
from anchors3 import collect
from policy5 import review


def edge():
    # The original has no left neighbor. The terminal read ends after 10
    # characters and has no exact 9-mer over the visible changed site.
    return [
        pair(1, R + S + R + F),
        pair(2, L + R + X + R),
        pair(3, L[-14:] + R + X[:10]),
    ]


class Rules(unittest.TestCase):
    def test_terminal(self):
        rr = edge()
        # The alternate partial witness must be independent of the full
        # one. Use opposite ends so that the original joint rule defers.
        rr[1] = pair(2, X[2:] + R + F)
        # Expose the far end of the spacer independently.
        rr.append(pair(4, S[12:] + R + F[:22]))
        self.assertEqual(r4(base(), rr)["chosen"]["spacer"], [S])
        y = correct(base(), rr)
        self.assertEqual(y["chosen"]["spacer"], [_canon(X)], y["decisions"])
        self.assertEqual(y["decisions"][S]["reason"], "terminal")
        self.assertEqual(y["evidence"][S]["edge_at"], 1)
        self.assertEqual(y["chosen"]["links"], base(_canon(X))["links"])
        self.assertEqual(correct(base(), rr[:2])["chosen"]["spacer"], [S])
        swapped = [
            (str(j), _rc(y), p[::-1], _rc(x), q[::-1])
            for j, (_, x, q, y, p) in enumerate(rr[::-1])
        ]
        self.assertEqual(correct(base(), swapped)["chosen"], y["chosen"])
        self.assertEqual(
            correct(base(), rr + [pair(9, rr[2][3], rr[2][1])])["chosen"], y["chosen"]
        )
        self.assertEqual(
            correct(base(), rr + [pair(10, L[-19:] + R + S[:10])])["chosen"]["spacer"],
            [S],
        )

    def test_unchanged_tie(self):
        rr = [
            pair(1, L + R + S + R + F),
            pair(2, L[-19:] + R + T + R[:14], _rc(R[-11:] + T + R + F)),
        ]
        words, by, frames, _ = collect(base(), rr)
        self.assertTrue(double(S, R, by[S], frames, 1, [15]))
        self.assertEqual(correct(base(), rr)["chosen"]["spacer"], [S])

    def test_gates(self):
        safe = dict(
            ties=[],
            divergent=0,
            context=[3, 0],
            original_quality=40,
            quality=40,
            rest=2,
            shared=2,
            span=2,
            starts=2,
            merge=False,
            direct=False,
            total=0,
            mixed=0,
            full=0,
            clean=2,
            conflicts=0,
            edge_at=1,
            bridge_at=0,
        )
        self.assertEqual(decision(safe, 0), "terminal")
        self.assertEqual(decision(safe, 1), "heterogeneity")
        self.assertEqual(decision(dict(safe, merge=True), 0), "merge")
        self.assertEqual(decision(dict(safe, starts=1), 0), "same_start")
        self.assertEqual(decision(dict(safe, quality=28), 0), "quality")
        rare = dict(
            other=False,
            conflict=False,
            diff=[15],
            intact=1,
            shared=0,
            divergent=1,
            sides=[8, 9],
            ncontradict=2,
            nshared=0,
        )
        self.assertEqual(review(rare, 1), "both_sides")
        self.assertEqual(review(dict(rare, sides=[8, 0]), 1), "divergent")
        self.assertIsNone(review(dict(rare, conflict=True), 1))

    def test_distinct_pairs(self):
        rr = [
            pair(1, L + R + S + R + F),
            pair(2, B + R + T[:24]),
            pair(3, T[8:] + R + G),
        ]
        self.assertEqual(correct(base(), rr)["chosen"]["spacer"], [S])
