import unittest
from test_context14 import R, L, F, S, T, B, G, pair, base
from test_policy3 import X, reads
from polish91 import _canon, _rc
from final4 import correct
from policy3 import correct as previous


class New(unittest.TestCase):
    def test_overlap(self):
        rr = [
            pair(1, L + R + S + R + F, _rc(L[-21:] + R + X[:20])),
            pair(2, L[-19:] + R + X[:24]),
        ]
        self.assertEqual(previous(base(), rr)["chosen"]["spacer"], [S])
        y = correct(base(), rr)
        self.assertEqual(y["chosen"]["spacer"], [_canon(X)])
        self.assertEqual(y["decisions"][S]["reason"], "overlap")
        swapped = [
            (str(j), _rc(y), p[::-1], _rc(x), q[::-1])
            for j, (_, x, q, y, p) in enumerate(rr[::-1])
        ]
        self.assertEqual(correct(base(), swapped)["chosen"], y["chosen"])
        for bad in (
            rr[:1],
            rr + [pair(3, L[-14:] + R + S[:15])],
            [pair(1, rr[0][1], B + R + X[:20]), rr[1]],
        ):
            self.assertEqual(correct(base(), bad)["chosen"]["spacer"], [S])

    def test_other_decisions(self):
        self.assertEqual(correct(base(), reads())["chosen"]["spacer"], [_canon(X)])
        rr = [
            reads()[0],
            pair(2, B + R + T + R + G),
            pair(3, T[7:] + R + G),
            pair(4, T[9:] + R + G),
        ]
        y = correct(base(), rr)
        self.assertIn(S, y["restoration_review"])
        self.assertEqual(y["chosen"]["spacer"], [_canon(T)])
