"""Check that restoring a minority call never displaces its R4 partner."""

import unittest

from test_context14 import F, L, R, S, T, base, pair
from final5 import resolve
from policy5 import prepare, review
from polish91 import _canon


def pairs(both):
    # Change every visible neighbor base. In the control the intact
    # alternative starts at the repeat, hiding only its left neighbor.
    change = str.maketrans("ACGT", "CGTA")
    left = L[-12:].translate(change) if both else ""
    right = F[:12].translate(change)
    return [
        pair(1, L + R + S + R + F),
        pair(2, left + R + T + R + right),
        pair(3, T[8:] + R + right),
    ]


class Minority(unittest.TestCase):
    def test_restore_or_review(self):
        target = _canon(T)
        for both, reason in [(True, "both_sides"), (False, "divergent")]:
            with self.subTest(reason=reason):
                original = base()
                prior, data = prepare(original, pairs(both))
                self.assertEqual(prior["chosen"]["spacer"], [target])
                v = data["restore"][S]
                self.assertEqual(v["sides"], [12 if both else 0, 12])
                self.assertEqual(v["ncontradict"], 2)
                self.assertEqual(review(v, data["neighborhoods"]), reason)

                out = resolve(original, prior, data)
                chosen = out["chosen"]
                expected = sorted([S, target]) if both else [target]
                self.assertEqual(chosen["spacer"], expected)
                self.assertEqual(
                    chosen["links"],
                    [dict(repeat=R, spacer=w, repeat_primary=1) for w in expected],
                )
                self.assertEqual(out["r4_map"], {S: target})
                self.assertEqual(chosen["spacer_map"], {} if both else {S: target})
                self.assertEqual(
                    out["minority"],
                    {S: dict(v, reason=reason, restored=int(both))},
                )

    def test_ambiguous_neighborhood(self):
        from review5 import check_restorations, reconcile

        original = base()
        rr = pairs(True)
        r4, data = prepare(original, rr)
        entry = resolve(original, r4, data)
        self.assertEqual(check_restorations(original, rr, entry), 1)
        self.assertEqual(reconcile(r4, entry)[0]["added"], S)
        rr[1] = pair(2, "N" * 12 + rr[1][1][12:])
        with self.assertRaisesRegex(ValueError, "unambiguous"):
            check_restorations(original, rr, entry)
