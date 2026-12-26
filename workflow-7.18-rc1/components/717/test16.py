"""Preservation and stress cases for the incremental caller."""

from copy import deepcopy
import unittest
from test_context14 import R, S, T, F, L, G, random_word, pair
from test15 import sample
from polish91 import _canon, _rc
from base16 import make, edges, export_views, isolated, paired_length
from evidence16 import evidence, length_context, gap_pairs
from propose16 import near, terminal
from policy16 import refine


def length_fixture(n=3):
    relatives = {}
    seen = {}
    for i in range(n):
        t = random_word(124000 + i)
        s = _canon(t[:14] + t[15:])
        relatives[s] = t
        seen[s] = dict(owner=R, short=1, usual=0, other=0)
        seen[t] = dict(owner=R, short=0, usual=2, other=0)
    w = make([R], {(R, s) for s in seen})
    return (
        dict(chosen=w, retain=w, changes=[]),
        dict(presence=seen, candidates=[], mode=[100, 100]),
        relatives,
    )


class Revision(unittest.TestCase):
    def test_modal_length_by_mate(self):
        rr = [
            pair(i, "A" * (100 - int(i < 3)), "G" * (105 - int(i % 2)))
            for i in range(10)
        ]
        self.assertEqual(length_context(rr), [100, None])
        self.assertEqual(length_context([]), [None, None])

    def test_unique(self):
        x, obs, targets = length_fixture()
        self.assertEqual(gap_pairs(x["chosen"]["links"]), targets)
        self.assertTrue(paired_length(x["chosen"], obs)[1]["enriched"])
        got = refine(x, [], {}, obs)
        self.assertEqual(set(got["chosen"]["spacer"]), set(targets.values()))
        self.assertEqual(got["retain"], x["chosen"])
        self.assertEqual(len(got["changes"]), 3)

    def test_abstain(self):
        x, obs, pairs = length_fixture(2)
        self.assertEqual(refine(x, [], {}, obs)["changes"], [])
        x, obs, pairs = length_fixture()
        s = next(iter(pairs))
        for field in ("short", "usual", "other"):
            v = deepcopy(obs)
            v["presence"][s][field] += 1
            self.assertEqual(refine(x, [], {}, v)["chosen"], x["chosen"])

    def test_repeated_length_variants(self):
        x, obs, targets = length_fixture(6)
        for s in list(targets)[:3]:
            obs["presence"][s]["usual"] = 3
        self.assertFalse(paired_length(x["chosen"], obs)[1]["enriched"])
        self.assertEqual(refine(x, [], {}, obs)["changes"], [])

    def test_wrong_owner(self):
        x, obs, pairs = length_fixture()
        s = next(iter(pairs))
        obs["presence"][s]["owner"] = F
        self.assertEqual(refine(x, [], {}, obs)["changes"], [])
        w = make([R, F], edges(x["chosen"]) | {(F, s)})
        self.assertNotIn(s, gap_pairs(w["links"]))

    def test_unknown_alternative(self):
        x, obs, pairs = length_fixture()
        s = next(iter(pairs))
        e = dict(action="withhold", word=s, owner=R, alternative=L, reason="short_only")
        with self.assertRaises(ValueError):
            export_views(x, [e])
        with self.assertRaises(ValueError):
            export_views(x, [dict(e, alternative=pairs[s])] * 2)
        x["changes"] = [dict(action="withhold", alternative=s)]
        with self.assertRaises(ValueError):
            export_views(x, [dict(e, alternative=pairs[s])])

    def test_reverse_deletion(self):
        s = _canon(_rc(S)[:12] + _rc(S)[13:])
        self.assertEqual(gap_pairs(make([R], [(R, s), (R, S)])["links"]), {s: S})

    def test_conflicting_extensions(self):
        t = _canon(T)
        self.assertFalse(isolated([t], [S]))
        self.assertFalse(isolated([t, S], []))
        self.assertEqual(isolated([t], [G]), {t})

    def test_contested_position(self):
        v = dict(
            ind=1, d=1, dupes=1, conflicts=0, intact=1, other=3, shared=0, divergent=3
        )
        self.assertEqual(near(v, 0.51, True, 0.25), "other_context")
        for key in ["conflicts", "shared", "dupes"]:
            self.assertFalse(near(dict(v, **{key: 2}), 0.51, True, 0.25))
        self.assertFalse(near(v, 0.51, False, 0.25))
        self.assertFalse(near(v, 0.01, True, 0.25))

    def test_phasing(self):
        v = dict(ind=2, d=2, dupes=1, conflicts=0, clean=1, mixture=1, margin=-3)
        self.assertEqual(near(v, 0.4, True, 0.25), "phased")
        for key in ["ind", "mixture", "clean"]:
            self.assertFalse(near(dict(v, **{key: 0}), 0.4, True, 0.25))
        self.assertFalse(near(dict(v, dupes=3), 0.4, True, 0.25))

    def test_terminal(self):
        v = dict(
            d=9,
            close=0,
            starts=2,
            gap=0,
            margin=1,
            mincov=1,
            weak=6,
            consensus=0,
            cut=4,
            normal=1,
            join=0,
        )
        self.assertEqual(terminal(v), "terminal_repeat")
        for key, n in [
            ("d", 2),
            ("close", 1),
            ("starts", 1),
            ("margin", 0),
            ("normal", 0),
            ("gap", 1),
            ("cut", 3),
        ]:
            self.assertFalse(terminal(dict(v, **{key: n})))

    def test_no_duplicate_evidence(self):
        a = pair(1, R + S + R[:5])
        b = pair(2, _rc(a[3]), _rc(a[1]))
        z = evidence([a, b], sample(), [])
        self.assertNotIn(S, {v["seq"] for v in z["candidates"]})

    def test_empty(self):
        v = make([], [])
        x = dict(chosen=v, retain=v, changes=[])
        self.assertEqual(refine(x, [], {}, evidence([], v, [])), x)


if __name__ == "__main__":
    unittest.main()
