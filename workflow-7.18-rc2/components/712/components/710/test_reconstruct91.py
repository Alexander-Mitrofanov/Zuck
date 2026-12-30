import unittest
from reconstruct91 import stable_trims, extend, context
from test_polish91 import R, S, read, case, P
from polish91 import _canon, polish
from zuck710 import resolve


def fixture():
    r = "A" + R
    words = ["x", "y", "z", "w"]
    cuts = {
        k: dict(
            repeat=k,
            proposed=R,
            left=-int(k == r),
            right=0,
            left_stable=1,
            right_stable=1,
            left_contexts=12,
            right_contexts=12,
        )
        for k in (r, R)
    }
    return dict(
        primary=dict(repeat=[R, r], spacer=words + [S]),
        cuts=cuts,
        links=[[R, s] for s in words] + [[r, S]],
    )


class Boundaries(unittest.TestCase):
    def test_correct_edge(self):
        data = fixture()
        changes = stable_trims(data)
        self.assertEqual(changes, {"A" + R: R})
        for reverse in [False, True]:
            self.assertEqual(
                extend(data, changes, [read(1, S + "A", 1, reverse=reverse)]),
                {S: _canon(S + "A")},
            )
        self.assertFalse(extend(data, changes, []))

    def test_ambiguous_evidence(self):
        data = fixture()
        data["links"].append([R, S])
        self.assertFalse(extend(data, stable_trims(data), [read(1, S + "A", 1)]))
        data["cuts"][R]["left_stable"] = 0
        self.assertFalse(stable_trims(data))
        with self.assertRaises(ValueError):
            context(dict(data, links=[]))

    def test_ownership(self):
        data = fixture()
        ev = dict(
            trims=stable_trims(data),
            extensions={S: S + "A"},
            edits={},
            repeat_evidence=[],
        )
        out = resolve(data, ev)
        self.assertEqual(out["repeat"], [R])
        self.assertIn(S + "A", out["spacer"])
        self.assertTrue(all(v["repeat"] == R for v in out["links"]))
        ev["edits"] = {S: dict(proposal=P, merge=0, accept=1)}
        self.assertIn(S, resolve(data, ev)["spacer"])
        self.assertIn(P, resolve(data, ev, "substitutions")["spacer"])

    def test_consensus(self):
        data = dict(primary=dict(repeat=[R], spacer=[S]), links=[[R, S]])
        ev = dict(
            trims={},
            extensions={},
            edits=polish({S}, {S: {R}}, case()),
            repeat_evidence=[],
        )
        self.assertEqual(resolve(data, ev)["spacer"], [P])
        self.assertEqual(resolve(data, ev, "boundaries")["spacer"], [S])
