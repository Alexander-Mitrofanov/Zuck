"""Short-string counterexamples for boundary votes. No archive access."""

from random import Random
import unittest
from polish91 import _canon, _rc
from branch19 import anchors, contexts, detail, junctions, evidence, K, span_stats
from rank19 import entries, decide, select


def example():
    rng = Random(71901)
    center = _canon("".join(rng.choices("ACGT", k=K)))
    left, right = "ACTG", "GTA"
    repeated = left + center + right
    rows = []
    for i, c in enumerate("ACGT" * 4):
        word = c + "".join(rng.choices("ACGT", k=27)) + c
        x = c + repeated + word + repeated + c
        at = [len(left) + 1, len(left) + len(repeated) + len(word) + 1]
        idx = 0
        if i % 2:
            x = _rc(x)
            at = [len(x) - K - p for p in reversed(at)]
            idx = 1
        rows.append("\t".join([str(i + 1), "2", x, *[f"{idx},{j}" for j in at]]))
    return center, left, right, repeated, rows


class BranchSignals(unittest.TestCase):
    def test_exact(self):
        w, left, right, t, lines = example()
        hits, tandem = contexts([w], lines)
        self.assertEqual(len(hits[w]), 32)
        self.assertEqual(len(tandem[w]), 16)
        a = left[::-1]
        self.assertIn(a, junctions([u for f, u, v in hits[w]]))
        v = detail(hits[w], tandem[w], a, right, False)
        self.assertEqual(
            (v["unique"], v["spanning"], v["min_choices"], v["copies"]), (16, 16, 4, 32)
        )
        self.assertEqual(v["min_fraction"], 0.75)
        self.assertEqual(v["both"], 0)
        self.assertIsNone(detail(hits[w], tandem[w], a[:-1], right, False))
        x = detail(hits[w], tandem[w], a + "A", right, True)
        self.assertEqual(x["max_conflict"], 24)
        self.assertEqual(x["min_retention"], 0.25)

    def test_novel(self):
        w, left, right, t, lines = example()
        pairs, notes = evidence({}, {}, [w], lines)
        gold = _canon(t)
        self.assertIn(gold, pairs)
        self.assertEqual(notes["double"], 16)
        rows = entries({}, {}, set(), pairs)
        scores = {r: float(r == gold) for r in rows}
        rule = dict(cut=0.75, words=3)
        owners, raw, conf = select({}, {}, rows, scores, rule)
        self.assertEqual(owners, [gold])
        self.assertEqual(raw[gold]["words"], 16)
        self.assertEqual(conf[gold], 1)
        self.assertFalse(decide(rows[gold], 1, dict(rule, old=True)))

    def test_both_strands(self):
        w, left, right, t, lines = example()
        a, b = contexts([w], lines)
        u, v = contexts([w], lines[::-1])
        self.assertEqual(
            detail(a[w], b[w], left[::-1], right, True),
            detail(u[w], v[w], left[::-1], right, True),
        )
        self.assertEqual(
            anchors([f"1\t2\t0\t{t}\tX\t0\t0"])[0],
            anchors([f"1\t2\t0\t{_rc(t)}\tX\t0\t0"])[0],
        )

    def test_empty(self):
        self.assertEqual(anchors([])[0], [])
        self.assertEqual(evidence({}, {}, [], [])[0], {})
        self.assertEqual(entries({}, {}, set(), {}), {})
        self.assertEqual(select({}, {}, {}, {}, dict(cut=0.4)), ([], {}, {}))

    def test_conflict(self):
        w, left, right, t, lines = example()
        with self.assertRaisesRegex(ValueError, "Inconsistent seed"):
            contexts(["A" * 19], lines)
        mid = right + "C" * 22 + left
        x = span_stats(
            [(1, "", mid, ""), (2, "A", mid, ""), (3, left[::-1], mid, right)],
            left[::-1],
            right,
        )
        self.assertEqual((x["pairs"], x["spanning"], x["words"]), (2, 1, 1))

    def test_legacy_protection(self):
        w, left, right, t, lines = example()
        r = _canon(t)
        v = dict(pairs=5, words=4, ends=3, both=2, diverse=4, letters=3)
        features = entries({r: v}, {r: 0.94}, {r}, {})
        rule = dict(cut=0.8, protect=0.9, weight=0)
        picked, data, ranked = select({r: v}, {r: 0.94}, features, {r: 0.02}, rule)
        self.assertEqual((picked, data, ranked), ([r], {r: v}, {r: 0.94}))
        self.assertFalse(decide(features[r], 0.02, dict(cut=0.8)))


if __name__ == "__main__":
    unittest.main()
