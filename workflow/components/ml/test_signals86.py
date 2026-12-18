"""Lightweight tests of the joint score interface."""

import unittest
from context82 import canon, rc
from signals86 import features, tiers, partition, predict, VERSION
import forest78


def case():
    r = canon("ATCCGTGGTGACATCCGGTATTGCC")
    t = canon("CCAGAGTGTGACATCCGGTATTGCC")
    s = canon("ATGGCCTTAGCCTTGCCAGTGTGACTTGC")
    q = canon("CCAGGATTAGCCGTATGTCAG")
    raw = [
        dict(
            family_repeat=r, spacer=rc(s), templates="2", full_pairs="1", origin="graph"
        ),
        dict(family_repeat=t, spacer=q),
    ]
    members = [
        dict(
            family_repeat=r,
            canonical_spacer=s,
            spacer_confidence="high",
            family_confidence="possible",
        )
    ]
    scores = dict(
        repeat=[dict(sequence=a, disagreement_risk="0.5") for a in (r, t)],
        spacer=[dict(sequence=s, disagreement_risk="0.2", error_risk="0.4")],
    )
    x = dict(
        limited=False, raw=raw, scores=scores, linked=dict(repeat=[r, t], spacer=[s])
    )
    pred = dict(cuts=[], rows=[], chosen=[s])
    return x, members, pred, [dict(repeat=rc(r), spacers=[rc(s)])]


class Signals(unittest.TestCase):
    def test_inventory(self):
        x, m, p, g = case()
        a, ls, alt = features(x, m, p, g)
        r, t = x["linked"]["repeat"]
        s = p["chosen"][0]
        self.assertEqual(ls, [(r, s, r)])
        self.assertEqual(alt, [])
        self.assertEqual(a["repeat"][t]["survival"], 0)
        self.assertEqual(a["repeat"][t]["st_types"], 1)
        self.assertEqual(a["spacer"][s]["joint"], 1)
        self.assertEqual(a["spacer"][s]["full_pairs"], 1)

    def test_coverage_invariant(self):
        x, m, p, g = case()
        original = features(x, m, p, g)
        x.update(truth="ignored", coverage=111, genome=1, used=1)
        x["raw"].reverse()
        self.assertEqual(original, features(x, m, p, g))
        for d in original[0].values():
            for record in d.values():
                self.assertTrue(
                    all(isinstance(v, (float, int)) for v in record.values())
                )

    def test_limited(self):
        x, m, p, g = case()
        with self.assertRaises(ValueError):
            features(dict(x, limited=True), m, p, g)

    def test_detached(self):
        x, m, p, g = case()
        with self.assertRaises(ValueError):
            features(x, m, dict(p, chosen=["AACG"]), g)

    def test_nonfinite(self):
        x, m, p, g = case()
        x["scores"]["spacer"][0]["error_risk"] = "nan"
        with self.assertRaises(ValueError):
            features(x, m, p, g)

    def test_empty(self):
        x, m, p, g = case()
        x["linked"] = dict(repeat=[], spacer=[])
        self.assertEqual(
            features(x, [], dict(p, chosen=[]), []),
            ({"repeat": {}, "spacer": {}}, [], []),
        )

    def test_thresholds(self):
        t = dict(preserve=0.15, balanced=0.4, precision=0.7)
        self.assertEqual(
            tiers((0.4, 0.2), t), dict(preserve=1, balanced=1, precision=0)
        )
        self.assertEqual(
            tiers((0.1, 0.15), t), dict(preserve=1, balanced=0, precision=0)
        )
        with self.assertRaises(ValueError):
            tiers((0.1, 0.15), dict(t, precision=0.1))

    def test_model(self):
        data, links, _ = features(*case())
        models = {}
        for k, sub in data.items():
            f = forest78.fit(list(sub.values()), [1] * len(sub), [1] * len(sub), seed=1)
            models[k] = dict(
                strict=f,
                broad=f,
                thresholds=dict(preserve=0, balanced=0.5, precision=0.9),
            )
        model = dict(version=VERSION, models=models)
        rows = predict(forest78, model, data)
        for k in data:
            self.assertEqual(partition(rows, "precision", k), set(data[k]))
        with self.assertRaises(ValueError):
            predict(forest78, dict(model, version="other"), data)


if __name__ == "__main__":
    unittest.main()
