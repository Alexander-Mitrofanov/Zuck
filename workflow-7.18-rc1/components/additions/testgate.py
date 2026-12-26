"""First-scan screen checks. No fit or archived input is required."""

import unittest
from gate18 import allow, screened, family_features


def value():
    return dict(
        length=23,
        pairs=6,
        words=4,
        score=0.7,
        letters=2,
        ends=3,
        both=2,
        common=32,
        mean=31.5,
        diverse=2,
        left=3,
        right=4,
        before=2,
        after=3,
        first=2,
        last=3,
        left_max=0.5,
        right_max=0.75,
    )


class Decision(unittest.TestCase):
    def test_policy(self):
        v = family_features(value())
        self.assertTrue(allow(v, dict(kind="none")))
        self.assertFalse(allow(v, dict(kind="count", n=7)))
        self.assertTrue(allow(v, dict(kind="score", p=0.7)))
        self.assertFalse(allow(v, dict(kind="joint", p=0.71, d=3)))
        self.assertTrue(allow(v, dict(kind="joint", p=0.72, d=2)))
        self.assertTrue(allow(v, dict(kind="length", p=0.71, d=3, length=23)))
        self.assertTrue(allow(v, dict(kind="many", p=0.71, d=3, n=4)))
        self.assertTrue(allow(v, dict(kind="ends", p=0.71, d=3, both=2)))
        self.assertFalse(allow(v, dict(kind="varied", p=0.71, d=3, fraction=0.7)))

    def test_protection(self):
        x = family_features(value())
        for name in ["cost", "model"]:
            self.assertTrue(allow(x, dict(kind=name, p=0.9, protect=0.7), 0.1))
            self.assertTrue(allow(x, dict(kind=name, p=0.1), 0.1))
            self.assertFalse(allow(x, dict(kind=name, p=0.2), 0.1))
            with self.assertRaises(ValueError):
                allow(x, dict(kind=name, p=0.2))

    def test_fields(self):
        v = value()
        self.assertEqual(
            family_features(v), family_features(dict(v, target=1, truth=0))
        )
        with self.assertRaises(ValueError):
            family_features(dict(v, pairs=1))

    def test_order(self):
        scores = {"A": 0.3, "B": 0.7, "C": 0.9}
        raw = {k: value() for k in scores}
        cfg = dict(rule=dict(kind="score", p=0.7))
        selected, record = screened(list(scores), scores, raw, cfg, None)
        self.assertEqual(selected, ["B", "C"])
        self.assertEqual(len(record), 3)
        self.assertFalse(record["A"]["kept"])
        self.assertEqual(record["A"]["score"], 0.3)
        with self.assertRaises(ValueError):
            screened(list(scores), scores, raw, cfg, {"wrong": 1})


if __name__ == "__main__":
    unittest.main()
