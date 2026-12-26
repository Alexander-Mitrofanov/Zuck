"""Audit of the research command with small known probability trees."""

import unittest
from runcontext import validate, linkscores, revise, detail
from runfast import accept


def forest():
    return dict(
        format="zuck78-fp-forest-v1", fields=["z"], trees=[[0, 0.5, 0.25, 0.75]]
    )


def base():
    return dict(owners=None, adjust=0, model="legacy", blend=0, cut=0.45), dict(
        owner=None, link=None
    )


class Policy(unittest.TestCase):
    def test_scoring(self):
        c, m = base()
        self.assertFalse(validate(c, m))
        rows = [dict(f={"z": q}, owner="A", word="X") for q in (0, 1)]
        orig = {"link": forest()}
        self.assertEqual(linkscores(rows, {}, orig, c, m), ([0.75, 0.25], [0.75, 0.25]))
        c.update(model="plain", blend=0.5)
        m["link"] = dict(forest(), fields=["old_interval"])
        self.assertFalse(validate(c, m))
        _, p = linkscores(rows, {}, orig, c, m)
        self.assertEqual(p, [0.5, 0.5])
        self.assertEqual(accept(rows, p, dict(owner=True, cutoff=0.5)), [0, 1])
        self.assertEqual(accept(rows, p, dict(owner=True, cutoff=0.51)), [])

    def test_invalid(self):
        c, m = base()
        for bad in [
            dict(owners={}),
            dict(blend=0.5),
            dict(model="other"),
            dict(cut=-1),
            dict(adjust=2),
        ]:
            with self.assertRaises(ValueError):
                validate(dict(c, **bad), m)
        with self.assertRaises(ValueError):
            validate(c, dict(m, link=forest()))

    def test_revision(self):
        c, m = base()
        data = {
            "A": dict(z=1, screened=1, prior=0.95),
            "C": dict(z=0, screened=0, prior=0.1),
        }
        orig = {"A": 0.95, "C": 0.1}
        raw = {"A": dict(words=2), "C": dict(words=3)}
        self.assertEqual(
            revise(raw, orig, ["A"], data, c, m), (["A"], raw, {"A": 0.95}, {})
        )
        c["owners"] = dict(model="paired", rule=dict(cut=0.6, protect=0.9, rescue=0.05))
        m["owner"] = forest()
        self.assertTrue(validate(c, m))
        self.assertEqual(
            revise(raw, orig, ["A"], data, c, m)[2], {"A": 0.95, "C": 0.75}
        )
        self.assertEqual(
            revise(raw, orig, ["A"], data, dict(c, adjust=1), m)[2],
            {"A": 0.4, "C": 0.75},
        )

    def test_disposition(self):
        d = detail(
            {},
            {"A": {"kept": 1}, "C": {"kept": 0}},
            {"A": {"spanning": 3}, "G": {"pairs": 4}},
            {"A": 0.8},
            {"A": 0.1, "G": 0.9},
            {"G": 0.9},
            True,
        )
        x = d["families"]
        self.assertEqual(set(x), {"A", "C", "G"})
        self.assertIsNone(x["A"]["selected"])
        self.assertTrue(x["A"]["screened"])
        self.assertFalse(x["C"]["screened"])
        self.assertTrue(x["C"]["first"])
        self.assertIsNone(x["G"]["discovery"])
        self.assertEqual(x["G"]["counts"], dict(pairs=4))


if __name__ == "__main__":
    unittest.main()
