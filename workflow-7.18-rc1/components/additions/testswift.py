"""Cross-check indexed candidates and the independent final acceptance rule."""

from pathlib import Path
from random import Random
import unittest
import tempfile
from polish91 import _canon, _rc
from runfast import accept, rank, owners, call
from rivalfast import features as exhaustive
from swiftorder import features, neighborhoods
from fastdetect17 import near


def sample():
    rng = Random(5849)
    words = set()
    for _ in range(4):
        a = "".join(rng.choices("ACGT", k=32))
        q = {
            a,
            a[1:],
            a[:-1],
            a[:-6],
            a[3:-8],
            "CGA" + a,
            a + "A",
            "GT" + a[3:],
            a[2:] + "GCG",
            a[5:] + "TTCGA",
            a[:9] + "GT" + a[11:],
        }
        words.update(_canon(x) for x in q)
    return sorted(words)


class Check(unittest.TestCase):
    def test_graph(self):
        keys = sample()
        g = neighborhoods(keys)
        self.assertEqual(
            g, {t: {u for u in keys if t != u and near(t, u)} for t in keys}
        )
        self.assertTrue(all(t in g[u] for t in keys for u in g[t]))

    def test_stats(self):
        d = {}
        for i, k in enumerate(sample()):
            d[k] = dict(
                length=len(k),
                words=8 + i % 6,
                left=4,
                right=5,
                both=i % 3,
                letters=3,
                ends=4,
                diverse=3,
                pairs=9 + i % 4,
                before=4,
                after=5,
                left_max=0.5,
                right_max=0.3,
            )
        self.assertEqual(dict(features(d)), dict(exhaustive(d)))
        model = dict(format="zuck78-fp-forest-v1", fields=["near_gap"], trees=[0.25])
        self.assertEqual(owners(rank(d, model), 0.75), sample())
        self.assertEqual(owners(rank(d, model), 0.76), [])

    def test_link(self):
        rows = [
            dict(word=a, owner=r, f={"owner_score": 0.6})
            for a, r in [(1, 1), (2, 1), (2, 2), (3, 2), (2, 2)]
        ]
        val = [0.8, 0.7, 0.5, 0.4, 0.5]
        rule = dict(cutoff=0.5, owner_min=0.6, group_min=2)
        self.assertEqual(accept(rows, val, rule), [0, 1])
        self.assertEqual(accept(rows, val, dict(rule, owner_min=0.7)), [])
        self.assertEqual(accept(rows, val, dict(rule, group_min=1)), [0, 1, 2, 4])
        self.assertEqual(accept(rows, val, dict(rule, group_min=1, owner=True)), [0, 1])

    def test_background(self):
        with tempfile.TemporaryDirectory() as name:
            paths = [Path(name) / f"mate{i}" for i in [1, 2]]
            for i, p in enumerate(paths, 1):
                s = sample()[i]
                p.write_text(
                    f"@lib/{i}\n{s if i == 1 else _rc(s)}\n+\n{'I' * len(s)}\n"
                )
            f, t = call(
                Path(__file__).with_name("rapid17"),
                paths,
                dict(repeat=0.2, rule=dict(cutoff=0.45)),
                dict(owner={}, link={}),
            )
            self.assertEqual(f["pairs"], 1)
            self.assertEqual(f["chosen"], dict(spacer=[], repeat=[], links=[]))
            self.assertEqual(f["candidates"], [])
            self.assertEqual(f["selected"], {})


if __name__ == "__main__":
    unittest.main()
