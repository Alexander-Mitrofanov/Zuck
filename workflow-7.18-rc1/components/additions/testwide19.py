"""Check blocked rivals using unrelated strings and nested, end-shifted rivals."""

import unittest
from random import Random
from polish91 import _canon, _rc
from swiftorder import neighborhoods
from rank19 import SPLIT, rival_features
from wide19 import compare_all, batches, MAX_SPELLINGS


def text(g, n):
    return "".join(g.choice("ACGT") for _ in range(n))


def examples():
    g = Random(2359)
    words = set()
    for _ in range(25):
        t = text(g, 38)
        for a, b in [(0, 0), (1, 0), (0, 1), (3, 4), (2, 6), (5, 5), (11, 6)]:
            words.add(_canon(t[a : len(t) - b]))
        for i in [1, 2, 3, 4]:
            words.add(_canon(text(g, i) + t[:-i]))
            words.add(_canon(_rc(t[i:]) + text(g, i)))
    values = sorted(words)
    g.shuffle(values)
    return values


class TestBatches(unittest.TestCase):
    def test_graph(self):
        q = examples()
        for c in [27, 64, len(q) // 2, len(q) - 1, len(q), 2048]:
            self.assertEqual(neighborhoods(q), batches(q, c))
        self.assertEqual(batches([]), {})

    def test_features(self):
        g = Random(444)
        base = {s: {k: g.random() for k in SPLIT} for s in examples()}
        for c in [65, 103]:
            self.assertEqual(rival_features(base), compare_all(base, c))

    def test_crossing(self):
        g = Random(7345)
        names = sorted({_canon(text(g, 31)) for _ in range(4100)})
        self.assertEqual(len(names), 4100)
        anchor = names[0]
        names[4099] = _canon(anchor[5:27])
        names[3600] = _canon(_rc(anchor)[:-2] + text(g, 2))
        expected = neighborhoods([names[0], names[3600], names[4099]])
        self.assertIn(names[-1], expected[anchor])
        for c in [1024, 2048]:
            graph = batches(names, c)
            self.assertEqual(len(graph), 4100)
            for s, adj in expected.items():
                self.assertEqual(adj, graph[s])
            self.assertTrue(all(x in graph[y] for x in graph for y in graph[x]))

    def test_limits(self):
        for c in [0, -5, 2049]:
            with self.assertRaises(ValueError):
                batches(["ACG"], c)
        with self.assertRaises(ValueError):
            batches(["A"] * (MAX_SPELLINGS + 1))


if __name__ == "__main__":
    unittest.main()
