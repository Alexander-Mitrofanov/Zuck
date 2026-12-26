"""Direct circular-word and held confidence tests."""

import unittest
from random import Random
from polish91 import _canon, _rc
from ring19 import smallest, rings, vector, rivals, blend, CONTEXT, RIVAL


def direct(s):
    return min((s[i:] + s[:i] for i in range(len(s))), default="")


class Rings(unittest.TestCase):
    def test_rotations(self):
        rng = Random(719421)
        for word in ["", "A", "AAAAA", "ACACACAC", "CGG" * 24, "TTTTTTTGTTTTTTTGT"] + [
            "".join(rng.choices("ACGT", k=rng.randrange(1, 111))) for i in range(5000)
        ]:
            self.assertEqual(smallest(word), direct(word))

    def test_compatible(self):
        rng = Random(719422)
        for _ in range(300):
            a, r, b, s = ["".join(rng.choices("ACGT", k=n)) for n in (3, 24, 7, 30)]
            x = rings(_canon(a + r + b), _canon(s))
            y = rings(_canon(r), _canon(b + s + a))
            self.assertTrue(x & y)
            self.assertEqual(x, rings(_rc(_canon(a + r + b)), _canon(s)))

    def test_support(self):
        r = "AGTCCTGCCGTGATACAAGTTAGCG"
        t = r + "C"
        s = "GCGGTTCACAACGGATGCTTACACGTT"
        fields = dict.fromkeys(RIVAL, 3)
        rows = [
            dict(owner=a, word=b, f=dict(fields))
            for a, b in [(r, "C" + s), (t, s), (t, s), (r, "A" + s)]
        ]
        refs = {t: dict.fromkeys(CONTEXT, 3), r: dict.fromkeys(CONTEXT, 2)}
        conf = [0.4, 0.9, 0.8, 0.93]
        self.assertEqual(rivals(rows), [{1, 2}, {0}, {0}, set()])
        features = list(vector(rows, refs, conf))
        self.assertEqual(len({tuple(sorted(x)) for x in features}), 1)
        self.assertEqual(features[0]["alternatives"], 2)
        self.assertAlmostEqual(features[0]["competing_delta"], -0.5)
        self.assertEqual(features[-1]["alternatives"], 0)
        self.assertNotIn("alternatives", next(vector(rows, {}, conf, False)))
        self.assertNotIn("old_interval", fields)

    def test_blend(self):
        self.assertEqual(blend([0.2], [0.6], 0.5), [0.4])
        self.assertEqual(blend([0.8], [], 0), [0.8])
        with self.assertRaises(ValueError):
            blend([0.5], [0.4], 1.5)
        with self.assertRaises(ValueError):
            list(vector([], {}, [0.3]))


if __name__ == "__main__":
    unittest.main()
