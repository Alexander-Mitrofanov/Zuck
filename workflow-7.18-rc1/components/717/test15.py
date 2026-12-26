"""Small deterministic tests for both proposed and rejected intervals."""

import unittest
from types import SimpleNamespace
import caller15 as zuck715
from features15 import profile
from segments15 import segment, separate
from policy15 import update
from reuse15 import chunks, layers
from final5 import correct
from test_context14 import random_word, pair, R, S, T, L, F, B, G, base, fixture
from polish91 import _canon, _rc
from gate15 import choose
from vectors15 import vector


def sample():
    return dict(
        repeat=[R],
        spacer=sorted([L, F, B, G]),
        links=[
            dict(repeat=R, spacer=s, repeat_primary=1) for s in sorted([L, F, B, G])
        ],
    )


def evidence():
    return [pair(1, L[-12:] + R + S + R + F), pair(2, R + S + R + F[:11])]


class Tests(unittest.TestCase):
    def test_strong(self):
        z = sample()
        raw = profile(z, evidence())
        p = {v["seq"]: 0 for v in raw}
        v = next(x for x in raw if x["seq"] == S)
        self.assertEqual((v["d"], v["distinct"], v["mincov"]), (9, 2, 2))
        a, d = choose(raw, p)
        self.assertEqual((a, d), ({S: "complete"}, {}))
        out = update(z, raw, a, d)
        self.assertEqual(set(out["spacer"]), set(z["spacer"]) | {S})
        self.assertNotIn(S, z["spacer"])

    def test_duplicate(self):
        a, b = evidence()
        c = pair(3, _rc(a[3]), _rc(a[1]))
        v = profile(sample(), [a, c])[0]
        self.assertEqual(v["distinct"], 1)
        self.assertEqual(choose([v], {S: 0.99}), ({}, {}))

    def test_offset(self):
        rows = [
            SimpleNamespace(fid=f, start=i) for f, i in [(1, 2), (1, 3), (2, 1), (3, 1)]
        ]
        self.assertEqual(separate(rows), 2)
        self.assertEqual(separate(rows + [SimpleNamespace(fid=3, start=3)]), 3)

    def test_reverse(self):
        rows = evidence()
        other = [pair(int(i), _rc(b), _rc(a)) for i, a, _, b, _ in rows]
        self.assertEqual(profile(sample(), rows), profile(sample(), other))

    def test_n(self):
        seq = R + S[:10] + "N" + S[11:] + R
        self.assertEqual(len(segment(sample(), [pair(1, seq)])[1].get(R, [])), 0)

    def test_competing_owner(self):
        z = sample()
        r = random_word(10069)
        z["repeat"].append(r)
        z["links"] += [dict(x, repeat=r) for x in z["links"]]
        rows = evidence() + [pair(3, r + S + r)]
        values = profile(z, rows)
        self.assertTrue(all(v["ambiguous"] for v in values))
        self.assertEqual(choose(values, {}), ({}, {}))

    def test_unspanned(self):
        raw = profile(sample(), [pair(1, R + S[:24]), pair(2, S[8:] + R)])
        v = next(v for v in raw if v["seq"] == S)
        self.assertEqual((v["intact"], v["starts"], v["join"]), (0, 2, 16))
        self.assertNotIn(S, choose(raw, {S: 0})[0])

    def test_conflict(self):
        z = sample()
        z["spacer"].append(S)
        z["links"].append(dict(spacer=S, repeat=R, repeat_primary=1))
        v = next(
            a
            for a in profile(z, [pair(1, R + T + R, _rc(R + S + R))])
            if a["seq"] == _canon(T)
        )
        self.assertEqual((v["conflicts"], v["ind"], v["support"]), (1, 0, 0))

    def test_disputed_base(self):
        raw = profile(sample(), [pair(1, R + S + R), pair(2, L + R + T + R)])
        self.assertEqual(len(raw), 2)
        self.assertTrue(all(v["margin"] == 0 for v in raw))
        self.assertFalse(choose(raw, {v["seq"]: 0.99 for v in raw})[0])

    def test_invalid_withdrawal(self):
        with self.assertRaises(ValueError):
            update(sample(), [], {B: "duplicate"}, {})
        with self.assertRaises(ValueError):
            update(sample(), [], {}, {S: B})

    def test_schema(self):
        v = profile(sample(), evidence())[0]
        self.assertEqual(
            vector(v), vector(dict(v, gold=42, source="bad", rare=1, crass=1))
        )

    def test_reuse(self):
        x = fixture()
        self.assertEqual(layers(base(), x)[1], correct(base(), x))
        self.assertEqual(profile(sample(), []), [])

    def test_chunks(self):
        for n in range(19, 81):
            r = random_word(n, n)
            self.assertEqual("".join(chunks(r)), r)
            self.assertEqual(len(chunks(r)), 1 + n // 10)

    def test_api(self):
        self.assertIn("reuse15.py", zuck715.sources())
        self.assertEqual(choose([], {}), ({}, {}))


if __name__ == "__main__":
    unittest.main()
