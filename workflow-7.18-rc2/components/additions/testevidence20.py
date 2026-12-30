"""Differential checks against unchanged Python evidence on random text and deliberate ties."""

from pathlib import Path
from random import Random
import json
import os
import subprocess
import unittest
from polish91 import _canon
from segments15 import Piece
from quickfeatures import family
from evidence20 import compute, FIELDS


def letters(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def mutate(rng, w, n):
    u = list(w)
    for k in rng.sample(range(len(w)), n):
        u[k] = rng.choice("ACGT".replace(w[k], ""))
    return "".join(u)


def build(seed, n, h):
    rng = Random(seed + 72380)
    repeat = _canon(letters(rng, rng.randint(19, 54)))
    w = letters(rng, n)
    length = [w, mutate(rng, w, 1), mutate(rng, w, 2), mutate(rng, w, 4)]
    if n > 20:
        length.append(w[:9] + w[10:])
    if n < 54:
        length.append(w[:12] + "T" + w[12:])
    values = [[], [], []]
    margins = {}
    for i in range(h):
        s = rng.choice(length) if i % 2 else w
        if i % 6 == 1:
            s = mutate(rng, s, 1)
        side = 0 if i % 3 == 0 else rng.randrange(3)
        a, b = rng.choice([9, 11, 12, 16, 19, 32]), rng.choice([0, 5, 11, 12, 13, 39])
        left = letters(rng, a) + repeat
        right = repeat + letters(rng, b)
        if i % 11 == 0:
            left = "A" * 12 + repeat
        if i % 17 == 0:
            right = repeat + "N" * 12
        if side == 1:
            raw = left + (s + right)[: rng.randint(10, min(len(s) + 9, 61))]
            start, end = len(left), len(raw)
        elif side == 2:
            raw = (left + s)[-rng.randint(10, min(len(s) + 9, 61)) :] + right
            start, end = 0, len(raw) - len(right)
        else:
            raw = left + s + right
            start, end = len(left), len(left) + len(s)
        if side and i % 7 == 6:
            j = rng.randrange(start, end)
            raw = raw[:j] + "N" + raw[j + 1 :]
        quality = "".join(
            chr(rng.choice([33, 39, 47, 51, 60, 73, 102, 126])) for _ in raw
        )
        piece = Piece(
            1 + i // rng.choice([1, 1, 1, 2, 3]),
            rng.randrange(2),
            bool(i % 2),
            raw,
            quality,
            start,
            end,
            rng.randint(8, len(repeat)),
            rng.randrange(4),
        )
        values[side].append(piece)
        if not side:
            margins[repeat, piece] = rng.choice([0, 1, 2, 3, 100])
    if n % 2 == 0:
        values[0].append(values[0][0])
        rng.shuffle(values[0])
    proposal = dict(pairs=h, words=4, ends=3, both=2, diverse=4, letters=3)
    return repeat, values, margins, proposal


class Differential(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.exe = Path(
            os.environ.get("TEST_EVIDENCE20", Path(__file__).with_name("evidence20"))
        )

    def verify(self, examples):
        arms, properties, margins = {}, {}, {}
        modes = [125, 150]
        expected = []
        for r, v, m, q in sorted(examples):
            self.assertNotIn(r, arms)
            arms[r] = v
            properties[r] = q
            margins.update(m)
            expected.extend(family(r, v, q, m, modes))
        actual = compute(self.exe, arms, margins, modes, properties)
        self.assertEqual(len(expected), len(actual))
        for a, b in zip(actual, expected, strict=True):
            self.assertEqual(
                (a["word"], a["peer"], a["owner"]), (b["word"], b["peer"], b["owner"])
            )
            self.assertEqual(sorted(b["f"]), FIELDS)
            for k in FIELDS:
                self.assertEqual(a["f"][k], b["f"][k], str((k, b["word"], b["owner"])))
                self.assertIs(type(a["f"][k]), type(b["f"][k]))
        self.assertEqual(
            json.dumps(actual, sort_keys=True), json.dumps(expected, sort_keys=True)
        )
        return len(actual)

    def test_widths(self):
        self.assertGreater(
            self.verify([build(i, i, 19 + i % 10) for i in range(20, 55)]), 50
        )

    def test_high_support(self):
        self.assertGreater(
            self.verify([build(301 + i, 21 + 3 * i, 220) for i in range(9)]), 12
        )

    def test_missing(self):
        self.assertEqual(compute(self.exe, {}, {}, [0, 0], {}), [])
        r, v, m, q = build(19, 20, 2)
        self.assertEqual(self.verify([(r, [[], [], []], m, q)]), 0)

    def test_bounds(self):
        for buf in [
            b"",
            b"-2\n",
            b"2049\n",
            b"0\nmore\n",
            b"1\nA 0",
            b"1\n" + " ".join(["T" * 19, "0 1 1 1 2 3 4 40001 2"]).encode(),
        ]:
            self.assertNotEqual(
                subprocess.run([self.exe], input=buf, capture_output=True).returncode, 0
            )

    def test_disagree(self):
        r, v, m, q = build(2, 34, 120)
        f = v[0][0]
        alternate = f.x[: f.left] + mutate(Random(47), f.text, 1) + f.x[f.right :]
        other = f._replace(x=alternate, mate=1 - f.mate, rev=not f.rev)
        m[r, other] = f.flank
        v[0].insert(0, other)
        self.assertGreater(self.verify([(r, v, m, q)]), 0)

    def test_saturated(self):
        r, v, m, q = build(11, 31, 90)
        f = v[0][0]
        for j in range(320):
            duplicate = f._replace(fid=1000 + j)
            m[r, duplicate] = 3
            v[0].append(duplicate)
        self.assertGreater(self.verify([(r, v, m, q)]), 0)


if __name__ == "__main__":
    unittest.main()
