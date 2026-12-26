"""Synthetic fixtures. No historical calls or sequence labels."""

import unittest
from random import Random
from resolve11 import refine, confirmed
from polish91 import _canon, _rc
from features11 import families
from zuck711 import inputs
import tempfile
from pathlib import Path
import json


def seq(i, n=32):
    return "".join(Random(i).choices("ACGT", k=n))


def change(s, j):
    return s[:j] + ("A" if s[j] != "A" else "T") + s[j + 1 :]


R = _canon(seq(8))
T = _canon(seq(4))
U = change(T, 12)
V = change(T, 23)
W = change(T, 17)


def library(*ws, owner=R):
    ss = sorted({_canon(w) for w in ws})
    return dict(
        repeat=[owner],
        spacer=ss,
        links=[dict(repeat=owner, spacer=s, repeat_primary=1) for s in ss],
    )


def reads(*words):
    rows = []
    for j, w in enumerate(words):
        x = R[-12:] + w + R[:12]
        if j % 2:
            x = _rc(x)
        rows.append((str(j), x, "I" * len(x), seq(j), "I" * 32))
    return rows


class TestEvidence(unittest.TestCase):
    def result(self, ws, rs):
        return refine(library(*ws), rs)["chosen"]["spacer"]

    def test_strands(self):
        self.assertEqual(self.result([U, T], reads(T, U, T)), [T])

    def test_unreported_parent(self):
        self.assertEqual(self.result([U, V], reads(U, V, T, T)), [T])

    def test_disjoint(self):
        self.assertEqual(self.result([U, V, W], reads(U, V, W)), [T])

    def test_tied(self):
        self.assertEqual(self.result([T, U], reads(T, U)), library(T, U)["spacer"])

    def test_phased(self):
        self.assertEqual(
            self.result([T, U], reads(T, U, T, U, T)), library(T, U)["spacer"]
        )

    def test_partial(self):
        x = R[-12:] + U[:22]
        rs = reads(T, U, T, T) + [("other", x, "I" * len(x), V[:9], "I" * 9)]
        self.assertEqual(self.result([T, U], rs), library(T, U)["spacer"])

    def test_duplicates(self):
        rs = reads(T, U)
        a = rs[0]
        rs.append(("other", *a[3:], *a[1:3]))
        self.assertEqual(self.result([T, U], rs), library(T, U)["spacer"])

    def test_scope(self):
        c = library(T, U)
        c["links"].append(dict(repeat=seq(31), spacer=T, repeat_primary=0))
        self.assertEqual(list(families(c)), [])

    def test_separate(self):
        self.assertEqual(list(families(library(T, U[:-1]))), [])

    def test_empty(self):
        self.assertEqual(refine(library(), [])["chosen"]["spacer"], [])

    def test_unmatched(self):
        with self.assertRaises(ValueError):
            list(families(dict(spacer=[T], links=[])))

    def test_receipt(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "zuck710.json"
            f.write_text(json.dumps(dict(version="wrong")))
            with self.assertRaises(ValueError):
                inputs(f.parent, [])

    def nested(self, n):
        ws = [seq(200 + j) for j in range(10)]
        c = library(*ws[:n], *[seq(300 + j) for j in range(10 - n)])
        other = library(*(R[-3:] + x for x in ws), owner=_canon(R[:-3]))
        return {k: c[k] + other[k] for k in c}

    def test_repeated_cut(self):
        self.assertEqual(len(confirmed(self.nested(4))), 10)

    def test_weak_cut(self):
        self.assertFalse(confirmed(self.nested(1)))

    def test_rare_singleton_limitation(self):
        # A true second allele seen only once is observationally indistinguishable.
        self.assertEqual(self.result([U, T], reads(T, U, T, T)), [T])
