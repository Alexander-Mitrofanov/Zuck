"""Independent checks for additive repeat decisions, with no training or assay inputs."""

from random import Random
import unittest
from augment64 import BASE, rules, leaders, accepted, prepare, additions, combine

D = "ACGT"
RC = str.maketrans(D, "TGCA")


def rev(w):
    return w.translate(RC)[::-1]


def same(k, z):
    a, b = k
    c, d = z
    if len(a) + len(b) != len(c) + len(d):
        return False
    return any(
        s in t + t or rev(s) in t + t
        for s in (a + b, a + rev(b))
        for t in (c + d, c + rev(d))
    )


def brute(prior, selected, rows, rule):
    if rule is None:
        return set()
    win = {}
    strongest = {}
    for r, s, p, n in rows:
        strongest[s] = max(strongest.get(s, -1), p)
    for r, s, p, n in rows:
        if p == strongest[s] and p >= rule["cut"]:
            win.setdefault(r, {})[s] = win.get(r, {}).get(s, 0) + n
    result = set()
    used = {s for r, s in prior}
    for r, words in win.items():
        if r in selected:
            continue
        support = sum(int(v > 0) for v in words.values())
        if rule["support"] in ("two", "majority") and support < 2:
            continue
        if rule["support"] == "majority" and support <= len(words) - support:
            continue
        if rule["guard"] == "related" and any(
            r[j : j + 19] in w or rev(r[j : j + 19]) in w
            for j in range(len(r) - 18)
            for w in selected
        ):
            continue
        for s, n in words.items():
            if s in used or (rule["support"] == "direct" and not n):
                continue
            if rule["guard"] == "circular" and any(same((r, s), v) for v in prior):
                continue
            result.add((r, s))
    return result


def decide(prior, selected, rows, name):
    return additions(prepare(prior, selected, leaders(rows)), rules()[name])


class TestAddition(unittest.TestCase):
    def test_ties(self):
        rows = [
            ("A", "X", 0.90, 0),
            ("A", "X", 0.85, 3),
            ("B", "X", 0.90, 2),
            ("B", "X", 0.90, 0),
            ("C", "X", 0.475, 2),
        ]
        self.assertEqual(
            leaders(rows), {("A", "X"): (0.90, False), ("B", "X"): (0.90, True)}
        )
        self.assertEqual(accepted(leaders(rows), 0.9), {("A", "X"), ("B", "X")})

    def test_majority(self):
        rows = [
            ("T" * 21, c * 31, 0.6, d) for c, d in zip(D, [1, 1, 0, 0], strict=True)
        ]
        self.assertEqual(decide([], [], rows, "0.6-majority-allow"), set())
        self.assertEqual(len(decide([], [], rows[:-1], "0.6-majority-allow")), 3)
        self.assertEqual(len(decide([], [], rows, "0.6-two-allow")), 4)
        self.assertEqual(len(decide([], [], rows, "0.6-direct-allow")), 2)

    def test_orientation(self):
        r = "AGGCCCTAGTGCCGATGGGGGGTG"
        s = "GATCGCTACCTTATATCGAGCTACGATCCT"
        t, u = rev(r[1:]), s + r[0]
        rows = [(t, u, 0.475, 1)]
        self.assertTrue(same((t, u), (r, s)))
        self.assertFalse(decide([(r, s)], [r], rows, "0.475-all-circular"))
        self.assertFalse(decide([(r, s)], [r], rows, "0.475-all-related"))
        self.assertEqual(decide([(r, s)], [r], rows, "0.475-all-allow"), {(t, u)})

    def test_previous(self):
        r, t, s = "A" * 24, "C" * 30, "G" * 25
        rows = [(t, s, 0.425, 2), (t, "A" * 26, 0.425, 2), (r, "G" * 29, 0.9, 1)]
        self.assertEqual(
            decide([(r, s)], [r], rows, "0.425-two-allow"), {(t, "A" * 26)}
        )
        self.assertEqual(decide([(r, s)], [r, t], rows, "0.425-all-allow"), set())

    def test_empty(self):
        self.assertEqual(len(rules()), 61)
        blank = dict(selected={}, chosen=dict(links=[]), candidates=[])
        self.assertEqual(
            combine(blank, blank, rules()[BASE]),
            dict(prior=[], replacement=[], extra=[], retained=[]),
        )

    def test_brute(self):
        q = Random(764060)

        def word(n):
            return "".join(q.choice(D) for _ in range(n))

        for _ in range(80):
            repeats = [word(q.randrange(19, 31)) for i in range(5)]
            reps = set(repeats[:2])
            words = [word(q.randrange(20, 40)) for i in range(10)]
            prior = {(repeats[0], words[0]), (repeats[1], words[1])}
            repeats += [rev(repeats[1]), repeats[0][1:]]
            words.append(repeats[0][0] + words[0])
            rows = [
                (
                    q.choice(repeats),
                    q.choice(words),
                    q.choice([0.42, 0.425, 0.475, 0.55, 0.6, 0.75, 0.9, 0.95]),
                    q.randrange(3),
                )
                for i in range(25)
            ]
            rows.append((repeats[-1], words[0] + repeats[0][0], 0.95, 1))
            candidates = prepare(prior, reps, leaders(rows))
            for rule in rules().values():
                self.assertEqual(
                    additions(candidates, rule), brute(prior, reps, rows, rule)
                )
