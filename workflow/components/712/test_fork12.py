"""Synthetic fixtures for the separate exploratory boundary export."""

from unittest import TestCase
from random import Random
from polish91 import _canon
from review12 import review


def sample(left=5, right=5):
    core = "ACTCCGTAGATCCATCGTAACGTAAC"
    repeats = [core]
    links = []
    source = []
    for branch, (n, suffix) in enumerate(((left, "AACA"), (right, "GACT"))):
        full = _canon(core + suffix)
        repeats.append(full)
        for i in range(n):
            word = "".join(Random(100 * branch + i).choices("ACGT", k=26)) + "TTCA"
            source.append(_canon(word))
            links.append(
                dict(repeat=core, spacer=_canon(suffix + word), repeat_primary=1)
            )
            if i < 2:
                links.append(dict(repeat=full, spacer=_canon(word), repeat_primary=1))
    return dict(
        repeat=repeats, spacer=sorted({v["spacer"] for v in links}), links=links
    ), sorted(source)


class TestReview(TestCase):
    def test_two_branches(self):
        c, expected = sample()
        before = list(c["spacer"])
        reviewed = review(c)
        self.assertEqual(len(reviewed["proposals"]), 10)
        self.assertEqual(reviewed["spacer"], expected)
        self.assertEqual(c["spacer"], before)
        self.assertEqual(sum(r["already_emitted"] for r in reviewed["proposals"]), 4)

    def test_rare_branch(self):
        c, _ = sample(7, 3)
        self.assertFalse(review(c)["proposals"])

    def test_single_branch(self):
        c, _ = sample(10, 0)
        self.assertFalse(review(c)["proposals"])

    def test_idempotent_inventory(self):
        c, _ = sample()
        r = review(c)
        self.assertEqual(
            review(dict(c, spacer=r["spacer"], links=r["links"]))["spacer"], r["spacer"]
        )
