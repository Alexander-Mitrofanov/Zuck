"""Synthetic fixtures for fully observed replacements, partial support and abstention."""

from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from unittest import TestCase
import json
from polish91 import _canon, _rc
from evidence12 import observe, queries, owners
from rules12 import decide, apply
from zuck712 import inputs
from refine12 import refine, POLICIES


def seq(i, n=32):
    return "".join(Random(i).choices("ACGT", k=n))


def mutate(w, i):
    return w[:i] + ("A" if w[i] != "A" else "T") + w[i + 1 :]


R = _canon(seq(2))
S = _canon(seq(8))
T = mutate(S, 15)
U = mutate(T, 21)


def base(*ss):
    return dict(
        repeat=[R],
        spacer=sorted(set(map(_canon, ss))),
        links=[
            dict(repeat=R, spacer=s, repeat_primary=1)
            for s in sorted(set(map(_canon, ss)))
        ],
        spacer_map={},
    )


def pair(j, w):
    x = R[-10 - j :] + w + R[:12]
    if j % 2:
        x = _rc(x)
    return (str(j), x, "I" * len(x), seq(j + 80), "I" * 32)


def reads(*words):
    return [pair(j, w) for j, w in enumerate(words)]


def partial(j, w, n):
    x = R[-10 - j :] + w[:n]
    return (str(j), x, "I" * len(x), seq(j + 80), "I" * 32)


def changes(c, rs, mode="consensus"):
    return decide(c, observe(c, rs), mode)[0]


class Rules(TestCase):
    def test_joint_overrides(self):
        c = base(S)
        obs = observe(c, reads(S, T, T))
        for mode in POLICIES:
            change = refine(c, obs, mode)
            self.assertEqual(change["chosen"]["spacer"], [_canon(T)])
            self.assertEqual(change["policy"], mode)
        with self.assertRaises(ValueError):
            refine(c, obs, "unknown")

    def test_phase_policy(self):
        c = base(S)
        obs = observe(c, reads(S, T) + [partial(2, T, 22)])
        self.assertEqual(refine(c, obs, "replicated")["chosen"]["spacer"], [S])
        self.assertEqual(refine(c, obs, "phase")["chosen"]["spacer"], [_canon(T)])

    def test_consensus_limit(self):
        c = base(S)
        obs = observe(
            c, reads(S) + [partial(1, T, 23), partial(2, T, 26), partial(3, T, 25)]
        )
        self.assertEqual(refine(c, obs)["chosen"]["spacer"], [S])

    def test_strands(self):
        self.assertEqual(changes(base(S), reads(S, T, T), "replicated"), {S: _canon(T)})

    def test_double(self):
        self.assertEqual(changes(base(S), reads(S, U, U)), {S: _canon(U)})

    def test_phase(self):
        rs = reads(S, T) + [partial(2, T, 22)]
        self.assertFalse(changes(base(S), rs, "replicated"))
        self.assertEqual(changes(base(S), rs, "phase"), {S: _canon(T)})

    def test_unsupported_site(self):
        self.assertFalse(changes(base(S), reads(S, T) + [partial(2, T, 14)]))

    def test_secondary(self):
        self.assertFalse(changes(base(S), reads(S, T, T, T) + [partial(4, S, 25)]))

    def test_same_start(self):
        rs = reads(S, T)
        p = pair(1, T)
        rs.append(("2", p[1], p[2], seq(300), "I" * 32))
        self.assertFalse(changes(base(S), rs))

    def test_duplicates(self):
        rs = reads(S, T)
        x = rs[1]
        rs.append(("3", *x[3:], *x[1:3]))
        self.assertFalse(changes(base(S), rs))

    def test_mixed_mates(self):
        rs = reads(S, T, T, T)
        a = rs[0]
        rs[0] = (a[0], a[1], a[2], pair(7, T)[1], pair(7, T)[2])
        self.assertFalse(changes(base(S), rs))

    def test_merge(self):
        c = base(S, T)
        moves = changes(c, reads(S, T, T, T))
        self.assertEqual(apply(c, moves)["spacer"], [_canon(T)])

    def test_prior_changes(self):
        c = base(S)
        c["spacer_map"] = {seq(19): S}
        self.assertFalse(changes(c, reads(S, T, T, T)))

    def test_no_multi_owner(self):
        c = base(S)
        c["links"].append(dict(repeat=seq(35), spacer=S, repeat_primary=0))
        self.assertFalse(changes(c, reads(S, T, T, T)))

    def test_queries(self):
        self.assertEqual(queries(base(S)), {S, R})

    def test_empty(self):
        self.assertEqual(observe(base(), []), {})

    def test_invalid_links(self):
        c = base(S)
        c["links"] = []
        with self.assertRaises(ValueError):
            owners(c)

    def test_reject_version(self):
        with TemporaryDirectory() as name:
            path = Path(name)
            (path / "zuck711.json").write_text(json.dumps(dict(version="wrong")))
            with self.assertRaises(ValueError):
                inputs(path, [])

    def test_document_rare_allele_limitation(self):
        # If both are true, a singleton in this configuration will be lost.
        self.assertEqual(changes(base(S), reads(S, T, T, T)), {S: _canon(T)})
