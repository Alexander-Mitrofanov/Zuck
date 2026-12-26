"""Unit tests for boundary evidence, placement competition and strict retention."""

from copy import deepcopy
import unittest
from test_context14 import random_word, pair
from polish91 import _canon, _rc
from base16 import make, edges
import borders17 as cuts
import repeats17 as rep
from caller17 import finalize


CORE = random_word(88119, 24)
T = _canon("ACT" + CORE + "GA")
S = random_word(88118, 33)


class Border(unittest.TestCase):
    def test_strand(self):
        group = [(1, 21, 0, S, "I" * len(S), 0, 3)]
        self.assertEqual(cuts.unique_frame(S, group)["word"], _rc(S))
        self.assertIsNone(
            cuts.unique_frame(S, group + [(2, 5, 0, S, "I" * len(S), 3, 0)])
        )
        self.assertIsNone(cuts.unique_frame(S, []))

    def test_components(self):
        t = S[:9] + ("A" if S[9] != "A" else "C") + S[10:]
        a = {w: dict(word=w, grade=2, witnesses=2) for w in [S, t, random_word(8331)]}
        self.assertEqual(len(set(cuts.collapse(a).values())), 2)
        self.assertEqual(cuts.leading(CORE, a), [])

    def test_consistent_flanks(self):
        rows = {}
        for i in range(40):
            w = "GA" + random_word(50000 + i, 32) + "ACT"
            rows[_canon(w)] = dict(word=w, grade=2, witnesses=2)
        models = cuts.leading(CORE, rows)
        self.assertTrue(
            any(
                v["head"] == 2 and v["tail"] == 3 and v["branches"][0]["owner"] == T
                for v in models
            )
        )
        model = next(m for m in models if m["head"] == 2 and m["tail"] == 3)
        data = dict(
            families={CORE: dict(rows=rows, models=[model], family=40)},
            support={T: dict(pairs=4, contexts=4)},
        )
        initial = make([CORE], {(CORE, s) for s in rows})
        backup = deepcopy(initial)
        edits = cuts.proposals(initial, data)
        self.assertEqual(len(edits), 40)
        self.assertEqual(initial, backup)
        chosen = cuts.apply(initial, edits)
        self.assertEqual(chosen["repeat"], [T])
        self.assertEqual(
            set(chosen["spacer"]), {random_word(50000 + i) for i in range(40)}
        )
        self.assertEqual(cuts.proposals(initial, data, known=True), [])
        data["support"][T]["contexts"] = 1
        self.assertEqual(cuts.proposals(initial, data), [])
        retained = cuts.apply(initial, edits, True)
        self.assertEqual(edges(retained), edges(initial) | edges(chosen))

    def test_support_fingerprints(self):
        x = random_word(5200, 18) + T + random_word(5201, 18)
        y = random_word(5202, 88)
        a, b = pair(1, x, y), pair(2, _rc(y), _rc(x))
        self.assertEqual(cuts.support([T], [a, b])[T]["pairs"], 1)
        self.assertEqual(cuts.support([T], [a, b])[T]["contexts"], 1)

    def test_duplicate_proposal(self):
        s, t = map(_canon, ["GA" + S + "ACT", S])
        initial = make(sorted([CORE, T]), {(CORE, s), (T, t)})
        event = dict(prior=CORE, original=s, proposal=t, owner=T)
        self.assertEqual(edges(cuts.apply(initial, [event])), {(T, t)})
        with self.assertRaises(ValueError):
            cuts.apply(initial, [event, event])

    def test_no_evidence(self):
        base = make([CORE], {(CORE, S)})
        d = cuts.prepare(base, [])
        self.assertFalse(d["families"])
        self.assertFalse(cuts.proposals(base, d))
        self.assertEqual(rep.analyze(base, []), [])


class Competition(unittest.TestCase):
    def test_activation(self):
        self.assertTrue(rep.related(CORE, T))
        self.assertTrue(rep.related(T, CORE))
        self.assertTrue(rep.related(T, _rc(T)))
        self.assertEqual(rep.active(make([CORE, T], {(CORE, S)})), {CORE, T})
        self.assertFalse(rep.active(make([CORE], {(CORE, S)})))

    def test_maximum(self):
        self.assertEqual(rep.maximum([(1, 1), (1, 2), (2, 1), (3, 3)]), 3)
        self.assertEqual(rep.maximum([(1, 1), (1, 2), (1, 1)]), 1)
        self.assertEqual(rep.maximum([(1, 1), (2, 1)]), 1)
        self.assertEqual(rep.maximum([]), 0)

    def test_full_winner(self):
        frame = "ACT" + CORE + "GA"
        q = _canon("GA" + S + "ACT")
        base = make([CORE, T], {(CORE, q), (T, random_word(3927))})
        read = frame + S + frame
        a = random_word(44268, 18) + read + random_word(44269)
        b = random_word(44270, 29) + read + random_word(44271)
        row = rep.analyze(base, [pair(1, a), pair(2, _rc(b))])
        got = next(x for x in row if x["word"] == S and x["owner"] == T)
        self.assertEqual(got["starts"], 2)
        x, events = rep.call(base, row)
        self.assertIn((T, S), edges(x))
        self.assertNotIn((CORE, q), edges(x))
        self.assertTrue(any(e["action"] == "nested duplicate" for e in events))
        y, events = rep.call(base, rep.analyze(base, [pair(1, a), pair(2, a)]))
        self.assertEqual(y, base)

    def test_uncertain_parent(self):
        base = make([CORE, T], {(CORE, S)})
        v = dict(
            word=random_word(5345),
            owner=T,
            unambiguous=False,
            starts=2,
            clean=2,
            margin=4,
            rivals=[],
        )
        self.assertEqual(rep.call(base, [v]), (base, []))
        v.update(unambiguous=True, starts=1, clean=1, margin=1)
        self.assertEqual(rep.call(base, [v], relax=True), (base, []))
        v["margin"] = 6
        self.assertIn(v["word"], rep.call(base, [v], relax=True)[0]["spacer"])

    def test_complete_retention(self):
        before = make([CORE], {(CORE, S)})
        other = make([CORE], {(CORE, S), (CORE, random_word(33884))})
        after = make([T], {(T, S)})
        output = finalize(
            dict(chosen=before, retain=other), after, dict(cuts=[{}], placements=[])
        )
        self.assertEqual(edges(output["retain"]), edges(other) | edges(after))
        self.assertEqual(len(output["changes"]), 2)
        self.assertTrue(all(x["shared"] for x in output["changes"]))
        with self.assertRaises(ValueError):
            finalize(
                dict(chosen=before, retain=other), after, dict(cuts=[], placements=[])
            )
