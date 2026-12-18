"""Toy cases for the same-owner assembly proposal audit."""

import unittest

from alternative86 import alternatives


S, Q, R, T = "AAAC", "AAAG", "AAC", "ACC"


def candidate(q=Q, r=R, **updates):
    row = dict(
        sequence=q,
        repeat=r,
        decision="review",
        reason="near_prior",
        conflicts=1,
        stable=2,
        changed=0,
        direct=1,
        fragments=2,
        offsets=2,
        min_depth=2,
        anchor=19,
        edits=1,
        qmin=25,
        diversity=0.5,
    )
    return dict(row, **updates)


def score(**updates):
    return dict(dict(sequence=S, error_risk=0.1, disagreement_risk=0.5), **updates)


def inspect(rows, scores=None):
    return alternatives({S}, [(R, S, T)], rows, [score()] if scores is None else scores)


class Alternatives(unittest.TestCase):
    def test_tsv_and_native(self):
        def strings(row):
            return {k: str(v) for k, v in row.items()}

        native = inspect([candidate()])
        self.assertEqual(native, inspect([strings(candidate())], [strings(score())]))
        self.assertEqual(native[0]["suggest"], 1)
        self.assertEqual(
            (native[0]["sequence"], native[0]["proposal"], native[0]["repeat"]),
            (S, Q, R),
        )

    def test_reverse_strand(self):
        # Reverse complement of GTTA is TAAC, one change from AAAC.
        self.assertEqual(inspect([candidate("GTTA")])[0]["suggest"], 1)

    def test_original_owner_only(self):
        self.assertEqual(inspect([candidate(r=T)]), [])
        rows = alternatives({S}, [(R, S, T), (T, S, T)], [candidate()], [score()])
        self.assertEqual((rows[0]["owners"], rows[0]["suggest"]), (2, 0))
        clash = inspect([candidate(), candidate(r=T)])
        self.assertEqual((clash[0]["proposal_owners"], clash[0]["suggest"]), (2, 0))

    def test_different_length_multiple_mismatches_and_ambiguity(self):
        self.assertEqual(inspect([candidate(q) for q in ["AA", "AAGG", "AAAN", S]]), [])
        self.assertEqual(alternatives({S, Q}, [(R, S, T)], [candidate()], []), [])
        self.assertEqual(alternatives(set(), [], [], []), [])

    def test_missing_and_protected_scores(self):
        for scores in [
            [],
            [score(error_risk="")],
            [score(disagreement_risk=None)],
            [score(error_risk=0.099)],
            [score(disagreement_risk=0.499)],
        ]:
            with self.subTest(scores=scores):
                row = inspect([candidate()], scores)[0]
                self.assertEqual((row["supported"], row["suggest"]), (1, 0))
        self.assertEqual(inspect([candidate()], [])[0]["error_risk"], -1)

    def test_duplicate_rows_do_not_pool_support(self):
        rows = [candidate(offsets=1), candidate(fragments=1)]
        result = inspect(rows)
        self.assertEqual(result, inspect(rows[::-1]))
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]["supported"], 0)
        self.assertEqual(inspect(rows + [candidate()])[0]["suggest"], 1)

    def test_many_to_one_ambiguity(self):
        rows = alternatives(
            {S, "AAAA"},
            [(R, S, T), (R, "AAAA", R)],
            [candidate()],
            [score(), score(sequence="AAAA")],
        )
        self.assertEqual([r["originals"] for r in rows], [2, 2])
        self.assertFalse(any(r["suggest"] for r in rows))

    def test_one_to_many_ambiguity(self):
        rows = inspect([candidate(), candidate("AAAA")])
        self.assertEqual([r["alternatives"] for r in rows], [2, 2])
        self.assertFalse(any(r["suggest"] for r in rows))

    def test_each_gate(self):
        for name, value in dict(
            reason="weak_support",
            conflicts=0,
            stable=1,
            changed=1,
            direct=0,
            fragments=1,
            offsets=1,
            min_depth=1,
            anchor=18,
            edits=2,
            qmin=24,
            diversity=0.499,
        ).items():
            with self.subTest(name=name):
                self.assertEqual(inspect([candidate(**{name: value})])[0]["suggest"], 0)

    def test_bad_evidence(self):
        with self.assertRaises(ValueError):
            inspect([candidate()], [score(error_risk="nan")])
        with self.assertRaises(ValueError):
            inspect([candidate()], [score(), score()])
        with self.assertRaises(ValueError):
            inspect([candidate(fragments="1.5")])


if __name__ == "__main__":
    unittest.main()
