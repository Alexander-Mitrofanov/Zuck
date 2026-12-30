"""Operating-point regressions using small synthetic score tables."""

import unittest

from threshold86 import choose


def observation(strict, agreed=1, fold=0, **extra):
    row = dict(
        library=f"group-{fold}",
        fold=fold,
        agreed=agreed,
        used=agreed,
        strict=strict,
        broad=0.0,
    )
    row.update(extra)
    return row


def sample(high, low, negatives=50, other_high=0):
    return (
        [observation(0.9)] * high
        + [observation(0.2)] * low
        + [observation(0.4, agreed=0)] * negatives
        + [observation(0.9, fold=1)] * other_high
    )


class Thresholds(unittest.TestCase):
    def test_keep_all(self):
        for rows in ([], [observation(0)], [observation(1)], [observation(0.3, 0)]):
            with self.subTest(rows=rows):
                self.assertEqual(
                    choose(rows), dict(preserve=0.0, balanced=0.0, precision=0.0)
                )

    def test_only_broad_support(self):
        rows = [observation(0.05, 0, used=1, broad=0.8), observation(0.1, 0)]
        self.assertEqual(choose(rows), dict(preserve=0.79, balanced=0.0, precision=0.0))

    def test_preserve_uses_stronger_head_and_weakest_used_call(self):
        rows = [
            observation(0.8),
            observation(0.1, 0, fold=1, used=1, broad=0.537),
            observation(0.1, 0),
            observation(0.2, 0, broad=0.99),
        ]
        self.assertEqual(choose(rows)["preserve"], 0.52)
        self.assertEqual(choose(list(reversed(rows))), choose(rows))

    def test_grid_equality_and_margin(self):
        rows = [observation(0.29), observation(0.28, 0)]
        self.assertEqual(
            choose(rows), dict(preserve=0.28, balanced=0.29, precision=0.29)
        )

    def test_tied_weakest_positive(self):
        rows = [observation(0.27), observation(0.27, 0)]
        self.assertEqual(choose(rows), dict(preserve=0.0, balanced=0.0, precision=0.0))

    def test_zero_positive_fold_contributes_fp(self):
        rows = [observation(1), observation(0.99, agreed=0, fold=1)]
        self.assertEqual(choose(rows), dict(preserve=0.99, balanced=1.0, precision=1.0))

    def test_balanced_pooled_boundary(self):
        self.assertEqual(choose(sample(98, 2))["balanced"], 0.41)
        self.assertEqual(choose(sample(97, 3))["balanced"], 0.0)

    def test_balanced_fold_boundary(self):
        self.assertEqual(choose(sample(19, 1, other_high=80))["balanced"], 0.41)
        self.assertEqual(choose(sample(18, 1, other_high=81))["balanced"], 0.0)

    def test_balanced_tie_keeps_more_matches(self):
        rows = sample(98, 2, negatives=0) + [observation(0.1, agreed=0)]
        self.assertEqual(choose(rows)["balanced"], 0.11)

    def test_precision_pooled_boundary(self):
        self.assertEqual(choose(sample(90, 10))["precision"], 0.41)
        self.assertEqual(choose(sample(89, 11))["precision"], 0.0)

    def test_precision_fold_boundary(self):
        self.assertEqual(choose(sample(4, 1, other_high=15))["precision"], 0.41)
        self.assertEqual(choose(sample(3, 1, other_high=16))["precision"], 0.0)

    def test_precision_f1_tie_keeps_more_matches(self):
        # 10 TP and 10 FP vs 9 TP and 8 FP both give conditional F1 of 2/3.
        rows = sample(9, 1, negatives=2) + [observation(1, agreed=0)] * 8
        self.assertEqual(choose(rows)["precision"], 0.0)

    def test_precision_nested_even_when_lower_cut_has_higher_f1(self):
        rows = sample(98, 2, negatives=1)
        self.assertEqual(choose(rows)["balanced"], 0.41)
        self.assertEqual(choose(rows)["precision"], 0.41)

    def test_invalid_evidence(self):
        for row in [
            None,
            {},
            observation(0.5, library=" "),
            observation(0.5, fold=-1),
            observation(0.5, fold=0.5),
            observation(0.5, agreed=2),
            observation(0.5, used=0),
            observation(0.5, used="1"),
            observation("0.5"),
            observation(-0.1),
            observation(1.01),
            observation(float("nan")),
            observation(0.8, broad=float("inf")),
        ]:
            with self.subTest(row=row), self.assertRaises(ValueError):
                choose([row])

    def test_library_split(self):
        with self.assertRaises(ValueError):
            choose([observation(0.1, fold=k, library="L") for k in (0, 1)])


if __name__ == "__main__":
    unittest.main()
