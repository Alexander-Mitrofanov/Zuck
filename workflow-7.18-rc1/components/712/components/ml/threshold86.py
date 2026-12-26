"""Choose frozen review thresholds from out-of-fold support scores for one target.

Keep a call at or above the threshold. Preservation uses max(strict, broad).
The other tiers use strict alone. Their recall constraints refer to the fraction
of exact agreed matches already discovered. Precision-tier F1 counts only
positives among the original calls, excluding all pre-discovery false negatives.
Full benchmark recall and F1 must be recomputed against the reference inventory.
"""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction


_GRID = tuple(i / 100 for i in range(101))
_FIELDS = frozenset(("library", "fold", "agreed", "used", "strict", "broad"))


def _validate(row, number, libraries):
    if not isinstance(row, dict) or not _FIELDS.issubset(row):
        raise ValueError(f"Missing evidence at row {number}")
    library, fold = row["library"], row["fold"]
    if not isinstance(library, str) or not library.strip():
        raise ValueError(f"Invalid library at row {number}")
    if type(fold) is not int or fold < 0:
        raise ValueError(f"Invalid fold at row {number}")
    if libraries.setdefault(library, fold) != fold:
        raise ValueError(f"Library {library} appears in multiple folds")
    for field in ("agreed", "used"):
        value = row[field]
        if not isinstance(value, int) or value not in (0, 1):
            raise ValueError(f"Invalid {field} label at row {number}")
    if row["agreed"] > row["used"]:
        raise ValueError(f"Agreed match marked unused at row {number}")
    for field in ("strict", "broad"):
        value = row[field]
        if type(value) not in (float, int) or not 0 <= value <= 1:
            raise ValueError(f"Invalid {field} score at row {number}")


def _bin(score):
    # Multiplication by 100 followed by truncation can misclassify grid ties.
    return bisect_right(_GRID, score) - 1


def choose(rows):
    """Return preserve, balanced and precision cutoffs on the 0.01 grid.

    Every library must stay in one fold. The caller supplies one record per
    predicted type in that library. Folds without agreed calls still contribute
    false positives. A tier with no examples of its positive class keeps all.
    """
    libraries = {}
    positives = Counter()
    by_score = defaultdict(Counter)
    negatives = Counter()
    lowest_used = len(_GRID)
    lowest_unused = len(_GRID)
    for number, row in enumerate(rows, 1):
        _validate(row, number, libraries)
        i = _bin(row["strict"])
        if row["agreed"]:
            positives[row["fold"]] += 1
            by_score[i][row["fold"]] += 1
        else:
            negatives[i] += 1
        support = _bin(max(row["strict"], row["broad"]))
        if row["used"]:
            lowest_used = min(lowest_used, support)
        else:
            lowest_unused = min(lowest_unused, support)

    # Withholding is monotone. The highest zero-loss cutoff withholds the
    # most unused calls. Give the weakest protected call one extra grid step.
    preserve = 0
    if lowest_used < len(_GRID) and lowest_unused < lowest_used:
        preserve = max(0, lowest_used - 1)

    total = sum(positives.values())
    if not total:
        return dict(preserve=_GRID[preserve], balanced=0.0, precision=0.0)

    retained = Counter()
    fp = 0
    balanced = []
    precision = []
    for i in range(len(_GRID) - 1, -1, -1):
        retained.update(by_score[i])
        fp += negatives[i]
        tp = sum(retained.values())
        if 100 * tp >= 98 * total and all(
            100 * retained[f] >= 95 * n for f, n in positives.items()
        ):
            balanced.append((fp, -tp, i))
        if 100 * tp >= 90 * total and all(
            100 * retained[f] >= 80 * n for f, n in positives.items()
        ):
            f1 = Fraction(2 * tp, total + tp + fp)
            precision.append((-f1, -tp, i))

    # Zero is always feasible. Every balanced point satisfies precision's
    # retention constraints, so a nested choice always exists as well.
    balanced_i = min(balanced)[2]
    precision_i = min(item for item in precision if item[2] >= balanced_i)[2]
    return dict(
        preserve=_GRID[preserve],
        balanced=_GRID[balanced_i],
        precision=_GRID[precision_i],
    )
