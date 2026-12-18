"""Weighted, stratified bootstrap forests for repeat and spacer error risk.

Trees use random feature subsets and weighted Gini reduction on a small
training-only grid. Leaves estimate error frequency with two observations
of shrinkage toward the training prevalence. Scores are ranking statistics.
"""

from bisect import bisect_left
import math
import random

FORMAT = "zuck78-fp-forest-v1"
TREES = 48
DEPTH = 7


def _vector(row, fields):
    if len(row) != len(fields) or any(k not in row for k in fields):
        raise ValueError("Feature schema mismatch")
    values = [float(row[k]) for k in fields]
    if not all(map(math.isfinite, values)):
        raise ValueError("Nonfinite feature")
    return values


def _grid(values):
    """Include sparse tails and all low-cardinality cutoffs."""
    ordered = sorted(values)
    if ordered[0] == ordered[-1]:
        return []
    unique = set(ordered)
    if len(unique) <= 33:
        return sorted(unique)[:-1]
    n = len(ordered)
    cuts = {ordered[(n - 1) * i // 32] for i in range(32)}
    for divisor in (100, 400):
        cuts.update((ordered[n // divisor], ordered[n - 1 - n // divisor]))
    cuts.discard(ordered[-1])
    return sorted(cuts)


def fit(X, y, weights, seed):
    """Fit on numeric row dictionaries with 1 for an error and 0 for a match.

    Zero weight rows influence neither the bins nor the bootstrap. Weights
    scale the split objective and the leaf estimates, never the sampling.
    """
    if not X or not len(X) == len(y) == len(weights):
        raise ValueError("Need aligned, nonempty training data")
    if not isinstance(seed, int):
        raise ValueError("Integer seed required")
    fields = sorted(X[0])
    if not fields or not all(isinstance(k, str) for k in fields):
        raise ValueError("Need named numeric features")
    rows, labels, mass = [], [], []
    for x, target, weight in zip(X, y, weights, strict=True):
        weight = float(weight)
        if not math.isfinite(weight) or weight < 0 or target not in (0, 1):
            raise ValueError("Invalid weight or non-binary target")
        if weight:
            rows.append(_vector(x, fields))
            labels.append(int(target))
            mass.append(weight)
    n = len(rows)
    if not n:
        raise ValueError("No positive training weights")
    scale = max(mass)
    mass = [w / scale for w in mass]
    total = math.fsum(mass)
    mass = [w * n / total for w in mass]
    if min(mass) <= 0:
        raise ValueError("Weight range too large")
    strata = [[i for i, t in enumerate(labels) if t == c] for c in (0, 1)]
    prior = math.fsum(mass[i] for i in strata[1]) / math.fsum(mass)
    model = dict(format=FORMAT, fields=fields, n=n, prior=prior, seed=seed, trees=[])
    rng = random.Random(seed)
    min_leaf = max(1, min(8, n // 50))
    features = []
    for j in range(len(fields)):
        values = [r[j] for r in rows]
        grid = _grid(values)
        if grid:
            codes = bytes(bisect_left(grid, x) for x in values)
            features.append((j, grid, codes))
    if not features or not all(strata):
        model["trees"].append(prior)
        return model
    mtry = min(len(features), max(3, math.isqrt(len(features))))

    def tree(ids, depth):
        count = len(ids)
        err = math.fsum(mass[i] for i in ids if labels[i])
        ok = math.fsum(mass[i] for i in ids if not labels[i])
        weight = err + ok
        leaf = (err + 2.0 * prior) / (weight + 2.0)
        if depth >= DEPTH or count < 2 * min_leaf or not err or not ok:
            return leaf
        best, split = 0.0, None
        for j, grid, codes in rng.sample(features, mtry):
            counts = [0] * (len(grid) + 1)
            hist = [[0.0] * len(counts) for _ in range(2)]
            for i in ids:
                code = codes[i]
                counts[code] += 1
                hist[labels[i]][code] += mass[i]
            left_n = 0
            left_ok = left_err = 0.0
            for b, cutoff in enumerate(grid):
                if not counts[b]:
                    continue
                left_n += counts[b]
                left_ok += hist[0][b]
                left_err += hist[1][b]
                if left_n < min_leaf:
                    continue
                if count - left_n < min_leaf:
                    break
                left = left_ok + left_err
                right = weight - left
                if right <= 0:
                    break
                # Weighted binary Gini gain up to a constant at this node.
                gain = (left_err * ok - left_ok * err) ** 2 / (left * right)
                if gain > best:
                    best = gain
                    split = j, cutoff, codes, b
        if split is None:
            return leaf
        j, cutoff, codes, b = split
        children = ([], [])
        for i in ids:
            children[codes[i] > b].append(i)
        return [j, cutoff, *(tree(child, depth + 1) for child in children)]

    for _ in range(TREES):
        ids = [rng.choice(part) for part in strata for _ in range(len(part))]
        model["trees"].append(tree(ids, 0))
    return model


def predict(model, feature_dict):
    """Return a finite FP risk in [0,1] from a fitted or JSON-loaded model."""
    if model.get("format") != FORMAT or not model.get("trees"):
        raise ValueError("Invalid error forest")
    values = _vector(feature_dict, model["fields"])
    risks = []
    for node in model["trees"]:
        while isinstance(node, list):
            j, cut, lo, hi = node
            if not 0 <= j < len(values) or not math.isfinite(cut):
                raise ValueError("Invalid tree split")
            node = lo if values[j] <= cut else hi
        if not 0 <= node <= 1:
            raise ValueError("Invalid leaf risk")
        risks.append(node)
    return math.fsum(risks) / len(risks)
