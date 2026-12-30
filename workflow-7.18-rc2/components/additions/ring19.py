"""Evaluate alternate placements of a boundary on an otherwise unchanged text."""

from collections import defaultdict
from polish91 import _rc

CONTEXT = (
    "min_choices",
    "min_diversity",
    "min_minor",
    "min_fraction",
    "min_retention",
    "max_conflict",
    "unique",
    "combinations",
    "replicated",
    "pairs",
    "words",
    "sufficient",
    "agreement",
    "span_fraction",
    "spanning",
    "ends",
    "both",
    "competitive",
    "balanced",
)
RIVAL = (
    "owner_score",
    "intact",
    "margin",
    "starts",
    "mincov",
    "unique",
    "weighted",
    "full",
    "r_diverse",
)


def smallest(s):
    """Least lexicographic cyclic rotation, allowing a shorter period."""
    if not s:
        return s
    n = len(s)
    t = s + s
    a, b, k = 0, 1, 0
    while a < n and b < n and k < n:
        u, v = t[a + k], t[b + k]
        if u == v:
            k += 1
            continue
        if u > v:
            a += k + 1
            if a == b:
                a += 1
        else:
            b += k + 1
            if a == b:
                b += 1
        k = 0
    j = min(a, b)
    return t[j : j + n]


def rings(r, s):
    return {min(smallest(x), smallest(_rc(x))) for x in (r + s, r + _rc(s))}


def rivals(rows):
    by = defaultdict(set)
    for row in rows:
        by[len(row["owner"]) + len(row["word"])].add(row["owner"])
    group = defaultdict(list)
    for i, row in enumerate(rows):
        r, s = row["owner"], row["word"]
        if len(by[len(r) + len(s)]) < 2:
            continue
        for key in rings(r, s):
            group[key].append(i)
    graph = [set() for _ in rows]
    for ids in group.values():
        for i in ids:
            graph[i].update(j for j in ids if rows[i]["owner"] != rows[j]["owner"])
    return graph


def vector(rows, owner, original, rich=True):
    if len(original) != len(rows):
        raise ValueError("Missing interval scores")
    competitors = rivals(rows) if rich else None
    for i, row in enumerate(rows):
        p = original[i]
        value = dict(row["f"], old_interval=p)
        if rich:
            r = row["owner"]
            context = owner[r]
            for k in CONTEXT:
                value["context_" + k] = context[k]
            group = competitors[i]
            value.update(
                alternatives=len(group),
                nested_long=sum(len(rows[j]["owner"]) > len(r) for j in group),
                competing_delta=p - max((original[j] for j in group), default=0),
            )
            for k in RIVAL:
                val = row["f"][k]
                other = max((rows[j]["f"][k] for j in group), default=0)
                value["compete_" + k] = (val - other) / (1 + max(abs(val), abs(other)))
            for k in ("balanced", "min_diversity", "min_fraction", "pairs", "words"):
                val = context[k]
                other = max((owner[rows[j]["owner"]][k] for j in group), default=0)
                value["evidence_" + k] = (val - other) / (1 + max(abs(val), abs(other)))
        yield value


def blend(original, alt, w):
    if not 0 <= w <= 1:
        raise ValueError("Invalid weight")
    if w == 0:
        return list(original)
    if w == 1:
        return list(alt)
    return [(1 - w) * x + w * y for x, y in zip(original, alt, strict=True)]
