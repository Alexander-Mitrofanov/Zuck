"""Look up previously skipped terminal overlaps from complete, matching repeats."""

from collections import defaultdict
from polish91 import _rc, _orientation
from overlaps import neighbors
from context14 import flanks

EDGE = 9


def expand(words, by, frames):
    # Index both possible orientations including all eligible competing words.
    # A sequence missing part of the target may cover its left or right edge.
    edges = defaultdict(set)
    contexts = defaultdict(set)
    for s, r in words:
        for rev, w in [(False, s), (True, _rc(s))]:
            for side, u in enumerate([w, w[::-1]]):
                for seed in neighbors(u[:EDGE]):
                    edges[seed].add((r, side, s, rev))
        for row in by[s]:
            f, i, lo, w, q, h, g = row
            if (
                len(w) < 20
                or (bool(h) == bool(g))
                or sum(a != b for a, b in zip(w, s[lo:])) > 1
            ):
                continue
            for side, a in enumerate(flanks(s, r, row, frames, bool(g))):
                if len(a) == 12 and not a.strip("ACGT"):
                    seed = a if side else a[::-1]
                    if g:
                        seed = _rc(seed)
                    contexts[seed].add((r, side ^ bool(g), s, bool(g), f))
    edge, bridge = defaultdict(set), defaultdict(set)
    if not edges:
        return edge, bridge
    for f, frags in frames.items():
        for seq, qual in frags:
            possible = defaultdict(dict)
            # Index the end of each mate for both types of short overlap. The
            # terminal read alone does not determine the length of the target.
            for k in range(len(seq) - EDGE + 1):
                word = seq[k : k + EDGE]
                for r, side, s, rev in edges.get(word, ()):
                    if not side:
                        possible[k, 0][r, s, rev] = False
                for r, side, s, rev in edges.get(word[::-1], ()):
                    if side:
                        possible[k + EDGE, 1][r, s, rev] = False
                for r, side, s, rev, source in contexts.get(seq[k : k + 12], ()):
                    if f != source:
                        b = k - len(r) if side else k + 12 + len(r)
                        possible[b, side][r, s, rev] = True
            for (bound, side), placements in possible.items():
                viable = []
                for (r, s, rev), assisted in placements.items():
                    a = bound if side else bound - len(r)
                    if a < 0 or a + len(r) > len(seq):
                        continue
                    owner = seq[a : a + len(r)]
                    if owner.strip("ACGT") or 10 * sum(
                        c != b for c, b in zip(r, owner)
                    ) > len(r):
                        continue
                    i = bound - len(s) if side else bound
                    if rev:
                        x, y = _rc(seq), qual[::-1]
                        i = len(seq) - i - len(s)
                    else:
                        x, y = seq, qual
                    lo = max(0, -i)
                    hi = min(len(s), len(x) - i)
                    if hi <= lo:
                        continue
                    w = x[i + lo : i + hi]
                    if w.strip("ACGT"):
                        continue
                    d = sum(a != b for a, b in zip(w, s[lo:hi], strict=True))
                    if d > 1 + len(w) // 10:
                        continue
                    row = (
                        f,
                        i,
                        lo,
                        w,
                        y[i + lo : i + hi],
                        *_orientation(x, i + lo, i + hi, r),
                    )
                    viable.append((s, row, assisted))
                if len(viable) == 1:
                    s, row, assisted = viable[0]
                    if row not in by[s]:
                        (bridge if assisted else edge)[s].add(row)
    return edge, bridge
