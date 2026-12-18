"""Post hoc diagnostic for a short repeat shared by different longer repeat families.

This analysis never modifies a primary 7.12 result. It looks for a recurring
overhang that distinguishes two or more longer owners at the same repeat gap.
"""

from collections import Counter, defaultdict
from polish91 import _canon, _rc
from evidence12 import owners


def splits(chosen):
    by = defaultdict(set)
    own = owners(chosen)
    for s, rs in own.items():
        for r in rs:
            by[r].add(s)
    possible = defaultdict(list)
    nested = defaultdict(set)
    for r in by:
        if len(by[r]) < 8 or len(r) < 19 or r.strip("ACGT"):
            continue
        for t in by:
            gap = len(t) - len(r)
            if not (3 <= gap <= 12 and len(by[t]) >= 2) or t.strip("ACGT"):
                continue
            placements = [
                i for v in (r, _rc(r)) for i in range(gap + 1) if t.startswith(v, i)
            ]
            if len(placements) != 1:
                continue
            i = placements[0]
            possible[r, gap].append((t, t[i + len(r) :], t[:i]))
            nested[t].add(r)
    proposals = defaultdict(list)
    for (r, gap), paths in possible.items():
        if len(paths) < 2 or any(len(nested[t]) > 1 for t, _, _ in paths):
            continue
        votes = {}
        for s in by[r]:
            if own[s] != {r} or len(s) - gap < 20 or s.strip("ACGT"):
                continue
            opts = {
                (t, _canon(w[len(h) : len(w) - len(prefix)]))
                for t, h, prefix in paths
                for w in (s, _rc(s))
                if w.startswith(h) and w.endswith(prefix)
            }
            if len(opts) == 1:
                votes[s] = next(iter(opts))
        sizes = Counter(t for t, x in votes.values())
        if sum(n >= 5 for n in sizes.values()) < 2 or 5 * len(votes) < 4 * len(by[r]):
            continue
        proposals[r].append(
            {
                s: (t, x)
                for s, (t, x) in votes.items()
                if sizes[t] >= 5 and (x not in own or own[x] == {t})
            }
        )
    moves = {
        s: pair
        for opts in proposals.values()
        if len(opts) == 1
        for s, pair in opts[0].items()
    }
    targets = defaultdict(set)
    for t, x in moves.values():
        targets[x].add(t)
    return {
        s: (t, x)
        for s, (t, x) in moves.items()
        if s not in targets and len(targets[x]) == 1
    }
