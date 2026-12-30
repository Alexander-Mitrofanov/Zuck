"""Indexed exact containment and partial overhangs equivalent to the exhaustive first-pass comparison."""

from collections import defaultdict
from fastdetect17 import eligible, strength
from polish91 import _rc
from rivalfast import relative


def neighborhoods(keys):
    if len(keys) > 4096:
        raise ValueError("Too many overlapping candidates")
    index = {}
    left = defaultdict(list)
    right = defaultdict(list)
    graph = {r: set() for r in keys}
    widths = sorted(set(map(len, keys)))
    for r in keys:
        for t in (r, _rc(r)):
            index[t] = r
            for i in range(1, 5):
                left[t[i:]].append(r)
                right[t[:-i]].append(r)
    for r in keys:
        n = len(r)
        possible = set()
        # Internal substring matches. Directionally symmetric through the reverse index.
        for w in widths:
            if w >= n:
                break
            for i in range(n - w + 1):
                u = index.get(r[i : i + w])
                if u:
                    possible.add(u)
        # One overhang is possible on the shorter string in each orientation.
        for i in range(15, n):
            possible.update(left.get(r[:i], ()))
            possible.update(right.get(r[-i:], ()))
        for t in possible:
            if t != r and len(t) <= n:
                graph[r].add(t)
                graph[t].add(r)
    return graph


def features(raw):
    keys = sorted(t for t, v in raw.items() if eligible(v, depth=2, ends=0, diverse=1))
    graph = neighborhoods(keys)
    ranks = {k: strength(raw[k]) for k in keys}
    for t in keys:
        v = raw[t]
        neighbors = sorted(graph[t])
        rc = _rc(t)
        sub = [x for x in neighbors if x in t or x in rc]
        sup = [x for x in neighbors if t in x or rc in x]

        def rival(group):
            return max(group, key=ranks.__getitem__, default=None)

        n = v["words"]
        row = {
            k: v[k]
            for k in ("pairs", "words", "ends", "both", "letters", "diverse", "length")
        }
        row.update(
            contacts=max(v["left"], v["right"]),
            any_div=max(v["before"], v["after"]),
            cc=min(v["left_max"], v["right_max"]),
            dominance=max(v["left_max"], v["right_max"]),
            end_rate=v["ends"] / n,
            dual_rate=v["both"] / n,
            purity=v["both"] / max(1, v["ends"]),
            tags=len(neighbors),
            narrow=len(sub),
            wider=len(sup),
            ranks=sum(ranks[x] > ranks[t] for x in neighbors),
            active=sum(raw[x]["ends"] > 0 for x in neighbors),
        )
        for name, group in [("near", neighbors), ("core", sub), ("long", sup)]:
            k = rival(group)
            u = raw[k] if k else dict.fromkeys(v, 0)
            for tag, b in relative(v, u).items():
                row[name + "_" + tag] = b
        yield t, row
