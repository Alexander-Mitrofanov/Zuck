"""Exact comparison of large context inventories in bounded blocks.

Every unordered pair of blocks appears once. A neighborhood only depends on the
two candidate strings, never on a third candidate. The original implementation
continues to process every small inventory without any data reduction.
"""

from itertools import combinations
from rank19 import SPLIT, context_row, rival_features
from branch19 import anchors, evidence, detail
from fastdetect17 import native, candidates
from gate18 import screened
from runfast import rank, owners
from runrapid import require
from swiftorder import neighborhoods
from polish91 import _rc

CHUNK = 1024
MAX_SPELLINGS = 32768
MAX_DIRECTED = 4000000


def batches(keys, chunk=CHUNK):
    if not 1 <= chunk <= 2048 or len(keys) > MAX_SPELLINGS:
        raise ValueError("Context inventory outside blocked comparison limits")
    groups = [keys[i : i + chunk] for i in range(0, len(keys), chunk)]
    if len(groups) < 2:
        return neighborhoods(keys)
    graph = {r: set() for r in keys}
    directed = 0
    for a, b in combinations(groups, 2):
        matches = neighborhoods(a + b)
        for t, peers in matches.items():
            previous = len(graph[t])
            graph[t].update(peers)
            directed += len(graph[t]) - previous
            if directed > MAX_DIRECTED:
                raise ValueError("Too many context relations")
        del matches
    return graph


def compare_all(base, chunk=CHUNK):
    graph = batches(sorted(base), chunk)
    result = {}
    for t, x in sorted(base.items()):
        rc = _rc(t)
        peers = sorted(graph[t])
        sub = [s for s in peers if s in t or s in rc]
        sup = [s for s in peers if t in s or rc in s]
        extra = {}
        for name, ids in [("shorter", sub), ("longer", sup)]:
            extra[name + "_count"] = len(ids)
            for tag in SPLIT:
                v = x[tag]
                best = max((base[u][tag] for u in ids), default=0)
                extra[name + "_" + tag] = (v - best) / (1 + max(best, v))
        extra.update(
            alternatives=len(peers),
            competitive=sum(
                base[u]["balanced"] >= x["balanced"] and base[u]["words"] >= x["words"]
                for u in peers
            ),
            strongest=max((base[u]["prior"] for u in peers), default=0),
            near_better=sum(base[u]["prior"] > x["prior"] for u in peers),
        )
        result[t] = dict(x, **extra)
    return result


def entries(raw, conf, kept, info):
    null = detail([], [], "", "", True)
    base = {
        t: context_row(t, d, raw, conf.get(t, 0), t in kept) for t, d in info.items()
    }
    for t, p in conf.items():
        if p >= 0.015 and t not in base:
            base[t] = context_row(t, null, raw, p, t in kept)
    if len(base) <= 4096:
        return rival_features(base)
    return compare_all(base)


def collect(exe, index, paths, settings, model, gate):
    n, discovery, lines = native(exe, paths)
    raw = candidates(lines)
    old = rank(raw, model["owner"])
    selected = owners(old, settings["repeat"])
    kept, base = screened(selected, old, raw, gate["config"], gate["model"])
    keys, meta = anchors(lines)
    if keys:
        total, retrieved, records = native(index, paths, keys)
        require(n == total, "Context pair count")
        info, stats = evidence(raw, old, keys, records)
    else:
        retrieved = 0
        info, stats = evidence(raw, old, [], [])
    features = entries(raw, old, set(kept), info)
    require(set(kept) <= set(selected) <= set(features), "Missing original option")
    return (
        dict(pairs=n, discovery=discovery, context_pairs=retrieved, **meta, **stats),
        raw,
        old,
        selected,
        kept,
        base,
        features,
    )
