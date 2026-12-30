"""Evaluate alternate endpoint hypotheses without access to sample metadata."""

from branch19 import anchors, evidence, detail
from fastdetect17 import native, candidates
from gate18 import screened
from runfast import rank, owners
from runrapid import require, score
from swiftorder import neighborhoods
from polish91 import _rc

SPLIT = (
    "pairs",
    "words",
    "both",
    "ends",
    "copies",
    "min_minor",
    "min_fraction",
    "min_diversity",
    "min_retention",
    "balanced",
    "prior",
)


def context_row(r, d, raw, p, kept):
    v = raw.get(r)
    old = {
        k: (v[k] if v else 0)
        for k in ("pairs", "words", "ends", "both", "diverse", "letters")
    }
    mix = dict(d)
    mix.update({"legacy_" + k: v for k, v in old.items()})
    mix.update(
        origin=int(bool(v)),
        prior=p,
        screened=int(kept),
        width=len(r),
        balanced=min(12, d["min_minor"]) * d["min_diversity"] * d["pairs"],
        sufficient=min(d["min_diversity"], d["words"]),
        flanks=d["min_cover"] / max(1, d["max_cover"]),
        joint=d["combinations"] / max(1, d["min_choices"] * d["max_choices"]),
    )
    return mix


def rival_features(base):
    graph = neighborhoods(sorted(base))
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
    if len(base) > 4096:
        raise ValueError("Too many context hypotheses")
    return rival_features(base)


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


def proposal(x):
    return dict(
        pairs=max(2, x["pairs"]),
        words=max(2, x["words"]),
        ends=x["ends"],
        both=x["both"],
        letters=x["min_choices"],
        diverse=x["min_diversity"],
    )


def ratings(features, forest):
    return {t: score(forest, row) for t, row in features.items()}


def decide(x, p, rule):
    """Use a minimum amount of double-copy evidence for newly inferred owners."""
    if x["screened"] and (
        x["prior"] >= rule.get("protect", 2) or p >= rule.get("keep", rule["cut"])
    ):
        return True
    if p < rule["cut"]:
        return False
    if x["prior"] >= rule.get("rescue", 2):
        return True
    if rule.get("old", False) and not x["origin"]:
        return False
    return (
        x["words"] >= rule.get("words", 2)
        and x["pairs"] >= rule.get("pairs", 2)
        and x["min_diversity"] >= rule.get("diverse", 2)
        and x["min_choices"] >= rule.get("branches", 2)
        and x["unique"] >= rule.get("unique", 3)
    )


def select(raw, old, features, pred, rule):
    chosen = sorted(t for t, x in features.items() if decide(x, pred[t], rule))
    require(len(chosen) <= 2048, "Too many selected boundaries")
    values = {}
    props = {}
    for t in chosen:
        x = features[t]
        base = old.get(t, 0)
        if x["screened"]:
            weight = rule.get("weight", 1.0)
            p = (1 - weight) * base + weight * pred[t]
        else:
            p = pred[t]
        values[t] = max(0.40, p)
        props[t] = raw[t] if t in raw else proposal(x)
    return chosen, props, values
