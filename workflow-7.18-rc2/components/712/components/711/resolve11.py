"""Frozen 7.11 rule. Require independent confirmation of inferred repeat ends."""

from collections import defaultdict
from competition11 import indexing, recut, apply, decision
from features11 import inspect
from polish91 import _canon


def confirmed(c):
    # The first developmental rule over-collapsed alternative boundaries
    # supported by other annotations. Require multiple exact coincidences
    # with a single pre-existing longer family before moving any junction.
    by, owners = indexing(c)
    proposed = recut(c)
    anchors = defaultdict(set)
    sources = defaultdict(set)
    for s, (t, x) in proposed.items():
        r = next(iter(owners[s]))
        sources[r].add(t)
        if x in by[t]:
            anchors[t].add(x)
    return {
        s: (t, x)
        for s, (t, x) in proposed.items()
        if len(anchors[t]) >= 3
        and len(by[t]) >= 8
        and len(sources[next(iter(owners[s]))]) == 1
    }


def verdict(v):
    reason = decision(v, assemble=False)
    if reason != "unseen":
        return reason
    # The consensus is absent as a full read. Require two or more
    # independent votes throughout and disjoint, unreplicated differences.
    if max(v["orientations"]) < 3:
        return reason
    if min(m[c] for m, c in zip(v["counts"], v["consensus"], strict=True)) < 2:
        return reason
    positions = [i for w in v["words"] for i in v["summary"][w]["diff"]]
    return "assemble" if len(positions) == len(set(positions)) else reason


def finish(c, first, clusters):
    mid = apply(c, first)
    by, owners = indexing(mid)
    log = []
    incoming = defaultdict(list)
    for v in clusters:
        dest = _canon(v["consensus"])
        family = sorted(_canon(w) for w in v["words"])
        owner = v["owner"]
        if any(owners[s] != {owner} for s in family):
            raise ValueError("Mismatched evidence")
        reason = verdict(v)
        if dest in owners and dest not in family or dest in first:
            reason = "other_owner"
        row = dict(reason=reason, proposal=dest, owner=owner, family=family, accepted=0)
        log.append(row)
        if reason in ("retain", "restore", "assemble"):
            incoming[dest].append(row)
    moves = {}
    for dest, rows in incoming.items():
        if len(rows) > 1:
            for row in rows:
                row["reason"] = "collision"
            continue
        row = rows[0]
        row["accepted"] = 1
        moves.update({s: (row["owner"], dest) for s in row["family"] if s != dest})
    if moves.keys() & {s for _, s in moves.values()}:
        raise ValueError("Chain")
    result = apply(mid, moves)
    result["spacer_map"] = {
        s: moves.get(t, (r, t))[1]
        for s in c["spacer"]
        for r, t in [first.get(s, ("", s))]
        if s not in result["spacer"]
    }
    result["repeat_map"] = {}
    if not set(result["spacer_map"].values()) <= set(result["spacer"]):
        raise ValueError("Unresolved destination")
    return dict(
        chosen=result,
        evidence=dict(boundaries=first, clusters=clusters, decisions=log, moves=moves),
    )


def refine(c, reads):
    first = confirmed(c)
    return finish(c, first, inspect(apply(c, first), reads))
