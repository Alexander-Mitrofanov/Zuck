"""Reconcile repeated evidence within one 7.10 library, retaining a reversible ledger."""

from collections import defaultdict, Counter
from features11 import inspect
from polish91 import _canon, _rc


def indexing(c):
    by = defaultdict(set)
    owners = defaultdict(set)
    for v in c["links"]:
        by[v["repeat"]].add(v["spacer"])
        owners[v["spacer"]].add(v["repeat"])
    if sorted(owners) != sorted(c["spacer"]):
        raise ValueError("Invalid links")
    return by, owners


def recut(c):
    """If a truncated family tiles spacers from longer repeats, restore the junctions.

    Evaluate each proposed length separately, using the missing suffix of the
    upstream repeat and prefix of the downstream repeat, in the same orientation.
    """
    by, owners = indexing(c)
    moves = {}
    for r, seqs in sorted(by.items()):
        if len(seqs) < 8 or len(r) < 19 or r.strip("ACGT") or _rc(r) == r:
            continue
        buckets = defaultdict(list)
        for t in c["repeat"]:
            gap = len(t) - len(r)
            if not (3 <= gap <= 12 and len(by[t]) >= 3 and not t.strip("ACGT")):
                continue
            placements = [
                i
                for strand in (r, _rc(r))
                for i in range(gap + 1)
                if t.startswith(strand, i)
            ]
            if len(placements) != 1:
                continue
            pos = placements[0]
            buckets[gap].append((t, t[pos + len(r) :], t[:pos]))
        families = []
        for gap, targets in sorted(buckets.items()):
            mapping = {}
            for s in sorted(seqs):
                if len(s) - gap < 20 or s.strip("ACGT") or owners[s] != {r}:
                    continue
                choices = {
                    (t, _canon(w[len(h) : len(w) - len(prefix)]))
                    for t, h, prefix in targets
                    for w in (s, _rc(s))
                    if w.startswith(h) and w.endswith(prefix)
                }
                if len(choices) == 1:
                    mapping[s] = next(iter(choices))
            if 10 * len(mapping) < 9 * len(seqs):
                continue
            # At least eight independent spacer contexts must specify the same
            # omitted repeat length. Rare alternative contexts are kept.
            count = Counter(t for t, x in mapping.values())
            if len({x for t, x in mapping.values()}) < 8:
                continue
            families.append(
                {
                    s: (t, x)
                    for s, (t, x) in mapping.items()
                    if count[t] >= 4 and (x not in owners or owners[x] == {t})
                }
            )
        if len(families) == 1:
            moves.update(families[0])
    # Don't allow a recut to link unrelated families or to start another recut.
    destinations = defaultdict(set)
    for t, x in moves.values():
        destinations[x].add(t)
    return {
        s: (t, x)
        for s, (t, x) in moves.items()
        if s not in destinations and destinations[x] == {t}
    }


def apply(c, moves):
    links = sorted(
        {moves.get(v["spacer"], (v["repeat"], v["spacer"])) for v in c["links"]}
    )
    return dict(
        repeat=list(c["repeat"]),
        spacer=sorted({s for _, s in links}),
        links=[
            dict(repeat=r, spacer=s, repeat_primary=int(r in c["repeat"]))
            for r, s in links
        ],
    )


def decision(v, assemble=True):
    word = v["consensus"]
    if "N" in word or _rc(word) == word:
        return "incomplete"
    target = v["summary"][word]
    if v["conflicts"] or min(v["orientations"]) or max(v["orientations"]) < 2:
        return "context"
    if any(2 * m[c] <= sum(m.values()) for m, c in zip(v["counts"], word, strict=True)):
        return "tie"
    if any(
        max([n for base, n in m.items() if base != c], default=0) > 1
        for m, c in zip(v["counts"], word, strict=True)
    ):
        return "replicated_alternative"
    children = [v["summary"][w] for w in v["words"] if w != word]
    if any(
        z["full"] != 1 or max(z["hooks"]) != 1 or len(z["diff"]) > 2 for z in children
    ):
        return "phased_alternative"
    if target["full"]:
        if max(target["hooks"]) < 1:
            return "unsupported"
        return "retain" if word in v["words"] else "restore"
    # All columns independently supported, and no variant repeats. Only
    # permit assembly when the errors occupy disjoint positions.
    if (
        not assemble
        or len(children) < 3
        or min(m[c] for m, c in zip(v["counts"], word, strict=True)) < 2
    ):
        return "unseen"
    positions = [i for z in children for i in z["diff"]]
    if len(positions) != len(set(positions)) or any(
        len(z["diff"]) > 1 for z in children
    ):
        return "unseen"
    return "assemble"


def reconcile(c, clusters, assemble=True):
    eligible = []
    by, owners = indexing(c)
    log = []
    for v in clusters:
        dest = _canon(v["consensus"])
        reason = decision(v, assemble)
        family = {_canon(w) for w in v["words"]}
        if not family <= by[v["owner"]]:
            raise ValueError("Mismatched evidence")
        if dest in owners and dest not in family:
            reason = "other_owner"
        row = dict(
            reason=reason,
            proposal=dest,
            owner=v["owner"],
            family=sorted(family),
            accepted=0,
        )
        log.append(row)
        if reason in ("retain", "restore", "assemble"):
            eligible.append(row)
    counts = Counter(r["proposal"] for r in eligible)
    moves = {}
    for row in eligible:
        dest = row["proposal"]
        if counts[dest] > 1:
            row["reason"] = "collision"
            continue
        row["accepted"] = 1
        moves.update({s: (row["owner"], dest) for s in row["family"] if s != dest})
    if moves.keys() & {s for _, s in moves.values()}:
        raise ValueError("Chain")
    return moves, log


def refine(c, reads, boundaries=True, competition=True, assemble=True):
    first = recut(c) if boundaries else {}
    mid = apply(c, first)
    clusters = inspect(mid, reads) if competition else []
    moves, log = reconcile(mid, clusters, assemble)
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
