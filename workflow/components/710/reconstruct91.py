"""Evaluate repeat boundaries and reconcile associated calls using one library."""

from collections import defaultdict, Counter
from polish91 import polish, _canon, _rc, _pairs


def make_input(sets, links, cuts, scores):
    prim = {k: sorted(set(sets[k])) for k in ("repeat", "spacer")}
    return dict(
        primary=prim,
        links=sorted([v["repeat"], v["spacer"]] for v in links),
        cuts={v["repeat"]: v for v in cuts},
        strength={
            v["sequence"]: float(v["strict"]) for v in scores if v["target"] == "repeat"
        },
    )


def context(payload):
    by = defaultdict(set)
    owners = defaultdict(set)
    ss = set(payload["primary"]["spacer"])
    for r, s in payload["links"]:
        if s in ss:
            by[r].add(s)
            owners[s].add(r)
    if owners.keys() != ss:
        raise ValueError("Missing spacer links")
    return by, owners


def stable(v):
    return min(int(v.get("left_stable", 0)), int(v.get("right_stable", 0))) == 1


def unshifted(v):
    return v and int(v["left"]) == int(v["right"]) == 0


def stable_trims(payload):
    """Collapse an overhang only when another primary family independently supports the cut."""
    cuts = payload["cuts"]
    keep = set(payload["primary"]["repeat"])
    by, _ = context(payload)
    changes = {}
    for s in sorted(keep):
        z = cuts.get(s)
        if (
            not z
            or not stable(z)
            or (int(z["left"]), int(z["right"])) not in ((0, -1), (-1, 0))
        ):
            continue
        t = s[1:] if int(z["left"]) else s[:-1]
        q = _canon(t)
        if t != z["proposed"] or q not in keep or q not in cuts:
            continue
        c = cuts[q]
        if (
            not stable(c)
            or not unshifted(c)
            or min(int(z["left_contexts"]), int(z["right_contexts"])) < 8
        ):
            continue
        if len(by[q]) >= max(4, len(by[s])) and len(by[q] - by[s]) >= 3:
            changes[s] = q
    return changes


def family_support(words, reads):
    """Count distinct paired fragments and different flanking sequence contexts."""
    index = defaultdict(list)
    for r in words:
        if len(r) >= 19 and not r.strip("ACGT"):
            index[r[:13]].append(r)
    pairs = defaultdict(set)
    sides = defaultdict(set)
    for fid, a, _, b, _ in _pairs(reads):
        for x in (a, b, _rc(a), _rc(b)):
            for j in range(len(x) - 18):
                for r in index.get(x[j : j + 13], ()):
                    if not x.startswith(r, j):
                        continue
                    pairs[r].add(fid)
                    if j >= 10:
                        sides[r, 0].add(x[j - 10 : j])
                    i = j + len(r)
                    if i + 10 <= len(x):
                        sides[r, 1].add(x[i : i + 10])
    return {r: (len(pairs[r]), min(len(sides[r, i]) for i in [0, 1])) for r in words}


def alternatives(payload, reads):
    by, _ = context(payload)
    keep = set(payload["primary"]["repeat"])
    cuts = payload["cuts"]
    support = family_support(payload["strength"], reads)
    actions = []
    for s, (n, side) in sorted(support.items()):
        if s not in keep:
            if len(by[s]) >= 2 or side >= 3:
                actions.append(
                    dict(
                        word=s,
                        primary=0,
                        n=n,
                        side=side,
                        owned=len(by[s]),
                        strength=payload["strength"][s],
                        stable=int(stable(cuts.get(s, {}))),
                        unchanged=int(bool(unshifted(cuts.get(s, {})))),
                        other="",
                        dominant=0,
                        diverse=0,
                    )
                )
            continue
        if n > 3:
            continue
        for t in sorted(keep - {s}):
            if len(t) != len(s) or support[t][0] < 8:
                continue
            if min(sum(a != b for a, b in zip(s, w)) for w in (t, _rc(t))) == 1:
                actions.append(
                    dict(
                        word=s,
                        primary=1,
                        n=n,
                        side=side,
                        owned=len(by[s]),
                        strength=payload["strength"][s],
                        stable=int(stable(cuts.get(s, {}))),
                        unchanged=int(bool(unshifted(cuts.get(s, {})))),
                        other=t,
                        dominant=support[t][0],
                        diverse=support[t][1],
                    )
                )
    return actions


def extend(payload, changes, reads):
    """Resolve spacer strand using reads spanning both the spacer and a repeat junction."""
    by, owners = context(payload)
    probes = defaultdict(list)
    votes = defaultdict(set)
    for r in sorted(changes):
        left = int(payload["cuts"][r]["left"]) < 0
        for s in by[r]:
            if owners[s] != {r} or len(s) < 20 or _rc(s) == s:
                continue
            for u in (s, _rc(s)):
                word = u + r[0] if left else r[-1] + u
                probes[word[:13]].append((word, r, s, left))
    if not probes:
        return {}
    for fid, a, _, b, _ in _pairs(reads):
        for x in (a, b, _rc(a), _rc(b)):
            for i in range(len(x) - 20):
                for word, r, s, left in probes.get(x[i : i + 13], ()):
                    if not x.startswith(word, i):
                        continue
                    stop = i + len(word)
                    t = r[1:] if left else r[:-1]
                    if (i >= 10 and x[i - 10 : i] == t[-10:]) or x[
                        stop : stop + 10
                    ] == t[:10]:
                        votes[s, _canon(word)].add(fid)
    options = defaultdict(set)
    targets = Counter()
    for s, w in votes:
        options[s].add(w)
        targets[w] += 1
    return {
        s: w
        for s, w in sorted(votes)
        if len(options[s]) == 1 and targets[w] == 1 and w not in owners
    }


def inspect(payload, reads):
    _, owners = context(payload)
    changes = stable_trims(payload)
    return dict(
        trims=changes,
        extensions=extend(payload, changes, reads),
        repeat_evidence=alternatives(payload, reads),
        edits=polish(set(payload["primary"]["spacer"]), owners, reads),
    )
