"""Rank repeat review priorities using one caller output at a time."""

from collections import defaultdict, Counter
import math
from context82 import canon, rc, tips, normalize
from bridge import near, check

FIELDS = "risk length complexity high raw members surviving unique strong added_owner unique_strong min_risk med_risk mode_count lengths nested competitor stable changed contexts divergence med_complexity".split()
VERSION = "zuck79-repeat-review-1"


def distance(r, t):
    if len(r) > len(t):
        r, t = t, r
    return min(
        sum(a != b for a, b in zip(w, t[i:]))
        for w in (r, rc(r))
        for i in range(len(t) - len(r) + 1)
    )


def shifted(short, long, s):
    """All full spacer encodings under an exactly nested repeat on either strand."""
    if len(short) >= len(long):
        return set()
    return {
        canon(word[j + len(short) :] + body + word[:j])
        for word in (long, rc(long))
        for j in range(len(long) - len(short) + 1)
        if word[j : j + len(short)] == short
        for body in (s, rc(s))
    }


def vectors(primary, links, rows, cuts, groups):
    records = {r["sequence"]: r for r in rows}
    check(primary <= records.keys() and len(records) == len(rows), "Repeat records")
    by_cut = {c["repeat"]: canon(c["proposed"]) for c in cuts}
    assigned = defaultdict(set)
    owners = defaultdict(set)
    represented = set()
    for r, s, p in links:
        check(p in primary and canon(s) == s and r in records, "Missing primary")
        assigned[r].add(s)
        owners[s].add(r)
        if r != p:
            represented.add(p)
    by_rep = defaultdict(list)
    by_word = defaultdict(list)
    normalized = normalize(groups)
    for i, (r, ws) in enumerate(normalized):
        by_rep[r].append(i)
        for w in ws:
            by_word[w].append(i)
    for r in sorted(primary):
        src = records[r]
        x = {k: float(src[k]) for k in FIELDS}
        check(
            canon(r) == r
            and 0 <= x["risk"] <= 1
            and all(math.isfinite(z) for z in x.values()),
            "Invalid features",
        )
        words = assigned[r]
        exclusive = {w for w in words if owners[w] == {r}}
        separate = {w: by_word[w][0] for w in exclusive if len(by_word[w]) == 1}
        counts = Counter(separate.values())
        exact = max((counts[i] for i in by_rep[r]), default=0)
        proposed = by_cut.get(r, r)
        neighbors = {s for s in primary - {r} if near(r, s)}
        competitors = {
            s
            for s in neighbors
            if len(assigned[s]) > len(words) and float(records[s]["risk"]) < x["risk"]
        }
        longer = {s for s in competitors if len(s) > len(r)}
        supported = {s for s in competitors if len(by_rep[s]) == 1}
        n = max(1, len(words))
        relations = {s: counts[by_rep[s][0]] for s in supported}
        joint = 0
        for t in supported:
            if len(t) >= len(r):
                continue
            confirmed = assigned[t] & set(normalized[by_rep[t][0]][1])
            count = sum(bool(shifted(t, r, s) & confirmed) for s in words)
            joint = max(joint, count)
        best = max(relations.values(), default=0)
        x.update(
            spacers=len(words),
            independent=len({tips(w) for w in words}),
            exclusive=len(exclusive),
            representative=int(r in represented),
            crass=len(by_rep[r]),
            agree=exact,
            agreement=exact / n,
            group_hits=len(counts),
            major=max(counts.values(), default=0) / n,
            other_agreement=best / n,
            peer_matches=best,
            stronger=len(competitors),
            stronger_longer=len(longer),
            peer_count=len(supported),
            largest=max((len(assigned[s]) for s in competitors), default=0),
            contrast=max(
                (x["risk"] - float(records[s]["risk"]) for s in competitors), default=0
            ),
            converges=int(proposed in competitors),
            refined=int(proposed != r and proposed in by_rep),
            diff=len(r) - len(proposed),
            close=len(neighbors),
            mismatch=min((distance(r, t) for t in competitors), default=99),
            shifted=joint / n,
            shift_count=joint,
        )
        yield r, x


def eligible(x):
    return (
        not (x["representative"] or x["added_owner"] or x["crass"])
        and x["risk"] >= 0.65
        and x["spacers"] <= 2
    )


def rank(forest, model, features):
    check(
        model["version"] == VERSION and 0 <= model["threshold"] <= 1.1,
        "Unsupported model",
    )
    output = []
    for r, x in features:
        score = forest.predict(model["forest"], x)
        output.append(
            dict(
                sequence=r,
                score=score,
                prior=x["risk"],
                eligible=int(eligible(x)),
                screen=int(eligible(x) and score >= model["threshold"]),
                linked=int(x["spacers"]),
                shifted=int(x["shift_count"]),
                crass=int(x["crass"]),
            )
        )
    return sorted(output, key=lambda z: (-z["score"], z["sequence"]))
