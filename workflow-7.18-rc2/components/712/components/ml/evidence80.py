"""Summarize one library from released predictions only. No panel or caller labels."""

from collections import defaultdict, Counter
from statistics import median

RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(RC)[::-1]


def canon(s):
    return min(s, rc(s))


def nested(short, long):
    return short in long or rc(short) in long


def near(a, b):
    if len(a) > len(b):
        a, b = b, a
    return len(a) * 10 >= len(b) * 9 and any(
        sum(x != y for x, y in zip(w, b[i:])) <= len(a) // 10
        for w in (a, rc(a))
        for i in range(len(b) - len(a) + 1)
    )


def complexity(s):
    return len({s[i : i + 3] for i in range(len(s) - 2)}) / max(1, len(s) - 2)


def family_data(raw, linked, scores, members, pred):
    a = defaultdict(set)
    b = defaultdict(set)
    strong = defaultdict(set)
    high = set()
    owner = defaultdict(set)
    for z in raw:
        r, s = canon(z["family_repeat"]), canon(z["spacer"])
        a[r].add(s)
        owner[s].add(r)
    for z in members:
        r, s = canon(z["family_repeat"]), canon(z["canonical_spacer"])
        b[r].add(s)
        owner[s].add(r)
        if z["family_confidence"] == "high":
            high.add(r)
        if z["spacer_confidence"] == "high":
            strong[r].add(s)
    added = set(pred["chosen"]) - set(linked["spacer"])
    protected = set()
    for z in pred["rows"]:
        if z["sequence"] in added and z["decision"] == "add":
            protected.add(z["repeat"])
            owner[z["sequence"]].add(z["repeat"])
    rset = set(linked["repeat"])
    sset = set(pred["chosen"])
    risks = {
        k: {
            z["sequence"]: float(z["disagreement_risk"])
            for z in rows
            if z["disagreement_risk"] != ""
        }
        for k, rows in scores.items()
    }
    cuts = {z["repeat"]: z for z in pred["cuts"]}
    details = {}
    for r in sorted(rset):
        words = (a[r] | b[r]) & sset
        strongs = strong[r] & sset
        distinct = {s for s in words if (owner[s] & rset) == {r}}
        z = cuts.get(r, {})
        risks_s = [risks["spacer"].get(s, 0.0) for s in words]
        lengths = Counter(map(len, words))
        n = len(words)
        details[r] = dict(
            sequence=r,
            length=len(r),
            complexity=complexity(r),
            risk=risks["repeat"].get(r, -1),
            high=int(r in high),
            raw=len(a[r]),
            members=len(b[r]),
            surviving=n,
            unique=len(distinct),
            strong=len(strongs),
            added_owner=int(r in protected),
            unique_strong=len(strongs & distinct),
            min_risk=min(risks_s, default=-1),
            med_risk=median(risks_s) if n else -1,
            mode_count=max(lengths.values(), default=0),
            lengths=len(lengths),
            lengths_same=int(len(lengths) == 1),
            nested=int(any(nested(r, q) for q in rset if q != r)),
            competitor=int(any(near(r, q) for q in rset if q != r)),
            stable=z.get("left_stable", 0) + z.get("right_stable", 0),
            changed=int(z.get("proposed", r) != r),
            contexts=min(z.get("left_contexts", 0), z.get("right_contexts", 0)),
            divergence=z.get("differences", 0) / max(1, z.get("aligned", 0)),
            med_complexity=median(map(complexity, words)) if n else -1,
        )
    return details, {s: owner[s] & rset for s in sset}
