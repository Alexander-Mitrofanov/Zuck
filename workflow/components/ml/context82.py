"""Whole-spacer evidence around a common repeat. No references or read headers."""

from collections import Counter, defaultdict
from statistics import median

RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(RC)[::-1]


def canon(s):
    if not s or s.strip("ACGTN"):
        raise ValueError("Invalid nucleotide word")
    return min(s, rc(s))


def tips(s):
    return min(tuple(sorted((w[:7], w[-7:]))) for w in (s, rc(s)))


def normalize(groups):
    return sorted(
        (canon(g["repeat"]), tuple(sorted({canon(s) for s in g["spacers"]})))
        for g in groups
        if g["spacers"]
    )


def candidates(repeats, spacers, members, rows, cuts, groups):
    """Compute each hypothesis separately. Do not mix evidence across proposals."""
    linked = defaultdict(set)
    owner = defaultdict(set)
    for m in members:
        r, s = canon(m["family_repeat"]), canon(m["canonical_spacer"])
        if r in repeats and s in spacers:
            linked[r].add(s)
            owner[s].add(r)
    anchor = defaultdict(set)
    refined = {
        c["repeat"]: canon(c["proposed"])
        for c in cuts
        if int(c["left_stable"]) + int(c["right_stable"]) == 2
        and c["repeat"] in repeats
    }
    for r, p in refined.items():
        anchor[p].update(linked[r])
    normalized = normalize(groups)
    index = defaultdict(list)
    for i, (r, ws) in enumerate(normalized):
        for s in ws:
            index[s].append(i)
    shared = {}
    for i, (r, ws) in enumerate(normalized):
        shared[i] = {x for x in ws if len(index[x]) == 1 and len(owner[x]) == 1}

    def compact(z):
        return len({tips(w) for w in z})

    distinct = defaultdict(set)
    for r, words in linked.items():
        distinct[r].update(tips(w) for w in words)
    for row in rows:
        s = row["sequence"]
        if s in spacers:
            continue
        r = row["repeat"]
        p = canon(row["proposed"])
        if canon(s) != s or canon(r) != r:
            raise ValueError("Noncanonical proposal")
        matched = [i for i in index[s] if normalized[i][0] == p]
        a = max((compact(shared[i] & linked[r]) for i in matched), default=0)
        b = max((compact(shared[i] & anchor[p]) for i in matched), default=0)
        lengths = [len(x) for x in linked[r]]
        pooled = {
            x: len(x) + len(t) - len(p)
            for t in sorted(refined)
            if refined[t] == p
            for x in linked[t]
            if len(owner[x]) == 1
        }
        counts = Counter(pooled.values())
        epi = int(tips(s) in distinct[r])
        yield dict(
            sequence=s,
            repeat=r,
            proposed=p,
            reason=row["reason"],
            length=len(s),
            linked=int(r in repeats),
            hit=len(index[s]),
            exact=len(matched),
            shared=a,
            combined=b,
            endpoint_collision=epi,
            independent=len(distinct[r]),
            same_len=lengths.count(len(s)),
            pool=len(pooled),
            pool_common=counts[len(s)],
            pool_delta=abs(len(s) - median(pooled.values())) if pooled else 99,
            risk=max(float(row["repeat_risk"]), float(row["family_risk"])),
            **{
                k: float(row[k])
                for k in ("repeat_risk", "family_risk", "diversity", "delta", "qmean")
            },
            **{
                k: int(row[k])
                for k in (
                    "fragments",
                    "offsets",
                    "changed",
                    "anchor",
                    "stable",
                    "min_depth",
                    "direct",
                    "conflicts",
                    "qmin",
                    "edits",
                    "size",
                    "common",
                    "overlap",
                )
            },
        )
