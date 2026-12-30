"""Family-specific interval evidence, agnostic to sample names, labels and simulator."""

from collections import Counter, defaultdict
from segments15 import (
    segment,
    separate,
    count,
    diff,
    calls,
    neighbor,
    locate,
    bridges,
    LOW,
    HIGH,
)
from polish91 import _canon, _rc


def quality(x, d):
    return min(ord(x.qual[i - x.lo]) - 33 for i in d)


def context(a, b):
    # Compare windows adjacent to complete intervening repeats.
    spans = [set(), set()]
    common = set()
    for x in a:
        for y in b:
            if x.fid == y.fid:
                continue
            for side, (u, v) in enumerate(zip(x.contexts, y.contexts)):
                if not (u and v):
                    continue
                h = diff(u, v)
                if h <= 1:
                    common.add((x.fid, y.fid))
                if h >= 5:
                    spans[side].add((x.fid, y.fid))
    return len(common), len(spans[0]), len(spans[1])


def paired(obs, d):
    for x in obs:
        for y in obs:
            if (
                x.fid != y.fid
                or x.frag.mate == y.frag.mate
                or x.frag.rev
                or not y.frag.rev
                or x.start < y.start
                or x.start - y.start + len(y.frag.x) < len(x.frag.x)
            ):
                continue
            lo, hi = -y.start, len(x.frag.x) - x.start
            if hi - lo < 35 or not lo <= d[0] <= d[-1] < hi:
                continue
            a = x.frag.x[x.start + lo : x.start + hi]
            b = y.frag.x[y.start + lo : y.start + hi]
            if not (a + b).strip("ACGT") and 15 * diff(a, b) <= len(a):
                return True
    return False


def variant(s, t, d, obs):
    good = []
    bad = []
    conflict = set()
    seen = defaultdict(set)
    for x in obs:
        for i in d:
            if x.lo <= i < x.lo + len(x.text):
                seen[x.fid, i].add(x.base(i))
    for (f, j), bases in seen.items():
        if len(bases) > 1:
            conflict.add(f)
    for x in obs:
        if x.fid in conflict or not x.covers(d):
            continue
        if all(x.base(i) == s[i] for i in d):
            good.append(x)
        if all(x.base(i) == t[i] for i in d):
            bad.append(x)
    strong = [
        x for x in good if len(x.text) >= 17 and x.distance <= 1 and quality(x, d) >= 20
    ]
    plain = [x for x in good if x.distance == 0]
    shared, left, right = context(good, bad)
    return dict(
        support=count(good),
        ind=separate(good),
        strong=separate(strong),
        clean=separate(plain),
        opposed=count(bad),
        other=separate(bad),
        common=count([x for x in bad if x.text == t]),
        conflicts=len(conflict),
        mate=int(paired(good, d)),
        other_mate=int(paired(bad, d)),
        shared=shared,
        left=left,
        right=right,
        divergent=left + right,
        dual=int(left > 0 and right > 0),
        replicated=context(good, good)[0] // 2,
        nstrand=len({x.frag.rev for x in good}),
        nmate=len({x.frag.mate for x in good}),
        support_q=max((quality(x, d) for x in good), default=0),
        opposed_q=max((quality(x, d) for x in bad), default=0),
        shortest=min((len(x.text) for x in good), default=0),
        end=min(d[0], len(s) - d[-1] - 1),
    )


def level(s, obs):
    votes = calls(s, obs)
    support = [v[c] for v, c in zip(votes, s)]
    margins = [
        v[c] - max((n for b, n in v.items() if b != c), default=0)
        for v, c in zip(votes, s)
    ]
    return dict(
        mincov=min(support),
        maxcov=max(support),
        margin=min(margins),
        neg=sum(n < 0 for n in margins),
        ties=sum(n == 0 for n in margins),
        weak=sum(n <= 1 for n in support),
        coverage=min(map(lambda c: sum(c.values()), votes)),
        depth=max(map(lambda c: sum(c.values()), votes)),
        gap=sum(n == 0 for n in support),
    )


def consensus(s, obs):
    votes = calls(s, obs)
    result = []
    for c, v in zip(s, votes):
        if not v:
            return
        b, n = v.most_common(1)[0]
        if n > sum(v.values()) / 2:
            result.append(b)
        else:
            return
    return "".join(result)


def adjacent(s, index):
    # Broad guard against nesting and alternate terminal cuts.
    allmatches = set()
    for i in range(len(s) - 10):
        allmatches.update(index.get(s[i : i + 11], ()))
    for t in allmatches:
        if abs(len(t) - len(s)) > 5 or _canon(t) == _canon(s):
            continue
        u, v = sorted([s, t], key=len)
        for k in range(len(v) - len(u) + 1):
            if diff(u, v[k : k + len(u)]) <= 4:
                return True
    return False


def profile(chosen, reads):
    sizes, full, prefix, suffix = segment(chosen, reads)
    current = set(chosen["spacer"])
    owners = defaultdict(set)
    seeds = defaultdict(set)
    for row in chosen["links"]:
        s = row["spacer"]
        owners[s].add(row["repeat"])
        for t in (s, _rc(s)):
            for i in range(len(t) - 10):
                seeds[t[i : i + 11]].add(t)
    raw = []
    for r, family in sorted(sizes.items()):
        if not 3 <= len(family) <= 1024 or len(full[r]) > 15000:
            continue
        lengths = Counter(map(len, family))
        admissible = range(max(LOW, min(lengths) - 1), min(HIGH, max(lengths) + 1) + 1)
        arms = full[r], prefix[r], suffix[r]
        direct = Counter(x.text for x in full[r])
        built = bridges(r, prefix[r], suffix[r], admissible)
        candidates = set(direct) | set(built)
        proposals = set()
        seen = {}
        for s in sorted(candidates):
            obs = seen[s] = locate(s, r, arms)
            t = consensus(s, obs)
            if t and t != s and diff(t, s) <= 3:
                proposals.add(t)
        candidates.update(proposals)
        flags = set()
        records = []
        for s in sorted(candidates):
            w = _canon(s)
            if w == _rc(w) or any(b * 9 in s for b in "ACGT"):
                continue
            if w in current and w not in family:
                continue
            if s not in seen:
                seen[s] = locate(s, r, arms)
            obs = seen[s]
            if not obs:
                continue
            matches = neighbor(s, family)
            distance, t, d = matches[0] if matches else (9, "", [])
            xtra = variant(s, t, d, obs) if d else {}
            if d and xtra["ind"] >= 2 and xtra["other"] >= 2:
                flags.add(_canon(t))
            exact = [x for x in obs if x.text == s]
            aligned = [x for x in exact if x.direct]
            row = dict(
                seq=w,
                owner=r,
                oriented=s,
                parent=_canon(t),
                d=distance,
                idx=d,
                present=int(w in current),
                dupes=len(matches),
                family=len(family),
                length=lengths[len(s)],
                inrange=int(len(s) in admissible),
                primary=int(r in chosen["repeat"]),
                span=count(obs),
                starts=separate(obs),
                full=count(exact),
                distinct=separate(exact),
                intact=separate(aligned),
                anchor=max((x.frag.flank for x in aligned), default=0),
                perfect=max(
                    (x.frag.flank for x in aligned if x.frag.errors == 0), default=0
                ),
                quality=max((min(map(ord, x.qual)) - 33 for x in exact), default=0),
                copies=count([x for x in obs if not x.distance]),
                join=max((h for _, _, h in built.get(s, ())), default=0),
                bridges=len(built.get(s, ())),
                consensus=int(s in proposals),
                close=int(adjacent(s, seeds)),
                **level(s, obs),
                **xtra,
            )
            records.append(row)
        for v in records:
            v["mixture"] = len(flags - {v["parent"], v["seq"]})
        raw.extend(records)
    nodes = Counter(v["seq"] for v in raw)
    for v in raw:
        v["ambiguous"] = int(
            nodes[v["seq"]] > 1
            or bool(owners.get(v["seq"], set()) - {v["owner"]})
            or bool(owners.get(v["parent"], set()) - {v["owner"]})
        )
    return raw
