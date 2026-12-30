"""Generate read-only evidence for corrections and minority review after R4."""

from collections import defaultdict
from polish91 import _canon, _rc
from context14 import compare
from anchors3 import collect
from duplex4 import mixed_sites
from explore import votes
from evidence12 import owners
from geometry5 import double, overlap
from placement5 import expand


def origins(s, obs):
    return [x for x in obs if x[3] == s]


def supports(row, w, diff):
    f, i, lo, word, *_ = row
    return all(lo <= j < lo + len(word) and w[j] == word[j - lo] for j in diff)


def quality(row, diff):
    return min(ord(row[4][j - row[2]]) - 33 for j in diff)


def replacement(s, r, obs, frames):
    orig = origins(s, obs)
    if len({x[0] for x in orig}) != 1 or not any(x[5] or x[6] for x in orig):
        return
    f = orig[0][0]
    context = [len({x[0] for x in obs if x[k]}) for k in (5, 6)]
    if min(context) > 0:
        return
    columns = votes(s, obs)
    choices = list(s)
    conflicts = set()
    issues = []
    margins = []
    ties = []
    for j, d in enumerate(columns):
        ambiguous = set()
        seen = set()
        for ids in d.values():
            ambiguous.update(ids & seen)
            seen.update(ids)
        if ambiguous:
            if any(overlap(s, r, obs, frames, a) is None for a in ambiguous):
                return
            conflicts.update(ambiguous)
            issues.append(j)
        clean = {c: ids - ambiguous for c, ids in d.items() if ids - ambiguous}
        n = sum(map(len, clean.values()))
        if n == 0:
            return
        c = max(clean, key=lambda a: len(clean[a]))
        if len(clean[c]) * 2 <= n:
            if (
                n != 2
                or len(clean) != 2
                or f in ambiguous
                or s[j] not in clean
                or ambiguous
            ):
                return
            alt = next(a for a in clean if a != s[j])
            g = next(iter(clean[alt]))
            oq = max(quality(row, [j]) for row in orig)
            aq = max(
                quality(row, [j])
                for row in obs
                if row[0] == g and row[2] <= j < row[2] + len(row[3])
            )
            own = double(s, r, obs, frames, f, [j])
            twin = double(s, r, obs, frames, g, [j])
            if own == twin:
                if max(oq, aq) < 25 or min(oq, aq) > 17 or abs(oq - aq) < 14:
                    return
                c = alt if aq > oq else s[j]
                ties.append((j, "quality", c != s[j]))
            else:
                c = alt if twin else s[j]
                ties.append((j, "paired", c != s[j]))
        else:
            if any(len(ids) > 1 for a, ids in clean.items() if a != c):
                return
            if c != s[j] and clean.get(s[j], set()) - {f}:
                return
            if c != s[j] and len(clean[c]) < 2 and f not in ambiguous:
                return
        choices[j] = c
        margins.append(len(clean[c]))
    w = "".join(choices)
    diff = [j for j, c in enumerate(w) if c != s[j]]
    if not 1 <= len(diff) <= 3 or _canon(w) == s or w == _rc(w):
        return
    span = [x for x in obs if supports(x, w, diff) and x[0] not in conflicts]
    if not span:
        return
    clean = [x for x in span if w[x[2] : x[2] + len(x[3])] == x[3]]
    data = dict(owner=r, proposal=_canon(w), diff=diff, context=context)
    ctx = compare(s, data, obs, frames)
    if ctx["ambiguous"]:
        return
    return dict(
        **data,
        ambiguous_sites=issues,
        conflicts=len(conflicts),
        own_conflict=f in conflicts,
        span=len({x[0] for x in span}),
        starts=len({x[1] for x in span}),
        coverage=min(margins),
        rest=min((n for j, n in enumerate(margins) if j not in diff), default=0),
        original_quality=max(quality(x, diff) for x in orig),
        quality=max(quality(x, diff) for x in span),
        shared=ctx["shared"],
        divergent=ctx["divergent"],
        full=len({x[0] for x in clean if x[3] == w}),
        clean=len({x[0] for x in clean}),
        ties=ties,
        shortest=min(len(x[3]) for x in span),
        exact_neighbor=any(x[-1] == 0 for x in ctx["checks"]),
    )


def restoration(s, r, t, obs, frames, base):
    orig = origins(s, obs)
    if not orig:
        return
    orientations = [
        (len([j for j, c in enumerate(w) if s[j] != c]), w) for w in [t, _rc(t)]
    ]
    distance, w = min(orientations)
    if distance > 3:
        return
    diff = [j for j, c in enumerate(w) if c != s[j]]
    if not diff:
        return
    ctx = compare(
        s,
        dict(
            proposal=t,
            owner=r,
            context=[any(x[k] for x in orig) for k in (5, 6)],
            diff=diff,
        ),
        obs,
        frames,
    )
    if ctx["ambiguous"]:
        return
    a = [x for x in obs if supports(x, s, diff) and x[3] == s[x[2] : x[2] + len(x[3])]]
    b = [x for x in obs if supports(x, w, diff)]
    if not b:
        return
    union = {x[0] for x in a}
    return dict(
        owner=r,
        proposal=t,
        diff=diff,
        other=t in base,
        shared=ctx["shared"],
        divergent=ctx["divergent"],
        original_quality=max(quality(x, diff) for x in orig),
        original=len(union),
        starts=len({x[1] for x in a}),
        intact=len({x[0] for x in b if x[3] == w}),
        alt=len({x[0] for x in b}),
        conflict=bool(union & {x[0] for x in b}),
        paired=any(double(s, r, obs, frames, x[0], diff) for x in orig),
    )


def features(base, reads, prior, placement=None):
    if placement is None:
        placement = collect(base, reads)
    words, by, frames, extra = placement
    edge, bridge = expand(words, by, frames)
    mixed = mixed_sites(words, by)
    total = sum(map(len, mixed.values()))
    current = prior["chosen"]
    protected = set(current["spacer_map"].values()) | set(
        base.get("spacer_map", {}).values()
    )
    own = owners(base)
    before = set(base["spacer"])
    present = set(current["spacer"])
    changes = {}
    more = {}
    stats = defaultdict(int)
    for s, r in words:
        new = edge[s] - by[s] - extra[s]
        hop = bridge[s] - by[s] - extra[s]
        orig = by[s] | extra[s]
        obs = orig | new | hop
        data = dict(mixed=len(mixed[r]), total=total, edge=len(new), bridge=len(hop))
        if s in current["spacer_map"]:
            q = restoration(s, r, current["spacer_map"][s], obs, frames, before)
            if q:
                more[s] = dict(**q, **data)
            continue
        if s in protected or s not in present:
            continue
        stats["new"] += len(new)
        stats["hop"] += len(hop)
        q = replacement(s, r, obs, frames)
        if not q:
            continue
        t = q["proposal"]
        if (
            t in base.get("spacer_map", {})
            or t in current["spacer_map"]
            or (t in own and own[t] != {r})
        ):
            continue

        def count(rows):
            return sum(
                any(x[2] <= j < x[2] + len(x[3]) for j in q["diff"]) for x in rows
            )

        changes[s] = dict(
            **q,
            **data,
            merge=t in present,
            edge_at=count(new),
            bridge_at=count(hop),
            prior=prior["decisions"].get(s, {}).get("reason", "none"),
        )
    return dict(changes=changes, restore=more, stats=dict(stats))
