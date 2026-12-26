"""Use independent support to arbitrate disagreement inside a physical overlap."""

from collections import defaultdict
from explore import votes
from witness14 import inspect
from context14 import compare
from polish91 import _rc, _orientation, _canon


def concordant(s, r, obs, frames, f):
    """Confirm two different mates in the same frame at one well-supported offset."""
    items = [x for x in obs if x[0] == f]
    if len(items) != 2:
        return False
    oriented = []
    for _, i, lo, w, q, h, g in items:
        a = i + lo
        b = a + len(w)
        matches = {
            seq
            for seq, qual in frames[f]
            if a == max(i, 0)
            and b == min(len(seq), i + len(s))
            and seq[a:b] == w
            and qual[a:b] == q
            and _orientation(seq, a, b, r) == (h, g)
        }
        if len(matches) != 1:
            return False
        oriented.append((next(iter(matches)), i))
    (x, a), (y, b) = oriented
    if _canon(x) == _canon(y):
        return False
    start = max(-a, -b)
    end = min(len(x) - a, len(y) - b)
    if end - start < 35:
        return False
    mismatch = sum(x[j + a] != y[j + b] for j in range(start, end))
    return 0 < mismatch and mismatch * 15 <= end - start


def arbitration(s, r, obs, frames):
    original = {x[0] for x in obs if x[3] == s}
    if len(original) != 1:
        return
    f = next(iter(original))
    col = votes(s, obs)
    conflicts = []
    for j, d in enumerate(col):
        n = sum(map(len, d.values()))
        if n == len(set().union(*d.values())):
            continue
        # The original pair alone is allowed to disagree. The independent
        # fragments have to agree unanimously, with no second original vote.
        if len(d) != 2 or set.intersection(*d.values()) != {f}:
            return
        alt = next(k for k in d if k != s[j])
        if len(d[s[j]]) != 1 or len(d[alt]) < 2:
            return
        conflicts.append(j)
    if not conflicts or not concordant(s, r, obs, frames, f):
        return
    q = paired_proposal(s, r, obs, frames)
    if q and set(conflicts) == set(q["diff"]):
        return q


def mixed_sites(words, by):
    # Exclude pairs disagreeing with themselves and count only independent
    # starts. The same fingerprint groups aligned to two alleles count once.
    seen = defaultdict(set)
    for s, r in words:
        for j, d in enumerate(votes(s, by[s])):
            if sum(len(v) >= 2 for v in d.values()) < 2:
                continue
            groups = set()
            for a, fids in d.items():
                clean = fids - set().union(*(v for b, v in d.items() if a != b))
                if len(clean) < 2:
                    continue
                starts = {
                    x[1]
                    for x in by[s]
                    if x[0] in clean and x[2] <= j < x[2] + len(x[3])
                }
                if len(starts) >= 2:
                    groups.add(frozenset(clean))
            if len(groups) >= 2:
                seen[r].add(frozenset(groups))
                break
    return seen


def paired_proposal(s, r, obs, frames):
    orig = [x for x in obs if x[3] == s]
    if len({x[0] for x in orig}) != 1 or not any(x[5] or x[6] for x in orig):
        return
    col = votes(s, obs)
    chosen = list(s)
    diff = []
    ties = []
    for j, v in enumerate(col):
        n = sum(map(len, v.values()))
        best = max(v, key=lambda x: len(v[x]))
        if len(v[best]) * 2 <= n:
            if len(v) != 2 or n != 2:
                return
            ties.append(j)
        elif s[j] != best:
            if len(v[s[j]]) > 1:
                return
            chosen[j] = best
            diff.append(j)
    if not 1 <= len(diff) <= 3:
        return
    t = "".join(chosen)
    if _canon(t) == s or t == _rc(t):
        return
    span = [
        x
        for x in obs
        if all(0 <= j - x[2] < len(x[3]) and x[3][j - x[2]] == t[j] for j in diff)
    ]
    if min(len({x[k] for x in span}) for k in (0, 1)) < 2:
        return
    context = [len({x[0] for x in obs if x[k]}) for k in (5, 6)]
    if min(context) > 0:
        return
    proposal = dict(owner=r, proposal=_canon(t), diff=diff, context=context)
    ctx = compare(s, proposal, obs, frames)
    if ctx["ambiguous"]:
        return
    rows = inspect(s, proposal, obs, frames)
    origs = [x for x in rows if x[0]]
    alt = [x for x in rows if not x[0]]
    if not origs or len({x[1] for x in alt}) < 2:
        return
    return dict(
        **proposal,
        ties=ties,
        shared=ctx["shared"],
        divergent=ctx["divergent"],
        checks=ctx["checks"],
        support=min(len(col[j][t[j]]) for j in diff),
        spanning=len({x[0] for x in span}),
        full=len({x[0] for x in span if x[3] == t}),
        coverage=min(len(col[j][v]) for j, v in enumerate(t)),
        clean=len({x[0] for x in span if x[3] == t[x[2] : x[2] + len(x[3])]}),
        oq=max(x[5] for x in origs),
        aq=max(x[5] for x in alt),
        lowq=min(x[5] for x in alt),
        noise=max(x[3] + x[4] for x in alt),
        orig_noise=min(x[3] for x in origs),
        short=min(len(x[3]) for x in span),
        rows=rows,
    )
