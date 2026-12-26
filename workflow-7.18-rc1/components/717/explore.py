"""Diagnostic single-library majority proposal. Does not read gold labels."""

from collections import defaultdict
from polish91 import _canon, _rc
from context14 import compare
from witness14 import inspect


def votes(s, obs):
    col = [defaultdict(set) for c in s]
    for f, i, lo, w, q, h, g in obs:
        for j, c in enumerate(w, lo):
            col[j][c].add(f)
    return col


def mixture(words, by):
    evidence = defaultdict(set)
    for s, r in words:
        for site in votes(s, by[s]):
            if sum(len(ids) >= 2 for ids in site.values()) >= 2:
                evidence[r].add(s)
                break
    return evidence


def propose(s, r, obs, frames):
    orig = [x for x in obs if x[3] == s]
    if len({x[0] for x in orig}) != 1 or not any(x[5] or x[6] for x in orig):
        return
    col = votes(s, obs)
    chosen = list(s)
    diff = []
    ties = []
    for j, v in enumerate(col):
        n = sum(map(len, v.values()))
        if n != len(set().union(*v.values())):
            return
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
