"""Conservative library warnings from independent observations of incompatible neighbors."""

from collections import defaultdict
from context14 import flanks
from polish91 import _rc


def neighborhoods(words, by, frames):
    anchors = defaultdict(set)
    sites = defaultdict(set)
    for s, r in words:
        for x in by[s]:
            f, i, lo, w, q, h, g = x
            if len(w) < 18 or bool(h) == bool(g):
                continue
            if sum(a != b for a, b in zip(w, s[lo:])) > 1:
                continue
            for side, near in enumerate(flanks(s, r, x, frames, bool(g))):
                if len(near) == 12 and not near.strip("ACGT"):
                    anchors[s, side].add((f, near))
        for side in (0, 1):
            values = anchors[s, side]
            if any(
                f != g and sum(x != y for x, y in zip(a, b)) >= 5
                for f, a in values
                for g, b in values
            ):
                sites[r].add(s)
    return sites, anchors


def describe(s, t, r, obs, frames, anchors, sites):
    own = next((x for x in sorted(obs) if x[3] == s and (x[5] or x[6])), None)
    if not own:
        return {}
    choices = [
        w
        for w in [t, _rc(t)]
        if len(w) == len(s) and sum(a != b for a, b in zip(w, s)) == 1
    ]
    if len(choices) != 1:
        return {}
    w = choices[0]
    j = next(j for j in range(len(s)) if w[j] != s[j])
    sides = [[], []]
    discord = set()
    agree = set()
    for x in obs:
        f, i, lo, a, *_ = x
        if f == own[0] or not lo <= j < lo + len(a) or a[j - lo] != w[j]:
            continue
        for side, other in enumerate(flanks(s, r, x, frames, bool(own[6]))):
            orig = flanks(s, r, own, frames, bool(own[6]))[side]
            if min(len(orig), len(other)) < 12:
                continue
            distance = sum(a != b for a, b in zip(orig, other))
            sides[side].append(distance)
            if distance >= 4:
                discord.add(f)
            if distance <= 1:
                agree.add(f)
    return dict(
        ncontradict=len(discord),
        nshared=len(agree),
        sides=[max(d, default=0) for d in sides],
        signals=len(sites[r] - {s}),
    )
