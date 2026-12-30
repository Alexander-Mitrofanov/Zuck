"""One placement pass for the original R4 and R5 arbitration rules.

The preparation steps below follow policy4.prepare and policy5.prepare.
Neither changes the original placement. Keep all reads that supply a spacer
hit or could supply a complete repeat. This pruning applies only to the
extension scan. The new interval detector still sees the full recruitment.
"""

from collections import defaultdict
from evidence12 import hits, targets
from anchors3 import extend
from polish91 import _pairs, _rc
from policy4 import (
    baseline_proposal,
    refine,
    mixed_sites,
    compare,
    propose,
    arbitration,
    votes,
)
from policy5 import features, neighborhoods, describe, original_disagrees
from final4 import finish
from final5 import resolve


def chunks(r):
    # A full alignment with floor(n/10) substitutions leaves at least one of
    # floor(n/10)+1 disjoint blocks untouched. The full alignment is checked
    # by the original verifier afterwards, including at the short last block.
    k = len(r) // 10 + 1
    return [r[i * len(r) // k : (i + 1) * len(r) // k] for i in range(k)]


def collect_once(base, reads):
    words = list(targets(base))
    by = hits(words, reads)
    seen = {x[0] for obs in by.values() for x in obs}
    keys = sorted(
        {u for r in {r for _, r in words} for t in (r, _rc(r)) for u in chunks(t)}
    )
    frames = defaultdict(set)
    if keys:
        for f, a, qa, b, qb in _pairs(reads):
            if f in seen or len(keys) > 60 or any(u in a or u in b for u in keys):
                frames[f].update(
                    [(a, qa), (b, qb), (_rc(a), qa[::-1]), (_rc(b), qb[::-1])]
                )
    return words, by, frames, extend(words, by, frames)


def prepare4(base, placement):
    words, by, frames, extra = placement
    old = {s: v for s, r in words if (v := baseline_proposal(s, r, by[s])) is not None}
    joint = refine(base, old)
    mixed = mixed_sites(words, by)
    count = sum(map(len, mixed.values()))
    evidence = {}
    retained = {}
    for s, r in words:
        if s in joint["chosen"]["spacer_map"]:
            v = old[s]
            if v["support"] >= 3 and v["full"][0]:
                ctx = compare(s, v, by[s], frames)
                if ctx["divergent"] >= 2 and not ctx["shared"]:
                    retained[s] = dict(proposal=v["proposal"], owner=r, context=ctx)
            continue
        obs = by[s] | extra[s]
        q = propose(s, r, obs, frames)
        duplex = False
        if not q:
            q = arbitration(s, r, obs, frames)
            duplex = True
        if q:
            evidence[s] = dict(
                **q,
                mixed=len(mixed[r]),
                mixture_count=count,
                widespread=count >= 4 and 100 * count >= 3 * len(words),
                duplex=duplex,
                replicated_minority=any(
                    sum(len(ids) > 1 for ids in site.values()) > 1
                    for site in votes(s, obs)
                ),
                added=sum(
                    any(lo <= j < lo + len(w) for j in q["diff"])
                    for f, i, lo, w, *_ in extra[s]
                ),
            )
    return joint, evidence, retained


def layers(base, reads):
    placement = collect_once(base, reads)
    prior = finish(base, *prepare4(base, placement))
    words, by, frames, extra = placement
    data = features(base, reads, prior, placement)
    sites, anchors = neighborhoods(words, by, frames)
    total = sum(map(len, sites.values()))
    for s, v in data["restore"].items():
        if v["intact"] == 1 and not v["other"] and len(v["diff"]) == 1:
            v.update(
                describe(
                    s,
                    v["proposal"],
                    v["owner"],
                    by[s] | extra[s],
                    frames,
                    anchors,
                    sites,
                )
            )
    for s, v in data["changes"].items():
        v["direct"] = original_disagrees(s, v, by[s] | extra[s])
    data["neighborhoods"] = total
    return prior, resolve(base, prior, data)
