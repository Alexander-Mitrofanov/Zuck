"""Revision 4 candidate. No merges and an independently supported overlap rule."""

from collections import Counter
from anchors3 import collect
from duplex4 import arbitration, mixed_sites
from explore import propose, votes
from evidence12 import propose as baseline_proposal
from refine12 import refine
from context14 import compare
from policy3 import resolve
from rules12 import apply


def prepare(base, reads):
    words, by, frames, extra = collect(base, reads)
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


def decide(base, joint, evidence, retained, mode, merge):
    variants = {}
    for s, v in evidence.items():
        mixture = {
            "original": v["widespread"],
            "local": False,
            "both": v["widespread"] and bool(v["mixed"]),
            "global": v["mixture_count"] >= 7,
            "observed": v["widespread"] and bool(v["full"]),
            "none": False,
        }[mode]
        variants[s] = dict(
            v, widespread=mixture, mixed=v["mixed"] if mode != "none" else 0
        )
    result = resolve(base, joint, variants, {})
    jointset = set(joint["chosen"]["spacer"])
    incoming = Counter(
        variants[s]["proposal"] for s, d in result["decisions"].items() if d["accepted"]
    )
    moves = dict(result["chosen"]["spacer_map"])
    for s, d in result["decisions"].items():
        if not d["accepted"]:
            continue
        v = evidence[s]
        t = v["proposal"]
        if t in jointset or incoming[t] > 1:
            if merge == "never" or (
                merge == "guard" and (v["mixed"] or v["widespread"])
            ):
                d.update(accepted=0, reason="merge")
                del moves[s]
    result.update(
        policy="duplex-research", chosen=apply(base, moves), evidence=evidence
    )
    return result
