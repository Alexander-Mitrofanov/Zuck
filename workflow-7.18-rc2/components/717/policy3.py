"""Truth-blind extension of 7.12 joint. Preserve the provenance of each decision."""

from collections import defaultdict
from evidence12 import owners, propose as baseline_proposal
from refine12 import refine
from rules12 import apply
from anchors3 import collect
from explore import propose, mixture, votes
from context14 import compare


def veto(v):
    if v["ties"] or v["replicated_minority"]:
        return "contested"
    if v["divergent"]:
        return "different_neighbor"
    if v["oq"] >= v["aq"] + 10:
        return "quality"
    if max(v["context"]) < 2:
        return "unsupported_owner"
    if not v["shared"] and v["coverage"] < 2:
        return "partial"
    if (v["mixed"] >= 2 or v["widespread"]) and (v["spanning"] == 2 or v["full"]):
        return "mixture"
    return None


def resolve(base, joint, evidence, retained):
    by = owners(base)
    moves = dict(joint["chosen"]["spacer_map"])
    protected = set(base.get("spacer_map", {}).values()) | set(moves.values())
    incoming = defaultdict(set)
    ledger = {}
    for s, v in sorted(evidence.items()):
        r, t = v["owner"], v["proposal"]
        if by.get(s) != {r} or s in moves:
            raise ValueError("Invalid proposal")
        if s in protected or t in base.get("spacer_map", {}) or t in moves:
            why = "prior_change"
        elif t in by and by[t] != {r}:
            why = "owner"
        else:
            why = None
            incoming[t].add(r)
        ledger[s] = dict(accepted=0, reason=why)
    for s, d in ledger.items():
        v = evidence[s]
        t = v["proposal"]
        if d["reason"]:
            continue
        if s in incoming or len(incoming[t]) != 1:
            d["reason"] = "collision"
            continue
        why = veto(v)
        if why:
            d["reason"] = why
            continue
        moves[s] = t
        d.update(accepted=1, reason="neighbor" if v["shared"] else "coverage")
    chosen = apply(base, moves)
    # Replicated evidence for distinct neighborhoods can preserve the original
    # association alongside the joint replacement. Never reverse the joint move.
    for s in sorted(retained):
        if s not in moves or len(by[s]) != 1:
            raise ValueError("Invalid restoration")
        r = next(iter(by[s]))
        chosen["links"].append(
            dict(repeat=r, spacer=s, repeat_primary=int(r in chosen["repeat"]))
        )
        chosen["spacer"].append(s)
        del chosen["spacer_map"][s]
    chosen["links"].sort(key=lambda row: (row["repeat"], row["spacer"]))
    chosen["spacer"].sort()
    return dict(
        policy="neighbor-coverage-r3",
        chosen=chosen,
        decisions=ledger,
        evidence=evidence,
        retained=retained,
        joint_map=joint["chosen"]["spacer_map"],
    )


def correct(base, reads):
    words, by, frames, extra = collect(base, reads)
    old = {s: v for s, r in words if (v := baseline_proposal(s, r, by[s])) is not None}
    joint = refine(base, old)
    mixed = mixture(words, by)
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
        if q:
            n = count - int(s in mixed[r])
            evidence[s] = dict(
                **q,
                mixed=len(mixed[r] - {s}),
                widespread=n >= 4 and 100 * n >= 3 * len(words),
                replicated_minority=any(
                    sum(len(ids) > 1 for ids in site.values()) > 1
                    for site in votes(s, obs)
                ),
                added=sum(
                    any(lo <= j < lo + len(w) for j in q["diff"])
                    for f, i, lo, w, *_ in extra[s]
                ),
            )
    return resolve(base, joint, evidence, retained)
