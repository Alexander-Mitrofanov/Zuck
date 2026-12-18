"""Audit five fixed error-correction options on common, truth-blind evidence."""

from collections import Counter
from evidence12 import owners
from polish91 import _rc

OPTIONS = ("replicated", "phase", "fragment", "consensus", "relaxed")


def grade(s, v):
    """Classify the change by its strongest line of evidence."""
    t = v["proposal"]
    if s == t or t == _rc(t) or v["original_support"] > 1:
        return "protect"
    if not v["strict"] or v["conflicts"] or min(v["context"]) > 0:
        return "conflict"
    if v["minority"] > 1 or v["support"] < 2 or max(v["context"]) < 2:
        return "minority"
    if min(v["spanning"]) < 2 or len(v["diff"]) > 2:
        return "weak"
    # Two distinct paired fingerprints and at least two read starts.
    if min(v["anchored_full"]) >= 2:
        return "replicated"
    if v["anchored_full"][0] >= 1 and min(v["anchored"]) >= 2:
        return "phase"
    if v["full"][0] and min(v["clean"]) >= 2 and v["anchored"][0]:
        return "fragment"
    if v["support"] >= 3 and min(v["phase_hooks"]) >= 2 and v["coverage"] >= 2:
        return "consensus"
    return "relaxed"


def decide(chosen, observations, option):
    if option not in OPTIONS:
        raise ValueError("Unknown evidence policy")
    valid = OPTIONS[: OPTIONS.index(option) + 1]
    by = owners(chosen)
    protected = set(chosen.get("spacer_map", {}).values())
    permitted = {}
    ledger = {}
    for s, v in sorted(observations.items()):
        r = v["owner"]
        t = v["proposal"]
        if by.get(s) != {r} or len(s) != len(t):
            raise ValueError("Evidence mismatch")
        tier = grade(s, v)
        reason = tier
        if s in protected or t in chosen.get("spacer_map", {}):
            reason = "prior_change"
        elif t in by and by[t] != {r}:
            reason = "owner"
        elif tier in valid:
            permitted[s] = t
        ledger[s] = dict(tier=tier, reason=reason, merge=int(t in by), accepted=0)
    # Allow separate errors to converge only in a common repeat context.
    sources = Counter(
        (by_s["owner"], permitted[s])
        for s, by_s in observations.items()
        if s in permitted
    )
    incoming = Counter(permitted.values())
    moves = {}
    for s, t in permitted.items():
        owner = observations[s]["owner"]
        if sources[owner, t] != incoming[t] or s in incoming:
            ledger[s]["reason"] = "collision"
        else:
            ledger[s]["accepted"] = 1
            moves[s] = t
    if moves.keys() & set(moves.values()):
        raise ValueError("Chained correction")
    return moves, ledger


def apply(chosen, moves):
    links = sorted(
        {(v["repeat"], moves.get(v["spacer"], v["spacer"])) for v in chosen["links"]}
    )
    ss = {s for r, s in links}
    if ss != {moves.get(s, s) for s in chosen["spacer"]} or ss & moves.keys():
        raise ValueError("Incorrect inventory")
    repeats = list(chosen["repeat"])
    return dict(
        repeat=repeats,
        spacer=sorted(ss),
        repeat_map={},
        spacer_map=moves,
        links=[
            dict(repeat=r, spacer=s, repeat_primary=int(r in repeats)) for r, s in links
        ],
    )
