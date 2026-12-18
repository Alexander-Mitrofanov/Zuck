"""Selective consensus correction, always relative to the original 7.11 inventory."""

from collections import Counter
from rules12 import decide, apply

POLICIES = ("replicated", "phase", "observed", "joint")
DEFAULT = "joint"


def refine(chosen, obs, policy=DEFAULT):
    if policy not in POLICIES:
        raise ValueError("Invalid policy")
    # Apply ownership and collision vetoes to the same full proposal pool
    # for every policy. A more permissive setting cannot undo a protection.
    candidates, ledger = decide(chosen, obs, "relaxed")
    counts = Counter(candidates.values())
    original = set(chosen["spacer"])
    moves = {}
    for s, t in candidates.items():
        v = obs[s]
        row = ledger[s]
        if row["tier"] == "replicated":
            need = "replicated"
        elif row["tier"] == "phase":
            need = "phase"
        elif v["support"] >= 3 and (counts[t] >= 2 or t in original):
            need = "observed" if v["full"][0] else "joint"
        elif row["tier"] == "consensus" and not v["full"][0]:
            need = "joint"
        else:
            need = None
        row["minimum_policy"] = need
        if need is not None and POLICIES.index(need) <= POLICIES.index(policy):
            moves[s] = t
        else:
            row.update(accepted=0, reason="defer")
    return dict(
        chosen=apply(chosen, moves), evidence=obs, decisions=ledger, policy=policy
    )
