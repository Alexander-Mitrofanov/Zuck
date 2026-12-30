"""Final R5 superseding the more conservative development screen."""

from collections import Counter
from policy5 import prepare, decide, review, ACCEPT
from rules12 import apply


def decision(v, signals):
    original = decide(v, signals)
    if original not in {"heterogeneity", "intact_rival"}:
        return original
    # Incidental disagreements can be masked if two unaffected fragments
    # cover the edit together and collateral bases have independent support.
    if v["conflicts"] and v["rest"] >= 2 and not v["full"] and not v["mixed"]:
        return "masked"
    if signals or v["mixed"] >= 2 or v["total"] > 4:
        return original
    if not v["clean"] and v["rest"] < 2:
        return "incomplete"
    if v["full"] and v["span"] == 2 and v["total"] >= 3:
        return "intact_rival"
    if v["conflicts"]:
        return "masked"
    if v["edge_at"] or v["bridge_at"]:
        return "terminal"
    return "corroborated"


def resolve(base, prior, data):
    r4 = prior["chosen"]
    moves = dict(r4["spacer_map"])
    signals = data["neighborhoods"]
    decisions = {}
    evidence = data["changes"]
    incoming = Counter(v["proposal"] for v in evidence.values())
    for s, v in sorted(evidence.items()):
        reason = decision(v, signals)
        t = v["proposal"]
        if reason in ACCEPT and (s in incoming or incoming[t] != 1):
            reason = "collision"
        accepted = reason in ACCEPT
        decisions[s] = dict(accepted=int(accepted), reason=reason)
        if accepted:
            moves[s] = t
    chosen = apply(base, moves)
    minority = {}
    for s, v in sorted(data["restore"].items()):
        reason = review(v, signals)
        if not reason:
            continue
        restore = reason == "both_sides"
        minority[s] = dict(**v, reason=reason, restored=int(restore))
        if restore:
            r = v["owner"]
            chosen["links"].append(
                dict(repeat=r, spacer=s, repeat_primary=int(r in chosen["repeat"]))
            )
            chosen["spacer"].append(s)
            del chosen["spacer_map"][s]
    chosen["links"].sort(key=lambda row: (row["repeat"], row["spacer"]))
    chosen["spacer"].sort()
    return dict(
        policy="independent-support-r5",
        chosen=chosen,
        r4_map=r4["spacer_map"],
        decisions=decisions,
        evidence=evidence,
        minority=minority,
        neighborhoods=signals,
    )


def correct(base, reads):
    return resolve(base, *prepare(base, reads))
