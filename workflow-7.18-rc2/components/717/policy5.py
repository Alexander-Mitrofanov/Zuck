"""Conservative post-R4 substitutions with a separate minority audit."""

from collections import Counter
import final4
from anchors3 import collect
from polish91 import _rc
from evidence5 import features, supports
from neighbors5 import neighborhoods, describe
from rules12 import apply


def original_disagrees(s, v, obs):
    """The original's mate must support every change in a single overlap."""
    if not v["own_conflict"] or v["conflicts"] != 1:
        return False
    if not set(v["diff"]) <= set(v["ambiguous_sites"]):
        return False
    fid = next(row[0] for row in obs if row[3] == s)
    w = next(
        w
        for w in [v["proposal"], _rc(v["proposal"])]
        if [j for j, c in enumerate(w) if c != s[j]] == v["diff"]
    )
    return any(row[0] == fid and supports(row, w, v["diff"]) for row in obs)


def prepare(base, reads):
    # Reuse R4 unchanged. Independent collection permits a direct parity check.
    prior = final4.correct(base, reads)
    placement = collect(base, reads)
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
    return prior, data


def decide(v, signals):
    if v["ties"]:
        return "unresolved_tie"
    if v["divergent"] or max(v["context"]) < 2:
        return "context"
    if v["original_quality"] >= v["quality"] + 10:
        return "quality"
    if not v["shared"] and v["rest"] < 2:
        return "incomplete"
    if v["span"] >= 2 and v["starts"] < 2:
        return "same_start"
    if v["merge"]:
        return "merge"
    if v["direct"]:
        if v["rest"] >= 2 or (v["exact_neighbor"] and v["clean"]):
            return "mate"
        return "incomplete"
    if v["span"] < 2:
        return "insufficient"
    if signals or v["total"] >= 3:
        return "heterogeneity"
    if v["full"] and v["mixed"]:
        return "intact_rival"
    if not v["clean"] and v["rest"] < 2:
        return "incomplete"
    if v["conflicts"]:
        return "masked"
    if v["edge_at"] or v["bridge_at"]:
        return "terminal"
    return "corroborated"


ACCEPT = {"mate", "masked", "terminal", "corroborated"}


def review(v, signals):
    if len(v["diff"]) != 1 or v["conflict"] or v["other"] or v["intact"] != 1:
        return None
    if v["divergent"] and not v["shared"]:
        if (
            min(v.get("sides", [0, 0])) >= 5
            and v.get("ncontradict", 0) >= 2
            and not v.get("nshared", 0)
        ):
            return "both_sides"
        return "divergent"
    if signals or v["mixed"] or v["total"] >= 3:
        return "possible_variant"
    return None


def resolve(base, prior, data):
    r4 = prior["chosen"]
    moves = dict(r4["spacer_map"])
    signals = data["neighborhoods"]
    decisions = {}
    evidence = data["changes"]
    incoming = Counter(v["proposal"] for v in evidence.values())
    for s, v in sorted(evidence.items()):
        reason = decide(v, signals)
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
