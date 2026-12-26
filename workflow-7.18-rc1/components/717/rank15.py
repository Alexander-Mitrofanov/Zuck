"""Preserve weak variants when evidence of a mixture is present.
A withdrawal must point to a retained word under the same repeat."""

from collections import defaultdict
from segments15 import diff
from polish91 import _rc
from alternatives15 import proposed, strong_events


def compare(raw, scores, threshold=0.75, veto="local", cut=0.75):
    rows = {v["seq"]: v for v in raw if not v["ambiguous"]}
    mixed = strong_events(rows)
    add = {}
    drop = {}
    for s, v in rows.items():
        if v["present"] or not v["primary"] or v["gap"] or not v["inrange"]:
            continue
        reason = proposed(v, scores[s], (0.70, 0.75))
        if (
            not reason
            and scores[s] >= cut
            and (v["intact"] or v["consensus"] or v["join"] >= 13)
            and (
                (v["d"] == 9 and not v["close"] and v["margin"] > 0)
                or (v["d"] < 9 and v["ind"] >= 2 and v["dupes"] <= 2)
            )
        ):
            reason = "ensemble"
        if reason:
            add[s] = reason
    options = defaultdict(set)
    for s, v in rows.items():
        t = v["parent"]
        if (v["present"] or s in add) and t in rows and v["owner"] == rows[t]["owner"]:
            options[t].add(s)
            options[s].add(t)

    def weight(s):
        return (
            scores[s] if s in add else 1 - scores[s],
            rows[s]["mincov"],
            rows[s]["distinct"],
            s,
        )

    for s in sorted(options, key=weight):
        v = rows[s]
        if s in add or not v["present"] or scores[s] < threshold or not v["primary"]:
            continue
        if (
            v.get("mate")
            or v["distinct"] >= 2
            or v.get("ind", 0) >= 2
            or v["margin"] > 0
        ):
            continue
        t = max(options[s], key=weight)
        u = rows[t]
        if weight(t) <= weight(s) or t in drop or s in drop.values():
            continue
        if u["parent"] == s and (u["other_mate"] or u["other"] >= 2):
            continue
        if (
            v.get("divergent") or u["parent"] == s and u["divergent"]
        ) and veto != "none":
            continue
        dist = min(diff(s, t), diff(s, _rc(t)))
        if dist == 1:
            if veto == "global" and mixed - {tuple(sorted((s, t)))}:
                continue
            if veto == "local" and (u["mixture"] or v["mixture"]):
                continue
            if veto == "high" and (u["mixture"] or v["mixture"]) and scores[s] < 0.93:
                continue
            if veto == "protect" and (u["mixture"] or v["mixture"] or scores[s] < 0.9):
                continue
        drop[s] = t
    return add, drop
