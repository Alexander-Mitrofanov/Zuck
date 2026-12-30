"""Constrain the ensemble with replicated observations and retention checks."""

from collections import defaultdict
from segments15 import diff
from polish91 import _rc


def proposed(v, score, setting):
    if v["ambiguous"] or v["gap"] or not v["primary"] or not v["inrange"]:
        return
    if not v["d"] == 9:
        if v["dupes"] > 2:
            return
        if v["ind"] >= 2 and v["margin"] > 0 and v["weak"] <= 7:
            return "consensus"
        if v["intact"] and v["ind"] >= 2:
            if v["divergent"] and not v["shared"] and (v["d"] == 1 or score >= 0.6):
                return "neighborhood"
            if v["ind"] >= 3 and v["strong"] >= 2 and (v["d"] == 1 or v["clean"] >= 2):
                return "replicated"
        if v["ind"] < 2 and not (
            v["dual"] and not v["shared"] and v["d"] == 1 and v["intact"]
        ):
            return
        if score >= setting[1]:
            return "alternative"
    else:
        if v["close"]:
            return
        if (
            v["margin"] > 0
            and v["starts"] >= 2
            and (v["weak"] <= 7 or score >= setting[0])
        ):
            if v["intact"] or v["consensus"] or v["join"] >= 12:
                return "complete" if v["intact"] else "overlap"
        if v["margin"] > 0 and v["intact"] and score >= 0.75 and setting[0] <= 0.60:
            return "single"


def strong_events(rows):
    return {
        tuple(sorted((s, v["parent"])))
        for s, v in rows.items()
        if v.get("ind", 0) >= 2
        and v["other"] >= 2
        and (v["divergent"] or v["d"] >= 2 or min(v["ind"], v["other"]) >= 3)
    }


def options(raw, scores, setting):
    rows = {v["seq"]: v for v in raw if not v["ambiguous"]}
    mixed = strong_events(rows)
    add = {}
    drop = {}
    for s, v in rows.items():
        if v["present"]:
            continue
        reason = proposed(v, scores[s], setting)
        if reason:
            add[s] = reason
    if setting[2] == "keep":
        return add, drop
    # No support imputation and no chain of withdrawals.
    parents = defaultdict(list)
    for t in add:
        v = rows[t]
        if v["parent"] and v["margin"] > 0:
            parents[v["parent"]].append(t)
    for s, v in rows.items():
        if (
            not v["present"]
            or scores[s] < setting[3]
            or not v["primary"]
            or v["margin"] > 0
        ):
            continue
        if (
            v.get("mate")
            or v.get("divergent")
            or v.get("ind", 0) >= 2
            or v["distinct"] >= 2
        ):
            continue
        p = v["parent"]
        if len(parents[s]) == 1:
            t = parents[s][0]
            alt = rows[t]
            if alt["divergent"] or alt["other_mate"] or alt["opposed"] > 1:
                continue
        elif (
            p in rows
            and rows[p]["present"]
            and rows[p]["margin"] > 0
            and v["other"] >= 2
        ):
            t = p
        else:
            continue
        if rows[t]["owner"] != v["owner"]:
            continue
        d = min(diff(s, t), diff(s, _rc(t)))
        multi = bool(mixed - {tuple(sorted((s, t)))})
        how = setting[2]
        if how == "pure" and multi:
            continue
        if how in ["guard", "distant"] and multi and d == 1:
            continue
        if how in ["guard", "pure"] and multi and v["mixture"] and v["mincov"]:
            continue
        if how == "context" and multi and d == 1 and scores[s] < 0.92:
            continue
        if (
            how == "distant"
            and d == 1
            and not v.get("shared", 0)
            and not rows[t].get("shared", 0)
        ):
            continue
        drop[s] = t
    return add, drop
