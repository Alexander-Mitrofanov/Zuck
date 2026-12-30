"""Exploratory and guarded decision rules. Sequences remain in the R5 audit."""

from collections import defaultdict
from vectors15 import vector
from polish91 import _canon, _rc
from segments15 import diff


def score(model, x):
    if model["format"] != "zuck78-fp-forest-v1" or not model["trees"]:
        raise ValueError("Incorrect model")
    import math

    arr = [float(x[k]) for k in model["fields"]]
    scores = []
    for node in model["trees"]:
        while isinstance(node, list):
            j, t, a, b = node
            node = a if arr[j] <= t else b
        if not 0 <= node <= 1:
            raise ValueError("Incorrect tree")
        scores.append(node)
    return 1 - math.fsum(scores) / len(scores)


def estimate(raw, models):
    scores = {}
    for v in raw:
        if v["ambiguous"]:
            continue
        s = v["seq"]
        if s in scores:
            raise ValueError("Redundant feature")
        job = "remove" if v["present"] else "add"
        scores[s] = score(models[job], vector(v))
    return scores


def tier(v):
    if (
        v["ambiguous"]
        or not v["primary"]
        or not v["inrange"]
        or v["gap"]
        or v["family"] < 4
    ):
        return ""
    if v["d"] == 9:
        if v["close"] or v["margin"] <= 0:
            return ""
        if v["intact"] and v["starts"] >= 2:
            return "anchored"
        if v["starts"] >= 3 and (v["consensus"] or v["join"] >= 13):
            return "overlap"
        return ""
    if v["dupes"] > 2 or v["conflicts"] > 1:
        return ""
    if v["ind"] >= 2 and v["margin"] > 0 and v["starts"] >= 2:
        return "consensus"
    if v["ind"] >= 2 and v["intact"] and (v["clean"] or v["strong"] >= 2):
        if v["divergent"] and not v["shared"]:
            return "divergent"
        if v["mate"] or v["ind"] >= 3 or (v["d"] >= 2 and v["clean"] >= 2):
            return "corroborated"
        return "two"
    if v["intact"] and v["d"] == 1 and v["dual"] and not v["shared"]:
        return "both_sides"
    return ""


def guarded(raw, scores, cut=0.75, remove=0.8, settings="balanced"):
    """Only withdraw a call when a stronger intact or inferred neighbor survives."""
    rows = {v["seq"]: v for v in raw if not v["ambiguous"]}
    add = {}
    drop = {}
    for s, v in rows.items():
        if v["present"]:
            continue
        how = tier(v)
        if settings == "raw":
            if scores[s] >= cut:
                add[s] = "raw"
        elif settings == "rules":
            if (
                how in ["anchored", "overlap", "consensus"]
                and v["weak"] <= 7
                or how in ["divergent", "corroborated"]
            ):
                add[s] = how
        elif settings == "full":
            if scores[s] >= cut and how:
                add[s] = how
        elif how and (
            scores[s] >= cut
            or how == "anchored"
            and v["distinct"] >= 2
            or how == "divergent"
            and v["d"] == 1
            and v["strong"] >= 2
            or how == "corroborated"
            and v["ind"] >= 3
            and v["strong"] >= 2
            and v["d"] == 1
        ):
            add[s] = how
    if settings == "retain" or remove > 1:
        return add, drop
    if settings == "raw":
        return add, {
            s: "raw" for s, v in rows.items() if v["present"] and scores[s] >= remove
        }
    better = defaultdict(list)
    for t in add:
        v = rows[t]
        if v["parent"] and v["margin"] > 0 and v["ind"] >= 2 and not v["divergent"]:
            better[v["parent"]].append(t)
    for s, v in rows.items():
        if (
            not v["present"]
            or scores[s] < remove
            or v["margin"] > 0
            or v["distinct"] >= 2
        ):
            continue
        if v.get("mate") or v.get("divergent") or v.get("ind", 0) >= 2:
            continue
        p = v["parent"]
        if len(better[s]) == 1:
            t = better[s][0]
            a = rows[t]
            if a["opposed"] <= 1 and not a["other_mate"] and a["owner"] == v["owner"]:
                drop[s] = t
                continue
        if (
            p in rows
            and v["other"] >= 2
            and v["opposed"] > v["support"]
            and rows[p]["present"]
            and rows[p]["owner"] == v["owner"]
            and rows[p]["margin"] > 0
        ):
            drop[s] = p
    if drop.keys() & set(drop.values()):
        raise ValueError("Chain")
    return add, drop


def update(prior, raw, add, drop):
    removed = set(drop)
    old = set(prior["spacer"])
    if (
        not removed <= old
        or add.keys() & old
        or set(drop.values()) - (old - removed | add.keys())
    ):
        raise ValueError("Invalid alternate")
    links = {
        (x["repeat"], x["spacer"]) for x in prior["links"] if x["spacer"] not in removed
    }
    by = {v["seq"]: v for v in raw if not v["ambiguous"]}
    owners = {s: r for r, s in links}
    for s in add:
        if _canon(s) != s or s.strip("ACGT"):
            raise ValueError("Invalid addition")
        r = by[s]["owner"]
        links.add((r, s))
        owners[s] = r
    for s, t in drop.items():
        if (
            len(s) != len(t)
            or min(diff(s, t), diff(s, _rc(t))) > 4
            or owners[t] != by[s]["owner"]
        ):
            raise ValueError("Unsupported withdrawal")
    repeat = prior["repeat"]
    return dict(
        repeat=repeat,
        spacer=sorted(old - removed | add.keys()),
        links=[
            dict(repeat=r, spacer=s, repeat_primary=int(r in repeat))
            for r, s in sorted(links)
        ],
    )
