"""Evaluate placement evidence independently of any synthetic truth."""

from base16 import paired_length, edges, potential, isolated, export_views
from alternatives15 import strong_events


def terminal(a):
    if a["d"] != 9 or a["close"] or a["margin"] <= 0 or a["starts"] < 2 or a["gap"]:
        return ""
    if a["mincov"] >= 2:
        return "double_depth"
    if a["consensus"] and a["weak"] <= 7:
        return "terminal_vote"
    if a["cut"] >= 4 and a["weak"] <= 7 and a["normal"]:
        return "terminal_repeat"
    if a["join"] >= 9 and a["weak"] <= 7 and a["starts"] >= 3:
        return "terminal_join"
    return ""


def near(v, confidence, flags, threshold):
    if v["ind"] >= 2 and v["margin"] > 0:
        return "alternate_vote"
    if v["dupes"] != 1 or v["conflicts"]:
        return ""
    if v["d"] == 2 and v["mixture"] and v["clean"] and v["ind"] >= 2:
        return "phased"
    if (
        v["d"] == 1
        and v["ind"] == 1
        and v["intact"]
        and v["other"] >= 1
        and not v["shared"]
        and v["divergent"] >= 2
        and flags
        and confidence >= threshold
    ):
        return "other_context"
    return ""


def propose(
    previous,
    raw,
    scores,
    obs,
    threshold=0.25,
    cut=0.90,
    gaps="enriched",
    bridges=(),
    limits=None,
):
    """The last argument optionally supplies an alternative, out-of-fold risk score."""
    by = {v["seq"]: v for v in raw if not v["ambiguous"]}
    flags = strong_events(by)
    chosen = previous["chosen"]
    protected = {
        e["alternative"] for e in previous["changes"] if e["action"] == "withhold"
    }
    prior = set(previous["retain"]["spacer"])
    valid = edges(chosen)
    strict = {}
    novel = {}
    dropped = {}

    def change(reason, word, owner, alternative="", action="add", **data):
        return dict(
            reason=reason,
            word=word,
            owner=owner,
            alternative=alternative,
            action=action,
            **data,
        )

    for s, v in by.items():
        if (
            s in prior
            or not v["primary"]
            or not v["inrange"]
            or v["gap"]
            or v["starts"] < 2
        ):
            continue
        if v["d"] == 9:
            if v["close"] or v["margin"] <= 0 or not v["intact"] or scores[s] < 0.60:
                continue
            u = obs["presence"].get(s)
            if u and u["owner"] == v["owner"] and u["usual"]:
                novel[s] = change(
                    "normal_interval", s, v["owner"], evidence=v, score=scores[s]
                )
            continue
        if (v["owner"], v["parent"]) not in valid:
            continue
        tag = near(v, scores[s], flags, threshold)
        if tag:
            strict[s] = change(
                tag, s, v["owner"], v["parent"], evidence=v, score=scores[s]
            )
    for a in obs["candidates"]:
        s = a["seq"]
        tag = terminal(a)
        if tag and s not in prior and s not in strict:
            novel[s] = change(tag, s, a["owner"], evidence=a)
    for a in bridges:
        s = a["seq"]
        if s not in prior and s not in strict and s not in novel:
            novel[s] = change("short_bridge", s, a["owner"], evidence=a)
    for s in isolated(novel, prior | strict.keys()):
        strict[s] = novel[s]
    protected.update(e["alternative"] for e in strict.values())
    possibilities, z = paired_length(chosen, obs)
    if gaps == "all" or gaps == "enriched" and z["enriched"]:
        for s, t in sorted(possibilities.items()):
            v, u = obs["presence"][s], obs["presence"][t]
            if s in protected or t in dropped:
                continue
            dropped[s] = change(
                "short_only",
                s,
                v["owner"],
                t,
                "withhold",
                evidence=dict(library=z, shorter=v, longer=u),
            )
            protected.add(t)
    for s, t, d in potential(previous, raw, scores):
        if s in protected or s in dropped or t in dropped:
            continue
        if limits is None:
            if (
                d["distance"] != 1
                or d["error"] < cut
                or (d["divergent"] and d["error"] < 0.95)
            ):
                continue
        else:
            ranks, bound = limits
            if s not in ranks or ranks[s][0] != t or ranks[s][1] > bound:
                continue
            d["rank"] = ranks[s][1]
        dropped[s] = change(
            "alternative_support", s, by[s]["owner"], t, "withhold", evidence=d
        )
        protected.add(t)
    return list(strict.values()) + list(dropped.values())


def finalize(previous, edits):
    return export_views(previous, edits)
