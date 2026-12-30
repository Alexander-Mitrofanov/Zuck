"""Inventory invariants and read-length diagnostics for the supplemental comparison."""

from collections import defaultdict
from evidence16 import gap_pairs
from polish91 import _canon, _rc
from segments15 import diff
from features15 import adjacent


def edges(w):
    return {(r["repeat"], r["spacer"]) for r in w["links"]}


def paired_length(chosen, obs):
    """Treat short-only support as suspect only in libraries with several such examples."""
    presence = obs["presence"]
    prior = edges(chosen)
    enabled = {}
    single = confirmed = 0
    for s, t in gap_pairs(chosen["links"]).items():
        if s not in presence or t not in presence:
            continue
        v, u = presence[s], presence[t]
        if v["owner"] != u["owner"] or (v["owner"], s) not in prior or not u["usual"]:
            continue
        if v["usual"] >= 2:
            confirmed += 1
        if v["short"] + v["usual"] + v["other"] != 1:
            continue
        single += 1
        if v["short"]:
            enabled[s] = t
    count = len(enabled)
    return enabled, dict(
        singletons=single,
        conflicts=count,
        replicated=confirmed,
        enriched=(count >= 3 and 3 * count >= 2 * single and 2 * confirmed <= count),
    )


def potential(previous, raw, scores):
    """The focal call must lose at a site and have a credible surviving alternative."""
    by = {v["seq"]: v for v in raw if not v["ambiguous"]}
    chosen = set(previous["chosen"]["spacer"])
    protected = {
        e["alternative"] for e in previous["changes"] if e["action"] == "withhold"
    }
    rivals = defaultdict(set)
    for s, v in by.items():
        t = v["parent"]
        if s in chosen and t in chosen and t in by and v["owner"] == by[t]["owner"]:
            rivals[s].add(t)
            rivals[t].add(s)

    def weight(s):
        return 1 - scores[s] if by[s]["present"] else scores[s]

    for s, options in sorted(rivals.items()):
        v = by[s]
        if (
            s in protected
            or not v["primary"]
            or not v["present"]
            or v["distinct"] > 1
            or v["margin"] >= 0
            or v.get("mate")
            or v.get("ind", 0) > 1
        ):
            continue
        t = max(options, key=lambda w: (weight(w), w))
        u = by[t]
        if not (u["mincov"] or u["intact"]) or weight(t) - weight(s) < 0.15:
            continue
        if u["parent"] == s and (u["other_mate"] or u["other"] >= 2):
            continue
        distance = min(diff(s, t), diff(s, _rc(t)))
        divergent = bool(v.get("divergent") or (u["parent"] == s and u["divergent"]))
        yield (
            s,
            t,
            dict(
                distance=distance,
                divergent=divergent,
                error=scores[s],
                confidence=weight(t),
                margin=v["margin"],
                distinct=v["distinct"],
                target_distinct=u["distinct"],
                competitors=len(options),
            ),
        )


def isolated(added, current):
    """Abstain on two competing terminal cuts or a new candidate close to a previous call."""
    if not added:
        return set()
    index = defaultdict(set)
    for s in set(added) | set(current):
        for t in (s, _rc(s)):
            for j in range(len(t) - 10):
                index[t[j : j + 11]].add(t)
    return {s for s in added if s not in current and not adjacent(s, index)}


def make(repeat, links):
    return dict(
        repeat=repeat,
        spacer=sorted({s for _, s in links}),
        links=[
            dict(repeat=r, spacer=s, repeat_primary=int(r in repeat))
            for r, s in sorted(links)
        ],
    )


def export_views(previous, edits):
    current = previous["chosen"]
    repeat = current["repeat"]
    kept = edges(previous["retain"])
    links = edges(current)
    if not links <= kept:
        raise ValueError("Incomplete retention inventory")
    fixed = {e["alternative"] for e in previous["changes"] if e["action"] == "withhold"}
    original = set(current["spacer"])
    owners = defaultdict(set)
    for r, s in links:
        owners[s].add(r)
    used = set()
    additions = []
    withdrawn = set()
    for e in edits:
        s = e["word"]
        r = e["owner"]
        t = e["alternative"]
        if s in used or not s or _canon(s) != s or s.strip("ACGT") or not r:
            raise ValueError("Bad identity or contradictory changes")
        used.add(s)
        if e["action"] == "withhold":
            if s in fixed or owners[s] != {r} or (r, t) not in links or s == t:
                raise ValueError("Unprotected withdrawal")
            if e["reason"] == "short_only":
                if len(t) != len(s) + 1 or not any(
                    _canon(t[:i] + t[i + 1 :]) == s for i in range(len(t))
                ):
                    raise ValueError("Invalid length evidence")
            elif len(t) != len(s) or min(diff(s, t), diff(s, _rc(t))) > 4:
                raise ValueError("Invalid substitution evidence")
            withdrawn.add(s)
        elif e["action"] == "add":
            if r not in repeat or s in original:
                raise ValueError("Unavailable owner or repeated addition")
            if t and (r, t) not in links:
                raise ValueError("Missing linked relative")
            additions.append((r, s))
        else:
            raise ValueError("Unexpected action")
    if any(e["alternative"] in withdrawn for e in edits):
        raise ValueError("Withdrawal chain")
    result = {(r, s) for r, s in links if s not in withdrawn} | set(additions)
    return dict(
        chosen=make(repeat, result),
        retain=make(repeat, kept | result),
        changes=sorted(edits, key=lambda e: e["word"]),
    )
