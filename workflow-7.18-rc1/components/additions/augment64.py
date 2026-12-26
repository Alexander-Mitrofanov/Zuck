"""Add words on newly selected repeats while preserving the original associations."""

from collections import Counter
from itertools import product
from ring19 import rings
from polish91 import _rc
from runrapid import require

BASE = "Rapid3"
OTHER = "Context"
NEW = "Augmented"
EXTRA = dict(
    owners=dict(
        kind="all", model="context", name="context-all-70", rule=dict(cut=0.7, keep=0.0)
    ),
    adjust=1,
    model="minority",
    blend=1.0,
    cut=0.475,
)
CUTS = (0.425, 0.475, 0.60, 0.75, 0.90)
SUPPORT = ("all", "direct", "two", "majority")
GUARDS = ("allow", "circular", "related")


def rules():
    return {
        BASE: None,
        **{
            f"{c:g}-{s}-{g}": dict(cut=c, support=s, guard=g)
            for c, s, g in product(CUTS, SUPPORT, GUARDS)
        },
    }


def leaders(rows):
    """One result per winning repeat and word. Merge direct evidence only on tied paths."""
    tops = {}
    rank = {}
    for r, s, p, n in rows:
        require(0 <= p <= 1 and n >= 0, "Candidate fields")
        tops[s] = max(tops.get(s, 0), p)
        rank[r, s] = max(rank.get((r, s), (-1, False)), (p, n > 0))
    return {k: x for k, x in rank.items() if x[0] == tops[k[1]]}


def ranking(result):
    return leaders(
        (x["owner"], x["word"], x["score"], x["intact"]) for x in result["candidates"]
    )


def accepted(best, cut):
    return frozenset(pair for pair, (score, _) in best.items() if score >= cut)


def windows(repeats):
    return {
        r[i : i + 19]
        for item in repeats
        for r in (item, _rc(item))
        for i in range(len(r) - 18)
    }


def prepare(prior, selected, best):
    taken = {w for r, w in prior}
    used = set(selected)
    require(all(r in used for r, w in prior), "Unselected prior repeat")
    possible = {k: x for k, x in best.items() if k[0] not in used and x[0] >= min(CUTS)}
    if not possible:
        return []
    covered = windows(used)
    blocked = {r for r in {t for t, w in possible} if windows([r]) & covered}
    history = {z for r, w in prior for z in rings(r, w)}
    return [
        (r, w, p, d, w in taken, bool(rings(r, w) & history), r in blocked)
        for (r, w), (p, d) in possible.items()
    ]


def additions(candidates, rule):
    if rule is None:
        return frozenset()
    cut, check, guard = [rule[x] for x in ("cut", "support", "guard")]
    require(
        cut in CUTS and check in SUPPORT and guard in GUARDS, "Unknown addition setting"
    )
    sizes = Counter()
    explicit = Counter()
    for r, w, p, d, *_ in candidates:
        if p >= cut:
            sizes[r] += 1
            explicit[r] += d
    return frozenset(
        (r, w)
        for r, w, p, d, taken, ring, related in candidates
        if p >= cut
        and not taken
        and (
            check == "all"
            or (check == "direct" and d)
            or (check == "two" and explicit[r] >= 2)
            or (check == "majority" and explicit[r] >= 2 and 2 * explicit[r] > sizes[r])
        )
        and not (guard == "circular" and ring)
        and not (guard == "related" and related)
    )


def combine(parent, alternative, rule):
    a = ranking(parent)
    b = ranking(alternative)
    prior = accepted(a, 0.425)
    replacement = accepted(b, EXTRA["cut"])
    for arm, links in [(parent, prior), (alternative, replacement)]:
        expected = {(x["repeat"], x["spacer"]) for x in arm["chosen"]["links"]}
        require(expected == links, "Parent decision mismatch")
    old = set(parent["selected"])
    require(old <= set(alternative["selected"]), "Missing earlier repeat")
    eligible = prepare(prior, old, b)
    extra = additions(eligible, rule)
    require(not ({w for r, w in prior} & {w for r, w in extra}), "Repeated word")
    return dict(
        prior=sorted(prior),
        replacement=sorted(replacement),
        extra=sorted(extra),
        retained=sorted(prior | extra),
    )
