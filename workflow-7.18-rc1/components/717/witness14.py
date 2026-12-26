"""Protect two-against-one decisions with contradictory local evidence."""

from collections import defaultdict
from evidence12 import hits
from polish91 import _pairs, _rc, _orientation
from rules12 import apply
from context14 import correct as first


def inspect(s, e, obs, frames):
    owner = e["owner"]
    r = _rc(owner) if e["context"][1] else owner
    t = e["proposal"]
    if [j for j, c in enumerate(s) if c != t[j]] != e["diff"]:
        t = _rc(t)
    observed = set()
    for f, i, lo, w, q, h, g in obs:
        a = i + lo
        b = a + len(w)
        if not all(lo <= j < lo + len(w) for j in e["diff"]):
            continue
        support = all(w[j - lo] == t[j] for j in e["diff"])
        if w != s and not support:
            continue
        for seq, qual in frames[f]:
            if (
                a != max(0, i)
                or b != min(len(seq), i + len(s))
                or seq[a:b] != w
                or qual[a:b] != q
            ):
                continue
            if _orientation(seq, a, b, owner) != (h, g):
                continue
            noise = sum(
                x != y
                for v, u in [(seq[:a][::-1], r[::-1]), (seq[b:], r)]
                for x, y in zip(v, u)
            )
            secondary = sum(
                c != t[j] for j, c in enumerate(w, lo) if j not in e["diff"]
            )
            score = min(ord(q[j - lo]) - 33 for j in e["diff"])
            observed.add((w == s, f, i, noise, secondary, score))
    return sorted(observed)


def extract(changes, reads):
    targets = {
        s: changes["evidence"][s]
        for s, row in changes["decisions"].items()
        if row["reason"] == "shared_neighbor" and changes["evidence"][s]["support"] == 2
    }
    if not targets:
        return {}
    by = hits([(s, e["owner"]) for s, e in targets.items()], reads)
    wanted = {x[0] for s in targets for x in by[s]}
    frames = defaultdict(set)
    for f, x, q, y, p in _pairs(reads):
        if f in wanted:
            frames[f].update([(x, q), (y, p), (_rc(x), q[::-1]), (_rc(y), p[::-1])])
    return {s: inspect(s, e, by[s], frames) for s, e in targets.items()}


def veto(e, context, rows):
    """Check a two-vote extension only. Missing data cannot add a vote."""
    original = [x for x in rows if x[0]]
    proposed = [x for x in rows if not x[0]]
    if not original or min(len({x[k] for x in proposed}) for k in (1, 2)) < 2:
        return "insufficient_span"
    if e["coverage"] < 2 and not any(x[3] == 0 for x in context["checks"]):
        return "partial_neighbor"
    if max(x[5] for x in original) >= max(x[5] for x in proposed) + 10:
        return "quality_deficit"
    if any(x[3] == 0 for x in original) and any(x[3] + x[4] >= 2 for x in proposed):
        return "noisy_witness"
    return None


def protect(base, changes, observations):
    ledger = {s: dict(row) for s, row in changes["decisions"].items()}
    moves = dict(changes["chosen"]["spacer_map"])
    for s, rows in observations.items():
        why = veto(changes["evidence"][s], changes["context"][s], rows)
        if why:
            del moves[s]
            ledger[s].update(accepted=0, reason=why)
    return dict(
        changes,
        chosen=apply(base, moves),
        decisions=ledger,
        witnesses=observations,
        policy="guarded-context",
    )


def correct(base, reads):
    changes = first(base, reads)
    return protect(base, changes, extract(changes, reads))
