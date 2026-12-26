"""Reconcile substitutions only within compatible neighboring spacer contexts."""

from collections import defaultdict
from evidence12 import hits, targets, propose
from polish91 import _pairs, _rc, _orientation
from refine12 import refine
from rules12 import apply

WINDOW = 12


def collect(base, reads, search=hits):
    if iter(reads) is reads:
        raise ValueError("Provide reusable paired observations")
    words = list(targets(base))
    by = search(words, reads)
    evidence = {s: v for s, r in words if (v := propose(s, r, by[s])) is not None}
    joint = refine(base, evidence)
    needed = {
        s
        for s, v in joint["decisions"].items()
        if v["accepted"] or v["reason"] == "defer"
    }
    ids = {x[0] for s in needed for x in by[s]}
    frames = defaultdict(set)
    if ids:
        for f, a, q, b, p in _pairs(reads):
            if f in ids:
                frames[f].update([(a, q), (b, p), (_rc(a), q[::-1]), (_rc(b), p[::-1])])
    context = {s: compare(s, evidence[s], by[s], frames) for s in sorted(needed)}
    return joint, context


def flanks(s, r, row, frames, reverse):
    """Recover the read in the original canonical spacer frame.

    Context has to lie on that same read. Unplaced mates are never used.
    A repeated placement with two possible flanks contributes neither.
    """
    f, i, lo, w, q, h, g = row
    a, b = i + lo, i + lo + len(w)
    options = set()
    for x, y in frames[f]:
        if a != max(0, i) or b != min(len(x), i + len(s)) or x[a:b] != w or y[a:b] != q:
            continue
        if _orientation(x, a, b, r) != (h, g):
            continue
        sides = [x[:a][::-1], x[b:]]

        # A nearby word is informative only across a complete matching owner.
        # Tolerate substitutions in the repeat, including its 9-base hook.
        def neighbor(v, owner):
            if len(v) < len(owner) + WINDOW or v[: len(owner)].strip("ACGT"):
                return ""
            if 10 * sum(c != d for c, d in zip(v, owner)) > len(owner):
                return ""
            return v[len(owner) : len(owner) + WINDOW]

        owner = _rc(r) if reverse else r
        options.add((neighbor(sides[0], owner[::-1]), neighbor(sides[1], owner)))
    if not options:
        raise ValueError("Observation absent from paired reads")
    if len(options) != 1:
        return ("", "")
    return next(iter(options))


def compare(s, e, obs, frames):
    # Use the proposal orientation that actually differs at the nominated sites.
    t = e["proposal"]
    diff = e["diff"]
    choices = [
        w for w in [t, _rc(t)] if [j for j, c in enumerate(w) if c != s[j]] == diff
    ]
    if len(choices) != 1:
        return dict(shared=0, divergent=0, ambiguous=True, checks=[])
    w = choices[0]
    origins = [x for x in obs if x[3] == s]
    r = e["owner"]
    reverse = bool(e["context"][1])
    checks = set()
    agree = set()
    conflicts = defaultdict(set)
    for row in obs:
        f, i, lo, word, *_ = row
        if not all(lo <= j < lo + len(word) and word[j - lo] == w[j] for j in diff):
            continue
        alt = flanks(s, r, row, frames, reverse)
        for orig in origins:
            if f == orig[0]:
                continue
            for side, (a, b) in enumerate(
                zip(flanks(s, r, orig, frames, reverse), alt, strict=True)
            ):
                if min(len(a), len(b)) < WINDOW or (a + b).strip("ACGT"):
                    continue
                d = sum(x != y for x, y in zip(a, b, strict=True))
                checks.add((side, f, i, d))
                if d <= 1:
                    agree.add(f)
                if d >= 4:
                    conflicts[side, b].add((f, i))
    # An existing edit is reversible only with replicated, concordant counterevidence.
    dissent = max(
        (
            min(len({v[0] for v in vs}), len({v[1] for v in vs}))
            for vs in conflicts.values()
        ),
        default=0,
    )
    return dict(
        shared=len(agree), divergent=dissent, ambiguous=False, checks=sorted(checks)
    )


def resolve(base, joint, context, policy="context"):
    if policy not in ("context", "guard", "extension", "unrestricted"):
        raise ValueError("Unknown policy")
    moves = dict(joint["chosen"]["spacer_map"])
    decisions = {s: dict(v) for s, v in joint["decisions"].items()}
    for s, ctx in context.items():
        row = decisions[s]
        if s in moves:
            if (
                policy in ("guard", "context")
                and ctx["divergent"] >= 2
                and not ctx["shared"]
            ):
                del moves[s]
                row.update(accepted=0, reason="distinct_neighbors")
        elif row["reason"] == "defer" and policy != "guard":
            if policy == "unrestricted" or (ctx["shared"] and not ctx["divergent"]):
                moves[s] = joint["evidence"][s]["proposal"]
                row.update(
                    accepted=1,
                    reason="shared_neighbor" if ctx["shared"] else "unrestricted",
                )
    if moves.keys() & set(moves.values()):
        raise ValueError("Chained replacement")
    return dict(
        chosen=apply(base, moves),
        decisions=decisions,
        context=context,
        evidence=joint["evidence"],
        policy=policy,
    )


def correct(base, reads):
    return resolve(base, *collect(base, reads))
