"""Screen small repeat families for one periodic explanation of every unit.

The sequence evidence is a competing explanation, not a biological label.
All family sizes and orientations come from the original discovery rows.
"""

from collections import Counter, defaultdict


FIELDS = (
    "period_flag",
    "period_reason",
    "raw_family_size",
    "best_period",
    "period_identity",
    "period_chance",
    "period_repeat_identity",
    "period_spacer_identity",
    "period_cross_identity",
    "period_cross_pairs",
)
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_MAX_QUERY_BASES = 2_000_000
_MAX_UNIT = 256
_MAX_COMPARISONS = 16_000_000


def _rc(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def _blank(reason, size=""):
    return dict.fromkeys(FIELDS, "") | dict(
        period_flag=0, period_reason=reason, raw_family_size=size
    )


def _measure(unit, cut, shift, squares):
    """Compare every base to its cyclic successor at distance shift.

    Repeat and spacer rates partition the comparisons by starting base.
    Cross comparisons count both directions across the two unit junctions.
    The null identity is the sum of squared nucleotide frequencies.
    """
    n = len(unit)
    repeat_hits = spacer_hits = cross_hits = cross = 0
    for i, base in enumerate(unit):
        j = (i + shift) % n
        match = base == unit[j]
        if i < cut:
            repeat_hits += match
        else:
            spacer_hits += match
        if (i < cut) != (j < cut):
            cross += 1
            cross_hits += match
    hits = repeat_hits + spacer_hits
    # Use integer arithmetic at the inclusive identity and excess thresholds.
    passed = (
        10 * hits >= (6 if n % shift == 0 else 7) * n
        and 4 * (n * hits - squares) >= n * n
        and 2 * repeat_hits >= cut
        and 2 * spacer_hits >= n - cut
        and cross >= 16
        and 20 * cross_hits >= 11 * cross
    )
    return passed, dict(
        best_period=shift,
        period_identity=hits / n,
        period_chance=squares / (n * n),
        period_repeat_identity=repeat_hits / cut,
        period_spacer_identity=spacer_hits / (n - cut),
        period_cross_identity=cross_hits / cross,
        period_cross_pairs=cross,
    )


def _best(units, cut, maximum):
    """Prefer a common passing shift, then maximize the weakest identity."""
    squares = {s: sum(c * c for c in Counter(u).values()) for s, u in units.items()}
    best = None
    details = {}
    for shift in range(3, maximum + 1):
        scores = {s: _measure(u, cut, shift, squares[s]) for s, u in units.items()}
        rank = (
            all(passed for passed, _ in scores.values()),
            min(row["period_identity"] for _, row in scores.values()),
            -shift,
        )
        if best is None or rank > best:
            best = rank
            details = {s: row for s, (_, row) in scores.items()}
    return bool(best and best[0]), details


def evaluate(entries, native):
    """Return one audit row per retained 7.1 canonical spacer.

    Multiple raw families report the largest membership and abstain. A raw
    family containing any ambiguous or removed member cannot be flagged.
    Best-period diagnostics can describe a failing displacement. Only
    period_flag indicates passage of all gates by the entire family.
    """
    native = set(native)
    if not native:
        return {}
    members = defaultdict(dict)
    owners = defaultdict(set)
    ambiguous = set()
    conflicts = set()
    bases = 0
    for row in entries:
        repeat = row.get("family_repeat")
        seq = row.get("spacer")
        key = row.get("canonical_spacer")
        if not repeat or not seq or not key:
            raise ValueError("Incomplete native period entry")
        bases += len(repeat) + len(seq)
        if bases > _MAX_QUERY_BASES:
            return {s: _blank("query_limit") for s in native}
        reverse = _rc(repeat)
        opposite = _rc(seq)
        if set(repeat + seq) - set("ACGTN") or key != min(seq, opposite):
            raise ValueError("Invalid native repeat or canonical spacer")
        family = min(repeat, reverse)
        oriented = seq if family == repeat else opposite
        owners[key].add(family)
        if members[family].setdefault(key, oriented) != oriented:
            conflicts.add(family)
        if repeat == reverse or seq == opposite or "N" in repeat or "N" in seq:
            ambiguous.add(family)
    if not native.issubset(owners):
        raise ValueError("Retained spacer absent from native entries")
    sizes = {s: max(len(members[f]) for f in owners[s]) for s in native}
    result = {
        s: _blank("multiple_families", sizes[s]) for s in native if len(owners[s]) > 1
    }
    comparisons = 0
    for family, group in members.items():
        retained = [s for s in group if s in native and len(owners[s]) == 1]
        if not retained:
            continue
        details = {}
        flag = False
        if len(group) > 2:
            reason = "large_family"
        elif not native.issuperset(group):
            reason = "removed_member"
        elif len(retained) != len(group):
            reason = "multiple_families"
        elif family in conflicts:
            reason = "conflicting_orientation"
        elif family in ambiguous:
            reason = "ambiguous_sequence"
        elif any(len(family) + len(seq) > _MAX_UNIT for seq in group.values()):
            reason = "unit_limit"
        else:
            units = {s: family + seq for s, seq in group.items()}
            maximum = min(map(len, units.values())) // 2
            comparisons += max(0, maximum - 2) * sum(map(len, units.values()))
            if comparisons > _MAX_COMPARISONS:
                # Discard earlier decisions too, independent of input order.
                return {s: _blank("comparison_limit", sizes[s]) for s in native}
            flag, details = _best(units, len(family), maximum)
            reason = "periodic_family" if flag else "no_common_period"
        for s in retained:
            result[s] = _blank(reason, sizes[s])
            result[s].update(details.get(s, {}), period_flag=int(flag))
    return result
