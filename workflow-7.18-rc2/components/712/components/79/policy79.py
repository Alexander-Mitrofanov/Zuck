"""Select additional canonical spacer types. All inputs are available at prediction."""

from assembly79 import neighborhood

# These hand-selected thresholds are development choices, not calibrated risks.
RULE = dict(
    max_risk=0.5,
    min_family=6,
    min_length_count=2,
    max_deviation=1,
    min_diversity=0.5,
    min_quality=25,
    min_anchor=10,
    max_edits=1,
    allow_shallow_join=True,
    min_aligned=1000,
    max_mismatch=0.005,
)


def decision(z, linked, rule):
    if z["repeat"] not in linked:
        return "unlinked_family"
    if z["stable"] != 2:
        return "uncertain_cut"
    if z["size"] < rule["min_family"]:
        return "small_family"
    if not max(z["repeat_risk"], z["family_risk"]) <= rule["max_risk"]:
        return "family_disagreement"
    if z["delta"] > rule["max_deviation"] or z["common"] < rule["min_length_count"]:
        return "unusual_length"
    if z["conflicts"]:
        return "near_prior"
    if z["diversity"] < rule["min_diversity"]:
        return "low_complexity"
    if z["edits"] > rule["max_edits"] or z["anchor"] < rule["min_anchor"]:
        return "weak_junction"
    if z["fragments"] < 2 or z["offsets"] < 2 or z["qmin"] < rule["min_quality"]:
        return "weak_support"
    if z["min_depth"] >= 2:
        return "replicated"
    if (
        rule["allow_shallow_join"]
        and z["min_depth"] == 1
        and not z["direct"]
        and z["overlap"] >= 13
        and not z["edits"]
        and z["aligned"] >= rule["min_aligned"]
        and z["differences"] <= rule["max_mismatch"] * z["aligned"]
    ):
        return "anchored_join"
    return "single_depth"


def select(evidence, rows, cuts, rule):
    base = set(evidence["linked"]["spacer"])
    if evidence.get("limited"):
        return [], [], base
    linked = set(evidence["linked"]["repeat"])
    proposed = set()
    out = []
    for row in rows:
        reason = decision(row, linked, rule)
        eligible = reason in ("replicated", "anchored_join")
        if eligible:
            proposed.add(row["sequence"])
        out.append(dict(row, reason=reason, decision="add" if eligible else "review"))
    if len(proposed) > 4096:
        raise ValueError("Too many proposed additions")
    # Reject both alternatives when the same library supports similar new types.
    ambiguous = {s for s in proposed if neighborhood(s, proposed - {s})}
    for z in out:
        if z["decision"] == "add" and z["sequence"] in ambiguous:
            z.update(reason="competing_addition", decision="review")
    return out, cuts, base | (proposed - ambiguous)
