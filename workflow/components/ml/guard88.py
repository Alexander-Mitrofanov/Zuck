"""Apply a per-owner limit to standalone spacer demotions, then protect repeats."""

from structure86 import structure


def protect(calls, links):
    """Return original primary calls plus conservative ownership-based restorations.

    Every spacer must have at least one original owner. A repeat can have
    no spacer links. The third field of an owner link is ignored.
    """
    scores = {"repeat": {}, "spacer": {}}
    keep = {"repeat": set(), "spacer": set()}
    for row in calls:
        try:
            target, word = row["target"], row["sequence"]
            score, flag = float(row["strict"]), row["primary"]
        except (KeyError, TypeError, ValueError, OverflowError) as exc:
            raise ValueError("Malformed score record") from exc
        if target not in ("repeat", "spacer") or not isinstance(word, str) or not word:
            raise ValueError("Invalid inventory item")
        if word in scores[target]:
            raise ValueError("Duplicate inventory item")
        if not 0 <= score <= 1 or flag not in (0, 1, "0", "1"):
            raise ValueError("Invalid strict score or primary flag")
        scores[target][word] = score
        if flag in (1, "1"):
            keep[target].add(word)

    owned = {r: set() for r in scores["repeat"]}
    linked = set()
    for r, s, _ in links:
        if r not in owned or s not in scores["spacer"]:
            raise ValueError("Unknown repeat or spacer in owner link")
        owned[r].add(s)
        linked.add(s)
    if linked != scores["spacer"].keys():
        raise ValueError("Missing spacer owner")

    # Evaluate every owner against the same starting calls. Never spend the
    # budget released by another owner's restoration on a higher-scored type.
    restore = set()
    for words in owned.values():
        budget = len(words) // 10
        demoted = words - keep["spacer"]
        if len(demoted) > budget:
            # First score outside the budget. Restore the entire tie block.
            cutoff = sorted(scores["spacer"][s] for s in demoted)[budget]
            restore.update(s for s in demoted if scores["spacer"][s] >= cutoff)
    keep["spacer"].update(restore)

    for r in scores["repeat"].keys() - keep["repeat"]:
        retained = owned[r] & keep["spacer"]
        if len(retained) >= 2 and structure(r, retained)["st_components"] >= 2:
            keep["repeat"].add(r)
    return keep
