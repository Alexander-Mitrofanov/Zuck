"""Agreement-risk diagnostics and a family-aware screen, independent of reference data."""

from collections import defaultdict
import features78
import forest78


def risks(x, proxy, primary):
    result = {
        k: {s: forest78.predict(proxy[k], v) for s, v in rows.items()}
        for k, rows in x.items()
    }
    result["absent"] = {
        s: forest78.predict(primary["spacer"], v) for s, v in x["spacer"].items()
    }
    return result


def support(raw, risk):
    families = defaultdict(set)
    for row in raw:
        families[row["canonical_spacer"]].add(features78.canon(row["family_repeat"]))
    return {
        s: min(risk["repeat"][r] for r in repeats) for s, repeats in families.items()
    }


def decide(linked, risk, owner, rule, limited=False):
    selected = {k: set(v) for k, v in linked.items()}
    if limited:
        return selected
    cutoff = rule["repeat"]
    selected["repeat"] = {
        s for s in linked["repeat"] if risk["repeat"].get(s, -1) < cutoff
    }
    for s, score in risk["spacer"].items():
        if owner[s] >= cutoff:
            if score >= rule["guard"]:
                selected["spacer"].discard(s)
        elif risk["absent"][s] < 0.1 and score < rule["rescue"]:
            selected["spacer"].add(s)
    return selected
