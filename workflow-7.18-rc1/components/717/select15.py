"""Final decision policy. Two alternatives with comparably weak support both stay."""

from rank15 import compare
from alternatives15 import strong_events
from segments15 import diff
from polish91 import _rc


def choose(raw, scores):
    add, actions = compare(raw, scores, threshold=0.75, veto="unrestricted", cut=0.70)
    rows = {v["seq"]: v for v in raw if not v["ambiguous"]}
    mixed = strong_events(rows)
    drop = {}
    for s, t in actions.items():
        v = rows[s]
        u = rows[t]
        distance = min(diff(s, t), diff(s, _rc(t)))
        confidence = scores[t] if t in add else 1 - scores[t]
        if confidence - (1 - scores[s]) < 0.15:
            continue
        if not (u["intact"] or u["mincov"] >= 1):
            continue
        if distance == 1 and mixed - {tuple(sorted((s, t)))}:
            # One-base secondary alleles matter most in a mixed sample.
            if v["mixture"] or u["mixture"] or scores[s] < 0.94:
                continue
        if distance >= 2 and v["mixture"] and v["mincov"] and v["margin"] == 0:
            continue
        drop[s] = t
    return add, drop
