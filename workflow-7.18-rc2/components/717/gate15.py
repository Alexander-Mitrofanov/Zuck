"""Last independent-start check for any proposed addition. Never remove the only fallback."""

from select15 import choose as propose


def choose(raw, scores):
    additions, withheld = propose(raw, scores)
    singles = {v["seq"] for v in raw if v["starts"] < 2}
    add = {s: reason for s, reason in additions.items() if s not in singles}
    drop = {s: t for s, t in withheld.items() if t not in additions or t in add}
    return add, drop
