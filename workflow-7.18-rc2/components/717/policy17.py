"""Frozen 7.17 boundary and competing placement policy. No labels or auxiliary callers."""

import borders17
import repeats17
from polish91 import _rc


# The first pass can split a repeat core. Do not recruit more intervals to
# the core that was just split or recreate a previously removed boundary.
def eligible(chosen, cuts, rows):
    prior = {c["original"] for c in cuts}
    revised = {c["prior"] for c in cuts}
    current = set(chosen["spacer"])
    supported = current | {
        x["word"] for x in rows if x["starts"] and x["clean"] and x["unambiguous"]
    }
    words = {strand for s in supported if len(s) >= 20 for strand in (s, _rc(s))}
    lengths = sorted(set(map(len, words)))

    def covered(s):
        return any(
            s[j : j + n] in words
            for n in lengths
            if n < len(s)
            for j in range(len(s) - n + 1)
        )

    out = []
    for row in rows:
        s = row["word"]
        if (
            row["starts"] >= 2
            and s not in current
            and (row["owner"] in revised or s in prior or covered(s))
        ):
            # Leave the fragment counts available to veto a conflicting withdrawal.
            row = dict(row, unambiguous=False)
        out.append(row)
    return out


def resolve(chosen, reads):
    data = borders17.prepare(chosen, reads)
    cuts = borders17.proposals(chosen, data, short=2)
    v = borders17.apply(chosen, cuts)
    rows = eligible(v, cuts, repeats17.analyze(v, reads))
    new, events = repeats17.call(v, rows, depth=2, clean=1, move=3)
    return new, dict(cuts=cuts, placements=events)
