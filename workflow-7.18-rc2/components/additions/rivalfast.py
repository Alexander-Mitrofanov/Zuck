"""Summarize competing boundary choices using the first pass only."""

from collections import defaultdict
from itertools import chain
from fastdetect17 import eligible, near, strength
from polish91 import _canon, _rc


def tags(t):
    # A true near match as defined by fastdetect shares at least 11 bases.
    for i in range(len(t) - 10):
        yield _canon(t[i : i + 11])


def relative(v, u):
    n = v["words"]
    left = 3 * v["both"] + v["ends"] + v["diverse"]
    other = 3 * u["both"] + u["ends"] + u["diverse"]
    return dict(
        stronger=int(strength(u) > strength(v)),
        diff=v["length"] - u["length"],
        gap=abs(v["length"] - u["length"]),
        r_both=(1 + v["both"]) / (1 + u["both"]),
        r_max=(1 + max(v["left"], v["right"])) / (1 + max(u["left"], u["right"])),
        r_ends=(1 + v["ends"]) / (1 + u["ends"]),
        r_depth=(1 + v["pairs"]) / (1 + u["pairs"]),
        r_keys=n / (1 + u["words"]),
        r_div=(1 + v["diverse"]) / (1 + u["diverse"]),
        r_mix=(1 + left) / (1 + other),
        diff_both=v["both"] - u["both"],
        diff_keys=n - u["words"],
        diff_ends=v["ends"] - u["ends"],
        diff_mix=left - other,
        r_letters=v["letters"] - u["letters"],
    )


def features(raw):
    keys = sorted(t for t, v in raw.items() if eligible(v, depth=2, ends=0, diverse=1))
    idx = defaultdict(set)
    if len(keys) > 4096:
        raise ValueError("Too many overlapping candidates")
    for t in keys:
        for tag in tags(t):
            idx[tag].add(t)
    for t in keys:
        v = raw[t]
        neighbors = sorted(
            x
            for x in set(chain.from_iterable(idx[tag] for tag in tags(t)))
            if x != t and near(x, t)
        )
        rc = _rc(t)
        sub = [x for x in neighbors if x in t or x in rc]
        sup = [x for x in neighbors if t in x or rc in x]

        def rival(group):
            return max(group, key=lambda x: strength(raw[x]), default=None)

        n = v["words"]
        row = {
            k: v[k]
            for k in ("pairs", "words", "ends", "both", "letters", "diverse", "length")
        }
        row.update(
            contacts=max(v["left"], v["right"]),
            any_div=max(v["before"], v["after"]),
            cc=min(v["left_max"], v["right_max"]),
            dominance=max(v["left_max"], v["right_max"]),
            end_rate=v["ends"] / n,
            dual_rate=v["both"] / n,
            purity=v["both"] / max(1, v["ends"]),
            tags=len(neighbors),
            narrow=len(sub),
            wider=len(sup),
            ranks=sum(strength(raw[x]) > strength(v) for x in neighbors),
            active=sum(raw[x]["ends"] > 0 for x in neighbors),
        )
        for name, group in [("near", neighbors), ("core", sub), ("long", sup)]:
            k = rival(group)
            u = raw[k] if k else dict.fromkeys(v, 0)
            for tag, b in relative(v, u).items():
                row[name + "_" + tag] = b
        yield t, row
