"""Small, explicit numerical schema. No identities, input paths, labels or comparator features."""

COMMON = """d dupes span starts full distinct intact anchor perfect quality copies join bridges consensus
close mincov maxcov margin neg ties weak coverage depth gap support ind strong clean opposed
other common conflicts mate other_mate shared left right divergent dual replicated nstrand nmate
support_q opposed_q shortest mixture""".split()


def vector(v):
    x = {k: v.get(k, 0) for k in COMMON}
    x["bulk"] = int(v["length"] >= 2)
    x["regular"] = v["inrange"]
    x["ratio"] = x["ind"] / max(1, x["ind"] + x["other"])
    x["density"] = x["copies"] / max(1, x["span"])
    x["flank"] = min(x["left"], x["right"])
    x["double"] = int(x["d"] == 2 and x["ind"] >= 2)
    x["strength"] = x["ind"] - x["other"]
    x["asymmetry"] = x["support_q"] - x["opposed_q"]
    return x
