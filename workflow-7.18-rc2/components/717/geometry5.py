"""Inspect observed mates and the physical placement of a paired overlap."""

from polish91 import _canon, _orientation


def overlap(s, r, obs, frames, f):
    records = [x for x in obs if x[0] == f]
    if len(records) != 2:
        return None
    positions = []
    for _, i, lo, w, q, h, g in records:
        a = i + lo
        b = a + len(w)
        seqs = {
            seq
            for seq, qual in frames[f]
            if a == max(i, 0)
            and b == min(len(seq), i + len(s))
            and seq[a:b] == w
            and qual[a:b] == q
            and _orientation(seq, a, b, r) == (h, g)
        }
        if len(seqs) != 1:
            return None
        positions.append((next(iter(seqs)), i))
    (x, a), (y, b) = positions
    if _canon(x) == _canon(y):
        return None
    lo = max(-a, -b)
    hi = min(len(x) - a, len(y) - b)
    if hi - lo < 35:
        return None
    errors = sum(x[j + a] != y[j + b] for j in range(lo, hi))
    if 15 * errors > hi - lo:
        return None
    return (lo, hi)


def double(s, r, obs, frames, f, diff):
    bounds = overlap(s, r, obs, frames, f)
    if bounds is None:
        return False
    return all(
        bounds[0] <= j < bounds[1]
        and len({x[3][j - x[2]] for x in obs if x[0] == f}) == 1
        for j in diff
    )
