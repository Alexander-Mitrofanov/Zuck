"""Exact shortcuts for the Rapid vote columns and pair-to-offset matching.

This implementation leaves the selected repeats, candidate universe, ranking
models, tie behavior and decision thresholds unchanged. The original routines
are the fallback when the same fragment can vote more than once.
"""

from segments15 import separate as maximum
from fastfeatures17 import choose as duplicates

CLIPPED = tuple(max(1, min(30, i - 33)) for i in range(256))


def distinct(records):
    """If each fragment has only one placement, each offset can take any incoming edge."""
    n = len(records)
    if n < 2:
        return n
    values = {r.frag.fid for r in records}
    if len(values) == n:
        return len({r.start for r in records})
    # Disjoint offset sets also give an immediate maximum.
    if len({r.start for r in records}) == n:
        return len(values)
    return maximum(records)


def single(s, x):
    n = len(s)
    full = x.text == s
    if full:
        q = min(x.qual)
        return s, dict(
            mincov=1,
            mean=1.0,
            maxcov=1,
            uncovered=0,
            weak=n,
            floor=1,
            margin=1,
            opposed=0,
            tied=0,
            quality=ord(q) - 33,
            weighted=CLIPPED[ord(q)],
            q_loss=0,
            conflict=0,
            total=1,
        )
    lo = x.lo
    hi = lo + len(x.text)
    missed = [ord(x.qual[i]) for i, b in enumerate(x.text) if s[i + lo] != b]
    errors = len(missed)
    match = len(x.text) - errors
    score = -CLIPPED[max(missed)] if errors else 0
    return s[:lo] + x.text + s[hi:], dict(
        mincov=0,
        mean=match / n,
        maxcov=int(match > 0),
        uncovered=n - match,
        weak=n,
        floor=int(len(x.text) == n),
        margin=-int(errors > 0),
        opposed=errors,
        tied=n - len(x.text),
        quality=0,
        weighted=score,
        q_loss=errors,
        conflict=0,
        total=1,
    )


def tally(s, obs):
    """Keep scalar vote counts for the expected letter and allocate rivals sparsely."""
    if len(obs) == 1:
        return single(s, obs[0])
    if len({v.frag.fid for v in obs}) != len(obs):
        return duplicates(s, obs)
    n = len(s)
    cov = [0] * n
    weighted = [0] * n
    quality = 256
    other = {}
    for v in obs:
        lo = v.lo
        for i, b in enumerate(v.text, lo):
            q = ord(v.qual[i - lo])
            if s[i] == b:
                cov[i] += 1
                weighted[i] += CLIPPED[q]
                if quality > q:
                    quality = q
            else:
                col = other.setdefault(i, {})
                a, w = col.get(b, (0, 0))
                col[b] = (a + 1, w + CLIPPED[q])
    top = list(s)
    margin = cov.copy()
    net = cov.copy()
    for i, counts in other.items():
        best = weighted[i]
        champion = s[i]
        high = runner = 0
        for b, (a, w) in counts.items():
            net[i] += a
            if a > high:
                high = a
            if w > runner:
                runner = w
            if w > best:
                champion, best = b, w
            elif w == best:
                champion = s[i]
        top[i] = champion
        margin[i] -= high
        weighted[i] -= runner
    zeros = cov.count(0)
    return "".join(top), dict(
        mincov=min(cov),
        mean=sum(cov) / n,
        maxcov=max(cov),
        uncovered=zeros,
        weak=zeros + cov.count(1),
        floor=min(net),
        margin=min(margin),
        opposed=sum(a < 0 for a in margin),
        tied=margin.count(0),
        quality=0 if zeros else quality - 33,
        weighted=min(weighted),
        q_loss=sum(a < 0 for a in weighted),
        conflict=0,
        total=max(net),
    )
