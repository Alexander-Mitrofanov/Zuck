"""Place additional observations, comparing boundaries in the repeat's forward frame."""

from collections import defaultdict
from evidence12 import hits, targets
from polish91 import _pairs, _rc, _orientation
from overlaps import anchors, K


def extend(words, by, frames):
    index = defaultdict(set)
    for probe, entries in anchors(words, by, frames).items():
        for side, owner, r, s in entries:
            rev = owner != r
            index[_rc(probe) if rev else probe].add((side ^ rev, r, s, rev))
    extra = defaultdict(set)
    if not index:
        return extra
    for fid, fragments in frames.items():
        for seq, q in fragments:
            placed = defaultdict(set)
            for k in range(len(seq) - K + 1):
                for side, r, s, rev in index.get(seq[k : k + K], ()):
                    a = k - len(r) if side else k + K
                    b = a + len(r)
                    if a < 0 or b > len(seq) or seq[a:b].strip("ACGT"):
                        continue
                    if 10 * sum(c != d for c, d in zip(seq[a:b], r)) <= len(r):
                        # Key the observed boundary BEFORE using target length or bases.
                        placed[k, side].add((r, s, rev))
            for (k, side), placements in placed.items():
                if len(placements) != 1:
                    continue
                r, s, rev = next(iter(placements))
                i = k - len(r) - len(s) if side else k + K + len(r)
                if rev:
                    i = len(seq) - i - len(s)
                    x, y = _rc(seq), q[::-1]
                else:
                    x, y = seq, q
                lo, hi = max(0, -i), min(len(s), len(x) - i)
                if hi <= lo:
                    continue
                a, b = i + lo, i + hi
                word = x[a:b]
                if word.strip("ACGT"):
                    continue
                if (
                    sum(c != t for c, t in zip(word, s[lo:hi], strict=True))
                    > 1 + len(word) // 9
                ):
                    continue
                row = (fid, i, lo, word, y[a:b], *_orientation(x, a, b, r))
                if row not in by[s]:
                    extra[s].add(row)
    return extra


def collect(base, reads):
    if iter(reads) is reads:
        raise ValueError("Provide reusable paired observations")
    words = list(targets(base))
    by = hits(words, reads)
    frames = defaultdict(set)
    for f, x, q, y, p in _pairs(reads):
        frames[f].update([(x, q), (y, p), (_rc(x), q[::-1]), (_rc(y), p[::-1])])
    return words, by, frames, extend(words, by, frames)
