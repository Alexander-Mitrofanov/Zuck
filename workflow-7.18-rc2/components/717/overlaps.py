"""Count paired observations placed across a complete repeat using adjacent context."""

from collections import defaultdict
from evidence12 import hits, targets
from polish91 import _pairs, _rc, _orientation
from context14 import flanks

K = 12


def neighbors(word):
    yield word
    for j, c in enumerate(word):
        for other in "ACGT":
            if c != other:
                yield word[:j] + other + word[j + 1 :]


def anchors(words, by, frames):
    # Every key is in the canonical spacer frame. A key is built only from
    # an intact original. The proposed spacer sequence plays no role here.
    index = defaultdict(set)
    for s, r in words:
        orig = [x for x in by[s] if x[3] == s]
        if len({x[0] for x in orig}) != 1:
            continue
        side = {k for k in (5, 6) for x in orig if x[k]}
        if len(side) != 1:
            continue
        reverse = side == {6}
        owner = _rc(r) if reverse else r
        for row in orig:
            for n, word in enumerate(flanks(s, r, row, frames, reverse)):
                if len(word) < K or word.strip("ACGT"):
                    continue
                context = word if n else word[::-1]
                for probe in neighbors(context):
                    index[probe].add((n, owner, r, s))
    return index


def extend(words, by, frames):
    index = anchors(words, by, frames)
    extra = defaultdict(set)
    for fid, fragments in frames.items():
        for seq, q in fragments:
            placed = defaultdict(set)
            for k in range(len(seq) - K + 1):
                for side, owner, r, s in index.get(seq[k : k + K], ()):
                    # Left flank: neighbor, owner, spacer. Right flank is reversed in order.
                    a = k - len(owner) if side else k + K
                    b = a + len(owner)
                    if a < 0 or b > len(seq):
                        continue
                    i = a - len(s) if side else b
                    lo = max(0, -i)
                    hi = min(len(s), len(seq) - i)
                    if hi <= lo or seq[a:b].strip("ACGT"):
                        continue
                    if 10 * sum(c != d for c, d in zip(seq[a:b], owner)) > len(owner):
                        continue
                    placed[i, side, r].add(s)
            for (i, side, r), placements in placed.items():
                if len(placements) != 1:
                    continue
                s = next(iter(placements))
                lo = max(0, -i)
                hi = min(len(s), len(seq) - i)
                a, b = i + lo, i + hi
                word = seq[a:b]
                if word.strip("ACGT"):
                    continue
                # One disputed position can be arbitrary. The rest of the
                # visible spacer must also be consistent with a short overlap.
                d = sum(c != t for c, t in zip(word, s[lo:hi]))
                if d > 1 + len(word) // 9:
                    continue
                row = (fid, i, lo, word, q[a:b], *_orientation(seq, a, b, r))
                if row not in by[s]:
                    extra[s].add(row)
    return extra


def collect(base, reads):
    words = list(targets(base))
    by = hits(words, reads)
    frames = defaultdict(set)
    for f, x, q, y, p in _pairs(reads):
        frames[f].update([(x, q), (y, p), (_rc(x), q[::-1]), (_rc(y), p[::-1])])
    extra = extend(words, by, frames)
    return words, by, frames, extra
