"""Measure independent observations in a repeat's forward frame.

All inputs come from this library. A candidate is a word *between* repeat
placements. A fragment reaching only one repeat can corroborate an interval.
"""

from collections import defaultdict, Counter
from typing import NamedTuple
from polish91 import _pairs, _rc, _canon

LOW, HIGH = 21, 54
SEED = 7


def diff(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


class Piece(NamedTuple):
    fid: int
    mate: int
    rev: bool
    x: str
    q: str
    left: int
    right: int
    flank: int
    errors: int

    @property
    def text(self):
        return self.x[self.left : self.right]


class Obs(NamedTuple):
    frag: Piece
    start: int
    lo: int
    text: str
    qual: str
    direct: bool
    distance: int
    contexts: tuple

    @property
    def fid(self):
        return self.frag.fid

    def covers(self, d):
        return self.lo <= d[0] and self.lo + len(self.text) > d[-1]

    def base(self, j):
        return self.text[j - self.lo]


def search_index(repeats):
    idx = defaultdict(list)
    for r in sorted(repeats):
        for i in range(len(r) - SEED + 1):
            idx[r[i : i + SEED]].append((r, i))
    return idx


def anchors(x, idx):
    # All available repeat letters count. Allow a substitution per 10 bases.
    seen = set()
    out = []
    for i in range(len(x) - SEED + 1):
        for r, pos in idx.get(x[i : i + SEED], ()):
            a = i - pos
            if (r, a) in seen:
                continue
            seen.add((r, a))
            b = a + len(r)
            lo = max(0, a)
            hi = min(b, len(x))
            width = hi - lo
            if width < 8:
                continue
            core = x[lo:hi]
            if core.strip("ACGT"):
                continue
            edits = diff(core, r[lo - a : hi - a])
            if 10 * edits <= width:
                out.append((r, a, b, width, edits))
    return out


def segment(chosen, reads):
    sizes = defaultdict(set)
    for row in chosen["links"]:
        r = row["repeat"]
        if 19 <= len(r) <= 60 and not r.strip("ACGT") and r != _rc(r):
            sizes[r].add(row["spacer"])
    idx = search_index(sizes)
    full = defaultdict(list)
    prefix = defaultdict(list)
    suffix = defaultdict(list)
    if not idx:
        return sizes, full, prefix, suffix
    used = set()
    for f, a, qa, b, qb in _pairs(reads):
        if f in used:
            continue
        used.add(f)
        for m, (seq, qual) in enumerate(((a, qa), (b, qb))):
            for rev, (x, q) in enumerate(((seq, qual), (_rc(seq), qual[::-1]))):
                hits = anchors(x, idx)
                for r, i, j, n, e in hits:
                    common = f, m, bool(rev), x, q
                    if 10 <= len(x) - j < HIGH + 8:
                        prefix[r].append(Piece(*common, j, len(x), n, e))
                    if 10 <= i < HIGH + 8:
                        suffix[r].append(Piece(*common, 0, i, n, e))
                    for s, k, l, h, g in hits:
                        if r != s or not LOW <= k - j <= HIGH or x[j:k].strip("ACGT"):
                            continue
                        if any(u != r and (v == j or w == k) for u, w, v, _, _ in hits):
                            continue
                        full[r].append(Piece(*common, j, k, min(n, h), e + g))
    return sizes, full, prefix, suffix


def placements(s, r, arms, side):
    n = len(s)
    for a in arms:
        if side == 0:
            if len(a.text) != n:
                continue
            start = a.left
        elif side == 1:
            start = a.left
        else:
            start = a.right - n
        lo = max(0, -start)
        hi = min(n, len(a.x) - start)
        if hi - lo < 10:
            continue
        x = a.x[start + lo : start + hi]
        if x.strip("ACGT"):
            continue
        # Reject the vast majority of unrelated sequences early.
        errors = 0
        limit = min(4, 1 + len(x) // 10)
        for j, c in enumerate(x, lo):
            errors += s[j] != c
            if errors > limit:
                break
        else:
            if side != 0 and len(x) == n:
                extra = a.x[start + n :] if side == 1 else a.x[:start]
                other = r[: len(extra)] if side == 1 else r[len(r) - len(extra) :]
                if len(extra) >= 8 or diff(extra, other) > 1:
                    continue
            left = start - len(r)
            right = start + n + len(r)
            ctx = (
                a.x[left - 12 : left] if left >= 12 else "",
                a.x[right : right + 12] if right + 12 <= len(a.x) else "",
            )
            yield Obs(
                a,
                start,
                lo,
                x,
                a.q[start + lo : start + hi],
                not side,
                errors,
                tuple(v if not v.strip("ACGT") else "" for v in ctx),
            )


def locate(s, r, arms):
    by = {}
    for i, pieces in enumerate(arms):
        for x in placements(s, r, pieces, i):
            key = (x.fid, x.frag.mate, x.frag.rev, x.start)
            if key not in by:
                by[key] = x
    return list(by.values())


def separate(obs):
    """Maximum number of one-to-one fragment to offset matches."""
    d = defaultdict(set)
    for x in obs:
        d[x.fid].add(x.start)
    taken = {}

    def augment(fid, seen):
        for start in sorted(d[fid]):
            if start in seen:
                continue
            seen.add(start)
            if start not in taken or augment(taken[start], seen):
                taken[start] = fid
                return True
        return False

    return sum(augment(f, set()) for f in sorted(d))


def count(obs):
    return len({x.fid for x in obs})


def calls(s, obs):
    # Discard both votes of a fragment when its mates disagree at a position.
    cols = [defaultdict(set) for _ in s]
    for x in obs:
        for i, c in enumerate(x.text, x.lo):
            cols[i][x.fid].add(c)
    return [Counter(next(iter(v)) for v in col.values() if len(v) == 1) for col in cols]


def neighbor(s, family):
    matches = []
    for t in family:
        if len(t) != len(s) or t == _canon(s):
            continue
        for w in [t, _rc(t)]:
            if sum(a != b for a, b in zip(s[:10], w[:10])) > 4:
                continue
            d = [i for i, c in enumerate(w) if c != s[i]]
            if 0 < len(d) <= 4:
                matches.append((len(d), w, d))
    return sorted(matches)


def bridges(r, prefix, suffix, sizes):
    """Generate an interval from proper overlapping terminal pieces only."""
    found = defaultdict(set)
    if len(prefix) * len(suffix) > 50000:
        return {}
    for a in prefix:
        u = a.text
        if not 13 <= len(u) < HIGH or u.strip("ACGT"):
            continue
        for b in suffix:
            v = b.text
            if a.fid == b.fid or not 13 <= len(v) < HIGH or v.strip("ACGT"):
                continue
            if min(a.flank, b.flank) < 14 or a.errors + b.errors > 2:
                continue
            for n in sizes:
                k = len(u) + len(v) - n
                if not 12 <= k < min(len(u), len(v)):
                    continue
                if u[-k:] == v[:k]:
                    found[u + v[k:]].add((a.fid, b.fid, k))
    return found
