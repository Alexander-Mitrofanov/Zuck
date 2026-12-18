"""Identify substitution hypotheses from single-library reads.

Sequence evidence only. No input metadata, simulator settings, genome sequences,
annotations or calls from the other methods enter this module.
"""

from collections import defaultdict
from polish91 import _pairs, _rc, _canon, _orientation

K = 9


def owners(chosen):
    index = defaultdict(set)
    for row in chosen["links"]:
        index[row["spacer"]].add(row["repeat"])
    if sorted(index) != sorted(chosen["spacer"]) or any(_canon(s) != s for s in index):
        raise ValueError("Invalid 7.11 spacer links")
    return index


def queries(chosen):
    return set(chosen["spacer"]) | {r["repeat"] for r in chosen["links"]}


def targets(chosen):
    for s, rs in sorted(owners(chosen).items()):
        if len(rs) != 1 or s.strip("ACGT") or not 20 <= len(s) <= 64 or _rc(s) == s:
            continue
        r = next(iter(rs))
        if len(r) >= 19 and not r.strip("ACGT") and _rc(r) != r:
            yield s, r


def hits(words, reads):
    # Both orientations share the same index. Express offsets and qualities
    # in the canonical spacer's frame before counting fragments.
    seeds = defaultdict(list)
    for s, r in words:
        for rev, w in [(False, s), (True, _rc(s))]:
            for i in range(len(s) - K + 1):
                seeds[w[i : i + K]].append((s, r, rev, i))
    by = defaultdict(set)
    if not seeds:
        return by
    for fid, a, qa, b, qb in _pairs(reads):
        for x, q in ((a, qa), (b, qb)):
            seen = set()
            for j in range(len(x) - K + 1):
                for s, r, rev, off in seeds.get(x[j : j + K], ()):
                    n = len(s)
                    start = j - off
                    if start + n < 12 or start > len(x) - 12:
                        continue
                    tag = s, rev, start
                    if tag in seen:
                        continue
                    seen.add(tag)
                    y, quality, i = (
                        (_rc(x), q[::-1], len(x) - start - n) if rev else (x, q, start)
                    )
                    lo = max(0, -i)
                    hi = min(n, len(y) - i)
                    word = y[lo + i : hi + i]
                    if word.strip("ACGT"):
                        continue
                    budget = min(3, len(word) // 10)
                    for pos, c in enumerate(word, lo):
                        budget -= c != s[pos]
                        if budget < 0:
                            break
                    if budget < 0:
                        continue
                    hooks = _orientation(y, lo + i, hi + i, r)
                    if len(word) < 17 and not any(hooks):
                        continue
                    by[s].add((fid, i, lo, word, quality[lo + i : hi + i], *hooks))
    return by


def sample(rows):
    return len({r[0] for r in rows}), len({r[1] for r in rows})


def propose(s, r, obs):
    # At most one observation per fingerprint and allele per column.
    # A conflict within one fingerprint still vetoes acceptance.
    original = [x for x in obs if x[3] == s]
    if len({x[0] for x in original}) != 1 or not any(x[5] or x[6] for x in original):
        return None
    col = [defaultdict(set) for c in s]
    for fid, i, lo, w, q, h1, h2 in obs:
        for j, c in enumerate(w, lo):
            col[j][c].add(fid)
    counts = [{c: len(f) for c, f in v.items()} for v in col]
    winner = "".join(min(v, key=lambda c: (-v[c], c)) for v in counts)
    diff = [j for j, c in enumerate(s) if c != winner[j]]
    if not diff or len(diff) > 3:
        return None
    first, last = min(diff), max(diff)

    def agrees(x):
        return winner[x[2] : x[2] + len(x[3])] == x[3]

    full = [x for x in obs if x[3] == winner]
    span = [
        x
        for x in obs
        if x[2] <= first
        and x[2] + len(x[3]) > last
        and all(x[3][j - x[2]] == winner[j] for j in diff)
    ]
    clean = [x for x in span if agrees(x)]
    anchored = [x for x in clean if x[5] or x[6]]
    anchored_full = [x for x in full if x[5] or x[6]]
    changed_q = min((ord(x[4][j - x[2]]) - 33 for x in span for j in diff), default=-1)
    return dict(
        owner=r,
        proposal=_canon(winner),
        diff=diff,
        fragments=sample(obs)[0],
        context=[sample([x for x in obs if x[k]])[0] for k in (5, 6)],
        conflicts=sum(
            sum(map(len, v.values())) - len(set().union(*v.values())) for v in col
        ),
        strict=int(
            all(2 * v[c] > sum(v.values()) for v, c in zip(counts, winner, strict=True))
        ),
        minority=max(
            n
            for v, c in zip(counts, winner, strict=True)
            for a, n in v.items()
            if a != c
        ),
        original_support=max(len(col[j][s[j]]) for j in diff),
        support=min(counts[j][winner[j]] for j in diff),
        coverage=min(v[c] for v, c in zip(counts, winner, strict=True)),
        quality=changed_q,
        spanning=sample(span),
        clean=sample(clean),
        anchored=sample(anchored),
        full=sample(full),
        anchored_full=sample(anchored_full),
        phase_hooks=sample([x for x in span if x[5] or x[6]]),
        evidence=[counts[j] for j in diff],
    )


def observe(chosen, reads):
    words = list(targets(chosen))
    by = hits(words, reads)
    return {s: v for s, r in words if (v := propose(s, r, by[s])) is not None}
