"""Repeat-directed, strand-aware local assembly from candidate-library reads.

Index native repeat seeds, infer conservative repeat boundaries across distinct
contexts, then try direct junctions and proper suffix-prefix joins. Coordinates
are relative to the oriented mate, with half-open intervals throughout.
"""

from collections import Counter, defaultdict
from statistics import median
from dataclasses import dataclass

K = 13
LOW, HIGH = 23, 50
_RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(_RC)[::-1]


def canon(s):
    return min(s, rc(s))


def mismatches(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


@dataclass(frozen=True)
class Hit:
    pair: str
    seq: str
    qual: str
    start: int


@dataclass(frozen=True)
class Arm:
    pair: str
    seq: str
    qual: str
    anchor: int
    edits: int
    offset: int


def matches(seq, r, start):
    """Describe the observed part of one ungapped repeat copy."""
    i = max(0, -start)
    j = min(len(r), len(seq) - start)
    if j <= i:
        return 0, 0
    return j - i, mismatches(seq[start + i : start + j], r[i:j])


def recruit(evidence):
    seeds = defaultdict(list)
    families = defaultdict(set)
    for z in evidence["raw"]:
        r = canon(z["family_repeat"])
        s = canon(z["spacer"])
        if 19 <= len(r) <= 60 and not r.strip("ACGT"):
            families[r].add(s)
    if len(families) > 4096:
        raise ValueError("Too many families")
    for r in sorted(families):
        for i in range(len(r) - K + 1):
            seeds[r[i : i + K]].append((r, i))
    hits = defaultdict(list)
    budget = 6000000
    for pair, a, qa, b, qb in evidence["reads"]:
        for seq, qual in ((a.upper(), qa), (b.upper(), qb)):
            if len(seq) != len(qual):
                raise ValueError("Invalid quality length")
            for x, q in ((seq, qual), (rc(seq), qual[::-1])):
                offsets = set()
                for j in range(len(x) - K + 1):
                    found = seeds.get(x[j : j + K], ())
                    budget -= len(found)
                    if budget < 0:
                        raise ValueError("Seed comparison limit")
                    offsets.update((r, j - i) for r, i in found)
                for r, start in sorted(offsets):
                    n, d = matches(x, r, start)
                    if d <= min(3, n // 9):
                        hits[r].append(Hit(pair, x, q, start))
    return families, hits


def edge(r, hits, left):
    """Measure terminal conservation after collapsing identical outer contexts.

    An outward shift adds bases to the repeat. A negative shift shortens it.
    Require conservative columns on the inside and a heterogeneous outside.
    A single context cannot establish an extension or a trimming event.
    """
    votes = defaultdict(Counter)
    length = len(r)
    for h in hits:
        i = h.start if left else h.start + length
        if left:
            if i < 14 or i + 5 > len(h.seq):
                continue
            outside = h.seq[i - 14 : i - 3][::-1]
            window = h.seq[i - 4 : i + 5][::-1]
        else:
            if i < 5 or i + 14 > len(h.seq):
                continue
            outside = h.seq[i + 3 : i + 14]
            window = h.seq[i - 5 : i + 4]
        if (outside + window).strip("ACGT"):
            continue
        votes[outside][window] += 1
    rows = []
    for c in votes.values():
        top = c.most_common(2)
        if len(top) == 1 or top[0][1] > top[1][1]:
            rows.append(top[0][0])
    n = len(rows)
    if n < 6:
        return 0, "", n, 0
    hist = [Counter(s[j] for s in rows) for j in range(9)]
    common = [max(h.items(), key=lambda x: (x[1], x[0])) for h in hist]

    # The test below bounds the worst-case frequency after removing one vote.
    def conserved(i):
        return (common[i][1] - 1) >= 0.90 * (n - 1)

    def variable(i):
        return common[i][1] <= 0.75 * (n - 1) and len(hist[i]) >= 2

    expected = r[:5][::-1] if left else r[-5:]
    choices = []
    for cut in range(3, 8):
        if not variable(cut):
            continue
        if not all(
            conserved(i) and (i >= 5 or common[i][0] == expected[i]) for i in range(cut)
        ):
            continue
        if cut < 5 and not all(variable(i) for i in range(cut, 5)):
            continue
        choices.append(cut)
    if len(choices) != 1:
        return 0, "", n, 0
    cut = choices[0]
    ext = "".join(common[i][0] for i in range(5, cut))
    return cut - 5, ext[::-1] if left else ext, n, 1


def refine(r, hits):
    delta, le, n, left = edge(r, hits, True)
    h, he, m, right = edge(r, hits, False)
    rr = le + r[max(0, -delta) : len(r) + min(0, h)] + he
    if len(rr) < 19 or len(rr) > 60:
        rr, delta, h = r, 0, 0
        left = right = 0
    return dict(
        repeat=r,
        proposed=rr,
        left=delta,
        right=h,
        left_contexts=n,
        right_contexts=m,
        left_stable=left,
        right_stable=right,
    )


def flanks(hits, r, shift):
    before = set()
    after = set()
    for h in hits:
        i = h.start - shift
        j = i + len(r)
        n, d = matches(h.seq, r, i)
        if n < K or d > min(2, n // 10):
            continue
        if i >= K + 1:
            before.add(Arm(h.pair, h.seq[:i], h.qual[:i], n, d, i))
        if j + K < len(h.seq):
            after.add(Arm(h.pair, h.seq[j:], h.qual[j:], n, d, j))

    def order(f):
        return (f.pair, f.offset, f.seq, f.qual, f.anchor, f.edits)

    return sorted(after, key=order), sorted(before, key=order)


def direct(left, right, r, short):
    for arms, forward in ((left, True), (right, False)):
        for f in arms:
            seq = f.seq if forward else f.seq[::-1]
            other = r if forward else r[::-1]
            for n in range(LOW, min(len(seq) - short, HIGH) + 1):
                anchor = min(len(other), len(seq) - n)
                diff = mismatches(seq[n : n + anchor], other[:anchor])
                if diff > min(2, anchor // 12):
                    continue
                s = seq[:n] if forward else seq[:n][::-1]
                if not s.strip("ACGT"):
                    yield s, f.pair, min(anchor, f.anchor), diff + f.edits


def join(left, right, k):
    """Return unique proper joins. Track all offsets before rejecting forks."""
    index = defaultdict(list)
    links = defaultdict(set)
    candidates = defaultdict(list)
    for b in right:
        if k < len(b.seq) < HIGH:
            index[b.seq[:k]].append(b)
    budget = 300000
    for a in left:
        if len(a.seq) >= HIGH:
            continue
        for start in range(1, len(a.seq) - k + 1):
            overlap = len(a.seq) - start
            for b in index.get(a.seq[start : start + k], ()):
                budget -= 1
                if budget < 0:
                    raise ValueError("Join comparison limit")
                if (
                    a.pair == b.pair
                    or len(b.seq) <= overlap
                    or not LOW <= start + len(b.seq) <= HIGH
                ):
                    continue
                if a.seq[start:] != b.seq[:overlap]:
                    continue
                s = a.seq[:start] + b.seq
                if s.strip("ACGT"):
                    continue
                links[0, a.seq].add(s)
                links[1, b.seq].add(s)
                candidates[s].append((a, b, overlap))
    for s, spans in sorted(candidates.items()):
        for a, b, n in spans:
            if len(links[0, a.seq]) == len(links[1, b.seq]) == 1:
                yield s, a, b, n


def neighborhood(word, known):
    for s in known:
        n, m = len(s), len(word)
        if 10 * min(n, m) < 9 * max(n, m):
            continue
        for v in (word, rc(word)):
            a, b = (s, v) if n < m else (v, s)
            for i in range(len(b) - len(a) + 1):
                if mismatches(a, b[i : i + len(a)]) <= len(a) // 10:
                    return True
    return False


def measure(s, left, right):
    """Per-base fragment depth over exact, anchored observations."""
    n = len(s)
    evidence = [{} for _ in s]
    pairs = set()
    offsets = set()
    for arms, forward in ((left, True), (right, False)):
        for f in arms:
            width = min(len(f.seq), n)
            i = 0 if forward else n - width
            j = 0 if forward else len(f.seq) - width
            if width < K or f.seq[j : j + width] != s[i : i + width]:
                continue
            pairs.add(f.pair)
            offsets.add(f.offset if forward else f.offset - n)
            for p in range(width):
                h = evidence[i + p]
                h[f.pair] = max(h.get(f.pair, -1), ord(f.qual[j + p]) - 33)
    best = [max(z.values(), default=-1) for z in evidence]
    return dict(
        fragments=len(pairs),
        offsets=len(offsets),
        min_depth=min(map(len, evidence)),
        qmin=min(best),
        qmean=sum(best) / n,
    )


def mismatch_load(hits, repeat):
    """Agreement of long repeat observations, without using simulation metadata."""
    bases = edits = 0
    for hit in hits:
        n, d = matches(hit.seq, repeat, hit.start)
        if n >= 19:
            bases += n
            edits += d
    return bases, edits


def candidates(evidence, *, adjust=True, short=5, overlap=13):
    """Return rows for new discoveries only, plus one boundary record per family."""
    fam, hits = recruit(evidence)
    base = set(evidence["linked"]["spacer"])
    native = {canon(z["spacer"]) for z in evidence["raw"]}
    scores = {
        k: {
            z["sequence"]: float(z["disagreement_risk"])
            for z in evidence["scores"][k]
            if z["disagreement_risk"] != ""
        }
        for k in ("repeat", "spacer")
    }
    rows = []
    boundaries = []
    budget = 30000000
    by_size = defaultdict(set)
    for word in base:
        by_size[len(word)].add(word)
    for r, words in sorted(fam.items()):
        obs = hits[r]
        if len(obs) > 12000:
            raise ValueError("Family observation limit")
        cut = refine(r, obs)
        aligned, differences = mismatch_load(obs, r)
        cut.update(aligned=aligned, differences=differences)
        boundaries.append(cut)
        rr = cut["proposed"] if adjust else r
        shift = cut["left"] if adjust else 0
        left, right = flanks(obs, rr, shift)
        direct_hits = defaultdict(dict)
        for s, p, n, d in direct(left, right, rr, short):
            if canon(s) in native or canon(s) in base:
                continue
            slots = direct_hits[s]
            slots[p] = max(slots.get(p, (-10, 0)), (-d, n))
        joined = defaultdict(list)
        for s, a, b, n in join(left, right, overlap):
            if canon(s) in native or canon(s) in base:
                continue
            joined[s].append((a, b, n))
        members = words & base
        median_size = median(map(len, members or words))
        risks = [scores["spacer"][x] for x in members if x in scores["spacer"]]
        for s in sorted(direct_hits.keys() | joined.keys()):
            d = direct_hits[s]
            j = joined[s]
            best = (
                max(d.values(), default=(0, 0))
                if d
                else max(
                    (-(a.edits + b.edits), min(a.anchor, b.anchor)) for a, b, n in j
                )
            )
            word = canon(s)
            similar = {
                x
                for length, words2 in by_size.items()
                if 10 * min(length, len(s)) >= 9 * max(length, len(s))
                for x in words2
            }
            budget -= len(left) + len(right) + len(similar)
            if budget < 0:
                raise ValueError("Candidate comparison limit")
            rows.append(
                dict(
                    sequence=word,
                    repeat=r,
                    proposed=rr,
                    changed=int(rr != r),
                    aligned=aligned,
                    differences=differences,
                    stable=cut["left_stable"] + cut["right_stable"],
                    size=len(members),
                    median=median_size,
                    delta=abs(len(s) - median_size),
                    common=sum(len(x) == len(s) for x in members),
                    repeat_risk=scores["repeat"].get(r, 1.0),
                    family_risk=median(risks) if risks else 1.0,
                    conflicts=int(neighborhood(word, similar)),
                    direct=len(d),
                    overlap=max((n for a, b, n in j), default=0),
                    anchor=best[1],
                    edits=-best[0],
                    diversity=len({s[i : i + 3] for i in range(len(s) - 2)})
                    / (len(s) - 2),
                    **measure(s, left, right),
                )
            )
    return rows, boundaries
