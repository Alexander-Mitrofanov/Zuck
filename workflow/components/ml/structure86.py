"""Numerical family evidence from unordered preliminary spacer types.

All measurements are strand invariant. Distinct repeat sequences can describe
the same locus, and a single canonical repeat may own several loci. The
component and stem statistics are descriptive, with no sequence replacement,
thermodynamic calculation or assumption of genomic spacer order.
"""

from collections import Counter, defaultdict
from math import fsum, sqrt
from statistics import median

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_BITS = {base: i for i, base in enumerate("ACGT")}


def _rc(word):
    return word.translate(_COMPLEMENT)[::-1]


def _canonical(word):
    if not isinstance(word, str) or not word or word.strip("ACGTN"):
        raise ValueError("Expected a nonempty uppercase ACGTN word")
    return min(word, _rc(word))


def _words(word, k):
    return {
        min(part, _rc(part))
        for i in range(len(word) - k + 1)
        if "N" not in (part := word[i : i + k])
    }


def _components(pool):
    """Same-length one-substitution components on either strand.

    Both orientations are packed into integers. Masking one position at
    a time avoids a quadratic comparison of the family. Ambiguous types
    remain isolated. Transitive connections only affect summary features.
    """
    parent = list(range(len(pool)))
    size = [1] * len(pool)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def merge(a, b):
        a, b = find(a), find(b)
        if a == b:
            return
        if size[b] > size[a]:
            a, b = b, a
        parent[b] = a
        size[a] += size[b]

    by_length = defaultdict(list)
    for i, word in enumerate(pool):
        if "N" in word:
            continue
        forward = reverse = 0
        for j, base in enumerate(word):
            bits = _BITS[base]
            forward = (forward << 2) | bits
            reverse |= (3 - bits) << (2 * j)
        by_length[len(word)].append((i, forward, reverse))
    for length, records in by_length.items():
        if len(records) < 2:
            continue
        for pos in range(length):
            mask = ~(3 << (2 * pos))
            seen = {}
            for i, forward, reverse in records:
                for strand in (forward, reverse):
                    other = seen.setdefault(strand & mask, i)
                    if other != i:
                        merge(i, other)
    return [find(i) for i in range(len(pool))]


def _sharing(groups):
    """Fraction sharing any word and mean recurrence in other components."""
    counts = Counter()
    for words in groups:
        counts.update(words)
    n = len(groups)
    any_shared = sum(any(counts[w] > 1 for w in words) for words in groups)
    cross = sum(c * (c - 1) for c in counts.values())
    return any_shared / max(1, n), cross / max(1, (n - 1) * sum(counts.values()))


def _stems(word):
    """Longest inverted arms around a loop of at least three bases.

    Scan pairs of positions at a fixed sum, from outside toward the loop.
    The relaxed statistic counts matched pairs, allowing one internal
    mismatch. An ambiguous base breaks both runs. Terminal arms must begin
    within two bases of both ends.
    """
    comp = word.translate(_COMPLEMENT)
    n = len(word)
    exact = relaxed = terminal = 0
    for axis in range(4, 2 * n - 5):
        run = interrupted = 0
        for i in range(max(0, axis - n + 1), (axis - 4) // 2 + 1):
            j = axis - i
            if word[i] == "N" or word[j] == "N":
                run = interrupted = 0
            elif word[i] == comp[j]:
                run += 1
                if interrupted:
                    interrupted += 1
                exact = max(exact, run)
                relaxed = max(relaxed, run, interrupted)
                if i - run + 1 <= 2 and n - j - run <= 2:
                    terminal = max(terminal, run)
            else:
                interrupted, run = run, 0
    return 2 * exact / n, 2 * relaxed / n, 2 * terminal / n


def _period(repeat, pool):
    """Best common cyclic displacement of repeat plus candidate.

    Orientation relative to the repeat is unknown, so take the stronger
    orientation for each candidate and shift. The second feature subtracts
    the matching probability for two distinct positions in the same oriented
    unit. Maximization makes this a descriptive contrast, not a significance
    test. Omit units containing ambiguous bases.
    """
    valid = [s for s in pool if "N" not in s]
    if not valid or "N" in repeat:
        return 0.0, 0.0
    bound = (len(repeat) + min(map(len, valid))) // 2
    total = [0.0] * bound
    excess = [0.0] * bound
    for s in valid:
        width = len(repeat) + len(s)
        best = [0.0] * bound
        adjusted = [-1.0] * bound
        for strand in (s, _rc(s)):
            bits = [0] * 4
            for i, base in enumerate(repeat + strand):
                bits[_BITS[base]] |= 1 << i
            baseline = sum(x.bit_count() * (x.bit_count() - 1) for x in bits)
            baseline /= width * (width - 1)
            masks = [(x, x | (x << width)) for x in bits if x]
            for j in range(bound):
                matches = sum((x & (y >> (j + 1))).bit_count() for x, y in masks)
                score = matches / width
                best[j] = max(best[j], score)
                adjusted[j] = max(adjusted[j], score - baseline)
        for j in range(bound):
            total[j] += best[j]
            excess[j] += adjusted[j]
    return max(total) / len(valid), max(excess) / len(valid)


def structure(repeat, candidates):
    """Return one fixed-width vector for a family, including empty families."""
    repeat = _canonical(repeat)
    pool = sorted({_canonical(s) for s in candidates})
    n = len(pool)
    denom = max(1, n)
    labels = _components(pool)
    sizes = Counter(labels)
    interior = defaultdict(set)
    ends = defaultdict(set)
    rep5, rep7 = _words(repeat, 5), _words(repeat, 7)
    cross5, cross7, complexity = [], 0, []
    for label, word in zip(labels, pool, strict=True):
        # Exclude three bases per end from the internal sharing statistic
        # so a shared repeat boundary cannot supply the entire feature.
        interior[label].update(_words(word[3:-3], 7))
        ends[label].update(_words(word[:4], 4) | _words(word[-4:], 4))
        five = _words(word, 5)
        cross5.append(len(five & rep5) / max(1, len(five)))
        cross7 += bool(rep7 & _words(word, 7))
        complexity.append(len(_words(word, 3)) / max(1, len(word) - 2))
    fraction, recurrence = _sharing(interior.values())
    _, same_ends = _sharing(ends.values())
    lengths = list(map(len, pool))
    center = median(lengths) if n else 0
    mean = sum(lengths) / denom
    sd = sqrt(fsum((length - mean) ** 2 for length in lengths) / denom)
    exact, relaxed, terminal = _stems(repeat)
    period, excess = _period(repeat, pool)
    return dict(
        st_types=n,
        st_components=len(sizes),
        st_diverse_fraction=len(sizes) / denom,
        st_largest_fraction=max(sizes.values(), default=0) / denom,
        st_ambiguous_fraction=sum("N" in s for s in pool) / denom,
        st_length_center=center,
        st_length_cv=sd / max(1, mean),
        st_length_coherence=sum(abs(v - center) <= 2 for v in lengths) / denom,
        st_frame_fraction=sum((v + len(repeat)) % 3 == 0 for v in lengths) / denom,
        st_shared_interior7=fraction,
        st_recurrent_interior7=recurrence,
        st_recurrent_ends4=same_ends,
        st_repeat_overlap5=fsum(cross5) / denom,
        st_repeat_overlap7=cross7 / denom,
        st_spacer_triplets=fsum(complexity) / denom,
        st_stem=exact,
        st_stem_relaxed=relaxed,
        st_stem_terminal=terminal,
        st_unit_period=period,
        st_unit_excess=excess,
    )
