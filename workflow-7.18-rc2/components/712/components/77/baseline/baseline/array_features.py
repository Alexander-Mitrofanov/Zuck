"""Library-local structural evidence for exact repeat families.

The inputs are the native discovery TSV and the retained canonical spacer set.
An exact repeat group can combine loci. Its distinct spacers are not ordered
copies of an assembled array. No identifier or nucleotide word enters the
numeric output. All fractions count distinct retained types unless noted.
"""

from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import hashlib
import math


_RC = str.maketrans("ACGTN", "TGCAN")
_BINS = (15, 25, 36, 52, 72)
_MAX_BASES = 2_000_000
_MAX_UNIT = 256
_PERIOD_SAMPLE = 32


def _rc(seq):
    return seq.translate(_RC)[::-1]


def _words(seq, width):
    for i in range(len(seq) - width + 1):
        word = seq[i : i + width]
        if "N" not in word:
            yield word


def _complexity(seq):
    return len(set(_words(seq, 3))) / max(1, len(seq) - 2)


def _spectrum(seq):
    """L2-normalized counts of oriented three- and five-base words."""
    counts = Counter(_words(seq, 3))
    counts.update(_words(seq, 5))
    norm = math.sqrt(sum(x * x for x in counts.values()))
    return {word: x / norm for word, x in counts.items()}


def _dot(left, right):
    return math.fsum(x * right.get(word, 0.0) for word, x in left.items())


def _similarity(repeat, spacers):
    """Each spacer contributes once. Accumulate pairwise cosines in linear time."""
    parent = _spectrum(repeat)
    total = defaultdict(float)
    pairs, cross = [], []
    for seq in spacers:
        vector = _spectrum(seq)
        pairs.append(_dot(vector, total))
        cross.append(_dot(vector, parent))
        for word, x in vector.items():
            total[word] += x
    n = len(spacers)
    # A singleton has no measured between-spacer diversity.
    similarity = math.fsum(pairs) / math.comb(n, 2) if n > 1 else 1.0
    return min(1.0, similarity), min(1.0, math.fsum(cross) / n)


def _stem(seq):
    """Fraction paired in the longest perfect inverted stem with a 3+ base loop.

    The value is a sequence statistic. It has no thermodynamic interpretation.
    """
    complement = seq.translate(_RC)
    prev = [0] * len(seq)
    best = 0
    for right in range(4, len(seq)):
        row = [0] * len(seq)
        if seq[right] != "N":
            for left in range(right - 3):
                if seq[left] == complement[right]:
                    row[left] = prev[left + 1] + 1
                    best = max(best, row[left])
        prev = row
    return 2 * best / len(seq)


def _period(repeat, spacers):
    """Mean identity at the best shared cyclic shift, and excess over chance.

    Use up to 32 spacers selected by a stable digest without replacement.
    Four bitsets compare all positions in a unit at once. The null randomly
    permutes each unit without replacement. Ambiguous bases never match.
    """
    if len(spacers) > _PERIOD_SAMPLE:
        spacers = sorted(
            spacers, key=lambda s: hashlib.sha256(s.encode("ascii")).digest()
        )[:_PERIOD_SAMPLE]
    units = [repeat + s for s in spacers]
    scores = [0.0] * (min(map(len, units)) // 2)
    chance = 0.0
    for unit in units:
        n = len(unit)
        for base in "ACGT":
            bits = sum(1 << i for i, b in enumerate(unit) if b == base)
            if not bits:
                continue
            m = bits.bit_count()
            chance += m * (m - 1) / (n * (n - 1))
            doubled = bits | (bits << n)
            for i in range(len(scores)):
                scores[i] += (bits & (doubled >> (i + 1))).bit_count() / n
    score = min(1.0, max(scores) / len(units))
    return score, score - chance / len(units)


def _shared(spacers):
    """Within-family sharing of 12-mers and same-end oriented four-mers."""
    n = len(spacers)
    if n < 2:
        return 0.0, 0.0
    local = Counter()
    ends = Counter()
    for s in spacers:
        local.update(set(_words(s, 12)))
        for side, word in enumerate((s[:4], s[-4:])):
            if len(word) == 4 and "N" not in word:
                ends[side, word] += 1
    shared = sum(any(local[w] > 1 for w in _words(s, 12)) for s in spacers)
    # Mean of the two end-specific probabilities for a random distinct pair.
    end_pairs = sum(math.comb(count, 2) for count in ends.values())
    return shared / n, end_pairs / (n * (n - 1))


@dataclass
class _Member:
    orientations: set = field(default_factory=set)
    origins: set = field(default_factory=set)
    support: tuple | None = None

    def observe(self, row, oriented):
        self.orientations.add(oriented)
        self.origins.add(row["origin"])
        templates, full = row["templates"], row["full_pairs"]
        if templates == full == "":
            return
        if templates in (None, "") or full in (None, ""):
            raise ValueError("Incomplete native support")
        t, f = int(templates), int(full)
        if not 0 <= f <= t:
            raise ValueError("Inconsistent native support")
        # Multiple rows can represent the same fragments. Never sum them.
        self.support = max(self.support or (0, 0), (t, f))


def _graph_context(groups):
    """Summarize graph-linked repeat variants without using group names as data.

    A graph group may contain several repeat variants. Compare each to the
    variant with most retained types, on the better of the two strands.
    This is a local proxy for variation, not per-copy repeat alignment.
    """
    context = defaultdict(list)
    for variants in groups.values():
        mode = min(variants, key=lambda r: (-len(variants[r]), r))
        vector = _spectrum(mode)
        size = len(set().union(*variants.values()))
        for repeat in variants:
            sim = 1.0
            if repeat != mode:
                sim = max(_dot(_spectrum(s), vector) for s in (repeat, _rc(repeat)))
            context[repeat].append((size, len(variants), min(1.0, sim)))
    return context


def _describe(repeat, members, raw_size, owners, graph):
    items = sorted(members.items())
    rows = [row for _, row in items]
    # For a palindromic repeat we cannot orient relative to the repeat.
    pal = repeat == _rc(repeat)
    spacers = [s if pal else min(row.orientations) for s, row in items]
    n = len(spacers)
    lengths = list(map(len, spacers))
    mean = sum(lengths) / n
    bins = Counter(bisect_left(_BINS, x) for x in lengths)
    entropy = -math.fsum((k / n) * math.log(k / n) for k in bins.values())
    similarity, cross = _similarity(repeat, spacers)
    shared, ends = _shared(spacers)
    period, excess = _period(repeat, spacers)
    support = [row.support for row in rows if row.support is not None]
    observed = max(1, len(support))
    return dict(
        size=n,
        log_size=math.log1p(n),
        raw_size=raw_size,
        retained_fraction=n / raw_size,
        repeat_length=len(repeat),
        repeat_at=(repeat.count("A") + repeat.count("T"))
        / max(1, len(repeat) - repeat.count("N")),
        repeat_complexity=_complexity(repeat),
        repeat_stem=_stem(repeat),
        mean_length=mean,
        length_cv=math.sqrt(math.fsum((x - mean) ** 2 for x in lengths) / n) / mean,
        # Six-bin normalized entropy as in CRISPRidentify's compact features.
        length_evenness=entropy / math.log(len(_BINS) + 1),
        spacer_complexity=math.fsum(map(_complexity, spacers)) / n,
        spacer_similarity=similarity,
        repeat_spacer_similarity=cross,
        shared_fraction=shared,
        shared_ends=ends,
        unit_period=period,
        period_excess=excess,
        sampled_fraction=min(n, _PERIOD_SAMPLE) / n,
        graph_fraction=sum("graph" in row.origins for row in rows) / n,
        graph_log_size=math.log1p(max((x[0] for x in graph), default=0)),
        graph_variants=max((x[1] for x in graph), default=0),
        graph_similarity=min((x[2] for x in graph), default=0.0),
        sparse_fraction=sum("sparse_junction" in row.origins for row in rows) / n,
        missing_fraction=(n - len(support)) / n,
        # The next three means condition on observed support.
        singleton_fraction=sum(t == 1 for t, _ in support) / observed,
        complete_fraction=sum(f > 0 for _, f in support) / observed,
        mean_log_templates=math.fsum(math.log1p(t) for t, _ in support) / observed,
        multi_family_fraction=sum(len(owners[s]) > 1 for s in members) / n,
        ambiguous_fraction=sum(
            pal or "N" in repeat or "N" in s or len(row.orientations) > 1 or s == _rc(s)
            for s, row in items
        )
        / n,
    )


def features(entries, native):
    """Return numeric evidence keyed by strand-canonical retained repeat.

    One retained canonical spacer contributes once in each owning family.
    Withheld native rows affect only raw family size and retained fraction.
    A malformed or oversized catalog fails as a whole, never by row order.
    """
    native = set(native)
    members = defaultdict(lambda: defaultdict(_Member))
    raw = defaultdict(set)
    owners = defaultdict(set)
    groups = defaultdict(lambda: defaultdict(set))
    total = 0
    for row in entries:
        rep, seq, key = row["family_repeat"], row["spacer"], row["canonical_spacer"]
        if not rep or not seq or len(rep) + len(seq) > _MAX_UNIT:
            raise ValueError("Missing or oversized discovery unit")
        total += len(rep) + len(seq)
        if total > _MAX_BASES:
            raise ValueError("Family feature catalog limit exceeded")
        if set(rep + seq) - set("ACGTN") or key != min(seq, _rc(seq)):
            raise ValueError("Invalid native repeat or canonical spacer")
        family = min(rep, _rc(rep))
        raw[family].add(key)
        if key not in native:
            continue
        owners[key].add(family)
        oriented = seq if rep == family else _rc(seq)
        members[family][key].observe(row, oriented)
        if row["origin"] == "graph" and row.get("source_group"):
            groups[row["source_group"]][family].add(key)
    if native != owners.keys():
        raise ValueError("Retained spacer absent from native entries")
    context = _graph_context(groups)
    return {
        r: _describe(r, members[r], len(raw[r]), owners, context[r])
        for r in sorted(members)
    }
