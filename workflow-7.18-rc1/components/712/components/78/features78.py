"""Single-library numeric features from native discovery rows and a read scan.

No reference labels, learned scores, caller decisions, identifiers or raw
sequences are feature values. Repeats and spacers are distinct prediction
tasks even when a sequence appears in both roles.
"""

from collections import Counter, defaultdict
from itertools import groupby
import math
from statistics import median

_RC = str.maketrans("ACGTN", "TGCAN")
_MAX_COMPARISONS = 2_000_000


def _rc(sequence):
    return sequence.translate(_RC)[::-1]


def canon(sequence):
    sequence = sequence.upper()
    if not sequence or sequence.strip("ACGTN"):
        raise ValueError("Expected a nonempty ACGTN word")
    return min(sequence, _rc(sequence))


def _identity(row):
    repeat = canon(row["family_repeat"])
    spacer = canon(row["spacer"])
    if spacer != row["canonical_spacer"].upper():
        raise ValueError("Noncanonical or inconsistent spacer")
    return repeat, spacer


def words(raw):
    """Canonical scan targets across both roles."""
    return {word for row in raw for word in _identity(row)}


def _observations(word, support):
    obs = support.get(word)
    if obs is None:
        return dict(fragments=0, offsets=0, qmean=-1, qmin=-1, missing_scan=1)
    fragments, offsets, qmean, qmin = (
        float(obs[k]) for k in ("fragments", "offsets", "qmean", "qmin")
    )
    if (
        not fragments.is_integer()
        or not offsets.is_integer()
        or min(fragments, offsets) < 0
        or not all(math.isfinite(x) and (x == -1 or x >= 0) for x in (qmean, qmin))
    ):
        raise ValueError("Invalid read support")
    return dict(
        fragments=fragments, offsets=offsets, qmean=qmean, qmin=qmin, missing_scan=0
    )


def _basic(word, obs):
    n = len(word)
    freq = Counter(word)
    periods = [
        sum(a == b for a, b in zip(word, word[d:])) / (n - d)
        for d in range(1, min(n // 2, 8) + 1)
    ]
    return dict(
        **obs,
        quality_missing=int(obs["qmean"] < 0 or obs["qmin"] < 0),
        offset_fraction=obs["offsets"] / max(1, obs["fragments"]),
        length=n,
        gc=(freq["G"] + freq["C"]) / n,
        ambiguous=freq["N"] / n,
        entropy=-math.fsum((v / n) * math.log2(v / n) for v in freq.values()),
        triplets=len({word[i : i + 3] for i in range(n - 2)}) / max(n - 2, 1),
        longest_run=max(len(list(g)) for _, g in groupby(word)) / n,
        periodicity=max(periods, default=0.0),
        self_rc=sum(a == b for a, b in zip(word, _rc(word))) / n,
    )


def _seeds(word):
    # Four disjoint blocks cover all pairs with at most three substitutions.
    n = len(word)
    for i in range(4):
        yield n, i, word[i * n // 4 : (i + 1) * n // 4]


def _pairs(queries, targets, budget):
    """Yield distinct query and target pairs, checking either target strand."""
    buckets = defaultdict(list)
    for name, word in targets:
        if "N" in word or len(word) < 4:
            continue
        for strand in {word, _rc(word)}:
            for seed in _seeds(strand):
                buckets[seed].append((name, strand))
    for query in queries:
        if "N" in query or len(query) < 4:
            continue
        hits = {}
        limit = min(3, max(1, len(query) // 10))
        options = set()
        for seed in _seeds(query):
            options.update(buckets.get(seed, ()))
        budget[0] -= len(options)
        if budget[0] < 0:
            raise ValueError("Feature comparison budget exceeded")
        for name, strand in options:
            if name == query:
                continue
            distance = sum(a != b for a, b in zip(query, strand, strict=True))
            if distance <= limit:
                hits[name] = min(distance, hits.get(name, limit))
        for name in sorted(hits):
            yield query, name, hits[name]


def _neighbors(groups, budget):
    peers = defaultdict(dict)
    for group in groups:
        if len(group) < 2:
            continue
        for a, b, d in _pairs(group, ((s, s) for s in group), budget):
            peers[a][b] = d
    return peers


def _boundaries(groups, budget):
    """Track shorter and longer spacer alternatives at nested repeat edges."""
    repeats, spacers = defaultdict(set), defaultdict(dict)
    for longer, queries in groups.items():
        if len(longer) < 5 or "N" in longer:
            continue
        for end in (0, -1):
            shorter = canon(longer[1:] if end == 0 else longer[:-1])
            if shorter not in groups:
                continue
            repeats[longer].add(shorter)
            repeats[shorter].add(longer)
            # A missing initial repeat base extends the preceding spacer on
            # the right. A missing final base extends the next on the left.
            clipped = (
                (s, strand[:-1] if end == 0 else strand[1:])
                for s in groups[shorter]
                for strand in {s, _rc(s)}
                if strand[-1 if end == 0 else 0] == longer[end]
            )
            for s, alt, distance in _pairs(queries, clipped, budget):
                d = min(spacers[s].get(alt, distance), distance)
                spacers[s][alt] = spacers[alt][s] = d
    return repeats, spacers


def _relative(query, peers, obs):
    if not peers:
        return dict(
            peers=0,
            peer_distance=-1,
            peer_ratio=1,
            peer_offsets_ratio=1,
            peer_quality_gap=0,
            peer_quality_missing=1,
            peer_stronger=0,
        )
    own = obs[query]
    best = max(
        peers, key=lambda s: (obs[s]["fragments"], obs[s]["offsets"], obs[s]["qmin"], s)
    )
    other = obs[best]
    measured = min(own["qmin"], other["qmin"]) >= 0
    return dict(
        peers=len(peers),
        peer_distance=peers[best],
        peer_ratio=(1 + own["fragments"]) / (1 + other["fragments"]),
        peer_offsets_ratio=(1 + own["offsets"]) / (1 + other["offsets"]),
        peer_quality_gap=own["qmin"] - other["qmin"] if measured else 0,
        peer_quality_missing=int(not measured),
        peer_stronger=sum(obs[s]["fragments"] > own["fragments"] for s in peers),
    )


def _numeric(row):
    data = {k: float(v) for k, v in row.items()}
    if not all(map(math.isfinite, data.values())):
        raise ValueError("Nonfinite feature")
    return data


def extract(raw, support):
    """One feature row per canonical type. Missing scans have a separate flag."""
    groups, owners = defaultdict(set), defaultdict(set)
    native = defaultdict(list)
    for row in raw:
        r, s = _identity(row)
        groups[r].add(s)
        owners[s].add(r)
        a, b = row.get("templates", ""), row.get("full_pairs", "")
        if a == b == "":
            templates = full = -1
        else:
            templates, full = int(a), int(b)
            if not 0 <= full <= templates:
                raise ValueError("Invalid native support")
        native[s].append((templates, full, row["origin"]))
    obs = {w: _observations(w, support) for w in groups.keys() | owners.keys()}
    budget = [_MAX_COMPARISONS]
    nearby = _neighbors(groups.values(), budget)
    similar_repeats = _neighbors([groups.keys()], budget)
    repeat_edges, aliases = _boundaries(groups, budget)
    members = {}
    for s, records in native.items():
        # Several discovery records may describe the same physical fragment.
        n, full, _ = max(records)
        origins = {z[2] for z in records}
        members[s] = dict(
            records=len(records),
            origins=len(origins),
            graph=int("graph" in origins),
            sparse=int("sparse_junction" in origins),
            templates=n,
            full_pairs=full,
            missing_native=int(n < 0),
            full_fraction=full / max(n, 1) if n >= 0 else -1,
            owners=len(owners[s]),
        )
    repeats, spacers = {}, {}
    context = {}
    for r in sorted(groups):
        items = sorted(groups[r])
        sizes = list(map(len, items))
        mean = sum(sizes) / len(items)
        counts = [obs[s]["fragments"] for s in items]
        center = median(counts)
        context[r] = dict(
            family_size=len(items),
            length_center=median(sizes),
            length_cv=math.sqrt(math.fsum((x - mean) ** 2 for x in sizes) / len(items))
            / mean,
            family_support=center,
            singleton_fraction=sum(x <= 1 for x in counts) / len(items),
            graph_fraction=sum(members[s]["graph"] for s in items) / len(items),
            missing_fraction=sum(members[s]["missing_native"] for s in items)
            / len(items),
            peer_fraction=sum(bool(nearby.get(s)) for s in items) / len(items),
            alias_fraction=sum(bool(aliases.get(s)) for s in items) / len(items),
        )
        repeats[r] = _numeric(
            dict(
                **_basic(r, obs[r]),
                **context[r],
                **_relative(r, similar_repeats[r], obs),
                boundary_repeats=len(repeat_edges[r]),
                shorter_repeat=int(any(len(x) < len(r) for x in repeat_edges[r])),
                repeat_per_member=(1 + obs[r]["fragments"]) / (1 + sum(counts)),
                family_ratio=(1 + obs[r]["fragments"]) / (1 + center),
            )
        )
    for s in sorted(owners):
        # Use the largest family as a reproducible context for shared types.
        r = max(owners[s], key=lambda x: (len(groups[x]), obs[x]["fragments"], x))
        family = context[r]
        best_alias = max((obs[x]["fragments"] for x in aliases[s]), default=-1)
        spacers[s] = _numeric(
            dict(
                **_basic(s, obs[s]),
                **members[s],
                **family,
                **_relative(s, nearby[s], obs),
                repeat_length=len(r),
                length_delta=len(s) - family["length_center"],
                repeat_support=obs[r]["fragments"],
                family_ratio=(1 + obs[s]["fragments"]) / (1 + family["family_support"]),
                aliases=len(aliases[s]),
                longer_alternatives=sum(len(x) > len(s) for x in aliases[s]),
                alias_distance=min(aliases[s].values(), default=-1),
                alias_ratio=(1 + obs[s]["fragments"]) / (1 + best_alias)
                if best_alias >= 0
                else 1,
            )
        )
    return dict(repeat=repeats, spacer=spacers)
