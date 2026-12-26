"""Count repeat-boundary evidence in exact seed occurrences on both strands.

This module receives only observed reads and the original first-pass candidates.
It never imports archive, scorer, training, or simulation code.
"""

from collections import Counter, defaultdict
from polish91 import _canon, _rc

K = 19
MAX_EXTRA = 54 - K
MAX_QUERY = 2048
MAX_HITS = 4000
LIMIT = 10


def anchors(lines):
    """Cover distinct maximal matches, preferring frequent central 19-mers."""
    matches = Counter()
    for line in lines:
        t = _canon(line.split("\t", 4)[3])
        matches[t] += 1
    support = Counter()
    reach = defaultdict(set)
    middle = Counter()
    for t, count in sorted(matches.items()):
        n = len(t) - K
        for i in range(n + 1):
            w = _canon(t[i : i + K])
            if t not in reach[w]:
                reach[w].add(t)
                support[w] += min(32, count)
            middle[w] += min(32, count) * abs(2 * i - n)
    ordered = sorted(reach, key=lambda k: (-support[k], -len(reach[k]), middle[k], k))
    done = set()
    selected = []
    for k in ordered:
        if reach[k] <= done:
            continue
        selected.append(k)
        done.update(reach[k])
        if len(selected) == MAX_QUERY:
            break
    return sorted(selected), dict(
        maximal=len(matches),
        seeds=len(ordered),
        queries=len(selected),
        uncovered=len(matches) - len(done),
    )


def contexts(keys, lines):
    """Orient every read to its seed. A pair may support multiple positions."""
    single = defaultdict(list)
    tandem = defaultdict(list)
    for line in lines:
        fid, mate, seq, *hits = line.split("\t")
        fid = int(fid)
        at = defaultdict(list)
        for hit in hits:
            idx, j = map(int, hit.split(","))
            at[idx].append(j)
        for idx, positions in at.items():
            w = keys[idx // 2]
            x = _rc(seq) if idx % 2 else seq
            offsets = sorted(len(seq) - K - j if idx % 2 else j for j in positions)
            for q, j in enumerate(offsets):
                if not x.startswith(w, j):
                    raise ValueError("Inconsistent seed placement")
                a = x[max(0, j - 48) : j][::-1].split("N", 1)[0]
                b = x[j + K : j + K + 48].split("N", 1)[0]
                single[w].append((fid, a, b))
                for other in offsets[q + 1 :]:
                    gap = other - j
                    if gap > 108:
                        break
                    if gap < 39:
                        continue
                    center = x[j + K : other]
                    if "N" in center:
                        continue
                    c = x[other + K : other + K + MAX_EXTRA].split("N", 1)[0]
                    tandem[w].append((fid, a, center, c))
    return single, tandem


def junctions(strings):
    """Walk frequent prefixes. Rank splits by occurrences off the dominant branch."""
    splits = []
    todo = [("", strings)]
    while todo:
        prefix, group = todo.pop()
        j = len(prefix)
        if len(group) < 3 or j > MAX_EXTRA:
            continue
        branches = defaultdict(list)
        for text in group:
            if len(text) > j:
                branches[text[j]].append(text)
        if len(branches) >= 2:
            counts = list(map(len, branches.values()))
            total = sum(counts)
            splits.append((total - max(counts), total, len(counts), prefix))
        if j < MAX_EXTRA:
            for c, values in branches.items():
                if len(values) >= 3:
                    todo.append((prefix + c, values))
    return [t[-1] for t in sorted(splits, reverse=True)[:LIMIT]]


def variety(strings):
    """Count substantially different flanks, with a bound on repeated work."""
    counts = Counter(x[:8] for x in strings if len(x) >= 8)
    kept = []
    for s in sorted(counts, key=lambda x: (-counts[x], x)):
        if all(sum(a != b for a, b in zip(s, t)) >= 3 for t in kept):
            kept.append(s)
            if len(kept) == 12:
                break
    return len(kept)


def endpoint(text, part, drop):
    n = len(part)
    entries = [s[n:] for s in text if len(s) > n]
    first = Counter(s[0] for s in entries)
    nobs = len(entries)
    dominant = max(first.values(), default=0)
    minority = nobs - dominant
    return dict(
        cover=nobs,
        choices=len(first),
        major=dominant,
        minor=minority,
        fraction=minority / max(1, nobs),
        diversity=variety(entries),
        multi=sum(y >= 2 for y in first.values()),
        conflict=drop,
        retention=len(text) / max(1, len(text) + drop),
    )


def both_ends(u, v):
    return {
        f"{tag}_{k}": fn(u[k], v[k])
        for k in u
        for tag, fn in [("min", min), ("max", max)]
    }


def span_stats(observed, a, b):
    # The central text must agree with the exact repeat inside the two anchors.
    # A missing outward flank is uninformative. A conflict counts against the
    # extension even if the inner sequence alone admits that segmentation.
    pre = a[::-1]
    fits = set()
    strict = set()
    words = set()
    middles = set()
    left = set()
    right = set()
    complete = set()
    for fid, up, mid, dn in observed:
        length = len(mid) - len(a) - len(b)
        if not (20 <= length <= 54 and mid.startswith(b) and mid.endswith(pre)):
            continue
        s = mid[len(b) : len(mid) - len(a)]
        middles.add(s)
        if not (up.startswith(a[: len(up)]) and dn.startswith(b[: len(dn)])):
            continue
        fits.add(fid)
        words.add(s)
        if len(up) >= len(a) and len(dn) >= len(b):
            strict.add(fid)
        left_diff = len(up) > len(a) and up[len(a)] != s[-1]
        right_diff = len(dn) > len(b) and dn[len(b)] != s[0]
        if left_diff:
            left.add(s)
        if right_diff:
            right.add(s)
        if left_diff and right_diff:
            complete.add(s)
    return dict(
        inner=len(middles),
        pairs=len(fits),
        spanning=len(strict),
        words=len(words),
        both=len(complete),
        ends=min(len(left), len(right)),
        end_max=max(len(left), len(right)),
        agreement=len(words) / max(1, len(middles)),
        span_fraction=len(fits) / max(1, len(observed)),
        width=len(a) + len(b) + K,
    )


def detail(observed, tandems, a, b, existing):
    # Partition hits covering the entire candidate. Reject changes to a
    # terminal character while retaining the rest as counter-evidence.
    hits = []
    left = right = 0
    na, nb = len(a), len(b)
    for i, u, v in observed:
        if len(u) < na or len(v) < nb:
            continue
        if u.startswith(a):
            if v.startswith(b):
                hits.append((i, u, v))
            elif nb and v.startswith(b[:-1]):
                right += 1
        elif na and v.startswith(b) and u.startswith(a[:-1]):
            left += 1
    if not existing and len(hits) < 3:
        return None
    spans = span_stats(tandems, a, b)
    if not existing and spans["pairs"] == 0:
        return None
    lh = endpoint([x[1] for x in hits], a, left)
    rh = endpoint([x[2] for x in hits], b, right)
    d = both_ends(lh, rh)
    if not existing and d["min_choices"] < 2:
        return None
    pairs = {i for i, u, v in hits}
    branches = Counter(
        (u[na], v[nb]) for i, u, v in hits if len(u) > na and len(v) > nb
    )
    d.update(spans)
    d.update(
        copies=len(hits),
        unique=len(pairs),
        combinations=len(branches),
        replicated=sum(n >= 2 for n in branches.values()),
        consensus=len(hits) / max(1, len(observed)),
        multiuse=(len(hits) - len(pairs)),
        opportunities=len(tandems),
        seed_hits=len(observed),
    )
    return d


def locate(raw, scores, keys, single):
    # Preserve the old repeat decisions even if the anchor index is saturated.
    anchors = set(keys)
    assigned = defaultdict(dict)
    for t, p in scores.items():
        if p < 0.015 and raw[t]["both"] == 0 and raw[t]["ends"] == 0:
            continue
        options = []
        for i in range(len(t) - K + 1):
            text = t[i : i + K]
            w = _canon(text)
            if w not in anchors:
                continue
            u = t if text == w else _rc(t)
            q = i if text == w else len(t) - K - i
            options.append(
                (-len(single[w]), abs(len(t) - K - 2 * i), w, u[:q][::-1], u[q + K :])
            )
        if options:
            _, _, w, a, b = min(options)
            assigned[w][a, b] = t
    return assigned


def evidence(raw, scores, keys, lines):
    single, tandem = contexts(keys, lines)
    assigned = locate(raw, scores, keys, single)
    records = {}
    evaluated = 0
    for w in keys:
        observations = single[w]
        if len(observations) < 2 or not tandem[w]:
            continue
        variants = assigned[w].copy()
        prefixes = junctions([u for _, u, v in observations])
        suffixes = junctions([v for _, u, v in observations])
        for a in prefixes:
            for b in suffixes:
                if len(a) + len(b) > MAX_EXTRA:
                    continue
                text = a[::-1] + w + b
                name = _canon(text)
                if text != _rc(text):
                    variants[a, b] = name
        for (a, b), t in sorted(variants.items()):
            evaluated += 1
            keep_old = scores.get(t, 0) >= 0.015
            d = detail(observations, tandem[w], a, b, keep_old)
            if d is None:
                continue
            value = (d["pairs"], d["copies"], d["seed_hits"])
            if t not in records or value > records[t][0]:
                records[t] = (value, d)
    notes = dict(
        saturated=sum(len(x) >= MAX_HITS for x in single.values()),
        single=sum(map(len, single.values())),
        double=sum(map(len, tandem.values())),
        evaluated=evaluated,
        assessed=len(records),
    )
    return {k: d for k, (v, d) in sorted(records.items())}, notes
