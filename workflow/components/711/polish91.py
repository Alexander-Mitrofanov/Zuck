"""Single-library correction of an isolated substitution in a spacer.

The primary call and all its candidates are observed in full. Partial reads
can veto a proposal but cannot create one. Counts use distinct paired sequence
fingerprints, which are proxies for molecules. A true rare allele can have
the same observations as an error. Keep the original calls for review.
"""

from collections import Counter, defaultdict

_RC = str.maketrans("ACGTN", "TGCAN")
_SEED = 10
_SITE = 19
_HOOK = 9


def _rc(s):
    return s.translate(_RC)[::-1]


def _canon(s):
    return min(s, _rc(s))


def _pairs(reads):
    """Pool repeated fragments, even when mates exchange positions."""
    identifiers = {}
    fingerprints = {}
    for pid, a, qa, b, qb in reads:
        a, b = a.upper(), b.upper()
        if not pid or not a or not b or len(a) != len(qa) or len(b) != len(qb):
            raise ValueError("Malformed paired sequence or quality")
        words = tuple(sorted((_canon(a), _canon(b))))
        fid = fingerprints.setdefault(words, len(fingerprints))
        if identifiers.setdefault(pid, fid) != fid:
            raise ValueError("Inconsistent sequence for a fragment ID")
        yield fid, a, qa, b, qb


def _orientation(x, start, end, repeat):
    """Return left/right exact hooks in each possible repeat orientation."""
    left = x[max(0, start - _HOOK) : start]
    right = x[end : end + _HOOK]
    return tuple(
        int(left == r[-_HOOK:]) | (int(right == r[:_HOOK]) << 1)
        for r in (repeat, _rc(repeat))
    )


def _observe(targets, reads):
    # One of two disjoint seeds survives a single substitution. Scan both
    # strands explicitly so offsets and qualities are in the original frame.
    index = defaultdict(list)
    for s in sorted(targets):
        index[s[:_SEED]].append((s, 0))
        index[s[-_SEED:]].append((s, len(s) - _SEED))
    by_word = defaultdict(lambda: defaultdict(list))
    for fid, a, qa, b, qb in _pairs(reads):
        for seq, qual in ((a, qa), (b, qb)):
            for x, q in ((seq, qual), (_rc(seq), qual[::-1])):
                seen = set()
                for j in range(len(x) - _SEED + 1):
                    for s, off in index.get(x[j : j + _SEED], ()):
                        i = j - off
                        end = i + len(s)
                        if i < 0 or end > len(x) or (s, i) in seen:
                            continue
                        seen.add((s, i))
                        word = x[i:end]
                        if word.strip("ACGT"):
                            continue
                        if sum(u != v for u, v in zip(s, word, strict=True)) > 1:
                            continue
                        hooks = _orientation(x, i, end, targets[s])
                        by_word[s][word].append((fid, i, q[i:end], hooks))
    return by_word


def _site_counts(proposals, reads):
    """Every 19-mer covering a disputed base, including unanchored mates."""
    catalog = defaultdict(set)
    for s, row in proposals.items():
        site = row["site"]
        for i in range(max(0, site - _SITE + 1), min(site, len(s) - _SITE) + 1):
            for base in "ACGT":
                probe = s[i:site] + base + s[site + 1 : i + _SITE]
                catalog[probe].add((s, base))
                catalog[_rc(probe)].add((s, base))
    hits = defaultdict(set)
    if not catalog:
        return hits
    for fid, a, _, b, _ in _pairs(reads):
        for x in (a, b):
            for i in range(len(x) - _SITE + 1):
                for key in catalog.get(x[i : i + _SITE], ()):
                    hits[key].add(fid)
    return hits


def _counts(evidence, site):
    pairs = {fid for fid, _, _, _ in evidence}
    offsets = {i for _, i, _, _ in evidence}
    quality = min(ord(q[site]) - 33 for _, _, q, _ in evidence)
    return pairs, len(offsets), quality


def _propose(s, repeat, by_word):
    if s not in by_word or len(by_word) < 2:
        return None
    sizes = {w: len({v[0] for v in obs}) for w, obs in by_word.items() if w != s}
    alt = min(sizes, key=lambda x: (-sizes[x], x))
    site = next(i for i, base in enumerate(alt) if s[i] != base)
    original, offsets, q = _counts(by_word[s], site)
    replacement, alt_offsets, other_q = _counts(by_word[alt], site)
    # The orientation of the owner need not match that of the spacer.
    # Choose the orientation with the most supporting pairs. Evidence
    # for the other orientation is an ambiguity veto.
    support = []
    for k in (0, 1):
        h = [(f, i, hooks[k]) for f, i, _, hooks in by_word[alt] if hooks[k]]
        support.append(
            (
                len({f for f, _, _ in h}),
                len({i for _, i, _ in h}),
                len({f for f, _, v in h if v == 3}),
                k,
            )
        )
    (other_anchors, _, _, _), (anchored, anchored_offsets, both, strand) = sorted(
        support
    )
    original_anchors = sum(bool(h[strand]) for _, _, _, h in by_word[s])
    opposite = any(h[1 - strand] for _, _, _, h in by_word[s])
    return dict(
        proposal=_canon(alt),
        owner=repeat,
        site=site,
        alternate=alt[site],
        original=len(original),
        original_offsets=offsets,
        original_q=q,
        fragments=len(replacement),
        offsets=alt_offsets,
        alternate_q=other_q,
        anchored=anchored,
        anchored_offsets=anchored_offsets,
        both_ends=both,
        original_anchored=int(bool(original_anchors)),
        ambiguous=int(
            bool(other_anchors or opposite or _canon(alt) == s or _rc(alt) in by_word)
        ),
        mixed_pairs=len(original & replacement),
        neighbors=len(sizes),
        runner_up=max((n for w, n in sizes.items() if w != alt), default=0),
    )


def _decision(v, owners):
    if v["original"] != 1 or v["original_site"] != 1:
        return "original_supported"
    if v["ambiguous"] or v["mixed_pairs"] or v["conflicts"]:
        return "conflicting_reads"
    if v["collisions"] or (v["merge"] and owners.get(v["proposal"]) != {v["owner"]}):
        return "collision"
    if v["runner_up"] or v["fragments"] < 2 + v["merge"]:
        return "weak_consensus"
    if v["alternate_q"] < 20 or v["offsets"] < 2:
        return "quality_or_offset"
    if v["anchored"] < 2 or v["anchored_offsets"] < 2 or not v["original_anchored"]:
        return "weak_context"
    if v["fragments"] == 2 and not v["both_ends"]:
        return "single_junction"
    return "merge" if v["merge"] else "correct"


def polish(spacers, owners, reads):
    """Return proposed edits keyed by the original canonical spacer.

    Apply only rows with accept == 1, all at once. Site is zero-based in
    the original frame. A proposal may canonicalize to the other strand.
    Reads must be reusable (two passes) and have Phred+33 qualities.
    """
    if iter(reads) is reads:
        raise ValueError("Expected reusable paired reads")
    targets = {}
    for s in sorted(spacers):
        if _canon(s) != s:
            raise ValueError("Expected canonical spacer")
        if (
            not 20 <= len(s) <= 64
            or s.strip("ACGT")
            or _rc(s) == s
            or len(owners.get(s, ())) != 1
        ):
            continue
        r = next(iter(owners[s]))
        if len(r) >= 19 and not r.strip("ACGT") and _rc(r) != r:
            targets[s] = r
    if not targets:
        return {}
    obs = _observe(targets, reads)
    calls = {}
    for s, r in targets.items():
        row = _propose(s, r, obs[s])
        if row is not None:
            calls[s] = row
    hits = _site_counts(calls, reads)
    counts = Counter(r["proposal"] for r in calls.values())
    for s, r in calls.items():
        a, b = s[r["site"]], r["alternate"]
        before, after = hits[s, a], hits[s, b]
        r.update(
            original_site=len(before),
            alternative_site=len(after),
            conflicts=len(before & after)
            + sum(len(hits[s, c]) for c in "ACGT" if c not in (a, b)),
            collisions=counts[r["proposal"]] - 1,
            merge=int(r["proposal"] in spacers),
        )
        r["reason"] = _decision(r, owners)
        r["accept"] = int(r["reason"] in ("correct", "merge"))
    protected = {v["proposal"] for v in calls.values() if v["accept"]}
    for s in protected.intersection(calls):
        if calls[s]["accept"]:
            calls[s].update(accept=0, reason="protect_destination")
    return calls
