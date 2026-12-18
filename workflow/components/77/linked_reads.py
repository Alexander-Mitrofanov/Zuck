"""Linked support for direct, equal-length alternatives in one FASTQ pass."""

from collections import defaultdict
from contextlib import closing
import gzip
import zlib

import witness76 as w

_MIN = 17
_SEED = 14
_STEP = _MIN - _SEED + 1
_MAX_EDGES = 10_000
_MAX_ANCHORS = 120_000
_MAX_VARIANTS = 3_000_000
_MAX_BASES = 4_000_000_000
_MAX_CHECKS = 16_000_000
_MAX_EVIDENCE = 500_000
_DNA = b"ACGT"
_BASES = tuple(bytes([b]) for b in _DNA)


def _orient(edge):
    child, parent = edge
    for word in edge:
        if (
            not isinstance(word, str)
            or not 19 <= len(word) <= 128
            or word.strip("ACGT")
        ):
            raise ValueError("Expected 19–128 uppercase unambiguous bases")
    if len(child) != len(parent):
        raise ValueError("Unequal spacer lengths")
    a, b = child.encode(), parent.encode()
    back = w._rc(b)
    if a > w._rc(a) or b > back:
        raise ValueError("Use canonical spacer strings")
    direct, reverse = (sum(x != y for x, y in zip(a, seq)) for seq in (b, back))
    if not 1 <= min(direct, reverse) <= 4:
        raise ValueError("Expected one to four differences")
    if direct == reverse:
        return None
    return a, b if direct < reverse else back


def _variants(seed):
    yield seed
    for i, original in enumerate(seed):
        for b in _BASES:
            if b[0] != original:
                yield seed[:i] + b + seed[i + 1 :]


def _index(edges):
    records = defaultdict(list)
    votes = {}
    count = 0
    for edge in edges:
        if len(votes) >= _MAX_EDGES:
            raise w.Limit("link_edge_limit")
        if edge in votes:
            raise ValueError("Duplicate directed comparison")
        votes[edge] = {}
        pair = _orient(edge)
        if pair is None:
            continue
        for reverse in (False, True):
            a, b = (w._rc(x) for x in pair) if reverse else pair
            sites = tuple(i for i, (x, y) in enumerate(zip(a, b)) if x != y)
            # Every eligible overlap contains a 17-base segment covering the
            # disputes, or the first 17 bases starting at the first dispute
            # if the span is longer. One 14-base grid seed fits in that segment.
            lo = max(0, min(sites[0], sites[-1] + 1 - _MIN))
            hi = min(sites[0], len(a) - _MIN) + _STEP
            for side, word in enumerate((a, b)):
                for shift in range(lo, hi):
                    count += 1
                    if count > _MAX_ANCHORS:
                        raise w.Limit("link_anchor_limit")
                    records[word[shift : shift + _SEED]].append(
                        (edge, side, word, sites, reverse, shift)
                    )
    index = {}
    for seed, group in records.items():
        # Share the occurrence list across the 43 allowed seed variants.
        bucket = tuple(group)
        for key in _variants(seed):
            index[key] = index[key] + bucket if key in index else bucket
        if len(index) > _MAX_VARIANTS:
            raise w.Limit("link_index_limit")
    return votes, index


def _aligned(seq, word, sites, start):
    if start + sites[0] < 0 or start + sites[-1] >= len(seq):
        return False
    first, end = max(0, -start), min(len(word), len(seq) - start)
    if end - first < _MIN:
        return False
    if any(seq[start + i] != word[i] for i in sites):
        return False
    observed = seq[start + first : start + end]
    reference = word[first:end]
    if observed == reference:
        return True
    if observed.strip(_DNA):
        return False
    return sum(a != b for a, b in zip(observed, reference)) <= 1


def _placements(seq, index, checks):
    """Keep a single placement per edge in this read. None marks a conflict."""
    seen = {}
    for pos in range(_STEP - 1, len(seq) - _SEED + 1, _STEP):
        records = index.get(seq[pos : pos + _SEED])
        if not records:
            continue
        checks += len(records)
        if checks > _MAX_CHECKS:
            raise w.Limit("link_check_limit")
        for edge, side, word, sites, reverse, shift in records:
            start = pos - shift
            offset = len(seq) - start - len(word) if reverse else start
            placement = (side, offset, reverse)
            if edge in seen and seen[edge] in (None, placement):
                continue
            if _aligned(seq, word, sites, start):
                seen[edge] = None if edge in seen else placement
    return seen, checks


def _merge(a, b):
    if a is None or b is None or a[0] != b[0]:
        return None
    return a[0], min(a[1], b[1])


def _summarize(votes):
    a, b = [], []
    for item in votes.values():
        if item is not None:
            (a, b)[item[0]].append(item[1])
    return dict(
        child=len(a),
        parent=len(b),
        child_offsets=len(set(a)),
        parent_offsets=len(set(b)),
        conflicts=len(votes) - len(a) - len(b),
    )


def scan(paths, edges):
    """Compare the two listed patterns independently for each directed edge.

    A single read must cover all differing positions exactly, with at least
    17 aligned ACGT bases and at most one substitution elsewhere in the entire
    ungapped overlap. Clipped observations from separate mates cannot be joined.
    A tie in the relative orientation of the two words abstains. Multiple valid
    placements within a read and discordant spanning mates count as conflicts.
    Duplicate fragment sequences collapse regardless of strand and mate order.
    Use the minimum normalized full-spacer start per fingerprint. A sequence
    fingerprint is only a proxy for independent molecular support.
    """
    paths = tuple(paths)
    if len(paths) not in (1, 2):
        raise ValueError("Expected one FASTQ or an ordered mate pair")
    votes, index = _index(edges)
    if index:
        bases = checks = evidence = 0
        try:
            with closing(w._templates(paths)) as templates:
                for pair in templates:
                    fragment = {}
                    for seq in pair:
                        bases += len(seq)
                        if bases > _MAX_BASES:
                            raise w.Limit("link_read_limit")
                        matches, checks = _placements(seq, index, checks)
                        for edge, placement in matches.items():
                            item = placement[:2] if placement is not None else None
                            fragment[edge] = _merge(fragment.get(edge, item), item)
                    if not fragment:
                        continue
                    fingerprint = w._fingerprint(pair)
                    for edge, item in fragment.items():
                        bucket = votes[edge]
                        if fingerprint not in bucket:
                            evidence += 1
                            if evidence > _MAX_EVIDENCE:
                                raise w.Limit("link_evidence_limit")
                        bucket[fingerprint] = _merge(
                            bucket.get(fingerprint, item), item
                        )
        except (gzip.BadGzipFile, EOFError, zlib.error) as error:
            raise ValueError("Invalid compressed FASTQ") from error
    return {edge: _summarize(bucket) for edge, bucket in votes.items()}
