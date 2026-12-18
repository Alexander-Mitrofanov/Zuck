"""Count exact spacer and site evidence in one bounded FASTQ pass."""

from collections import defaultdict
from contextlib import ExitStack, closing
import gzip
import hashlib
import io
from itertools import zip_longest
from pathlib import Path
import re
import zlib

_RC = bytes.maketrans(b"ACGTNRYKMSWBDHV", b"TGCANYRMKSWVHDB")
_INVALID_BASE = re.compile(rb"[^ACGTNRYKMSWBDHV]")
_INVALID_QUALITY = re.compile(rb"[^!-~]")
_MAX_RECORD = 1 << 20
_MAX_WORDS = 20_000
_MAX_QUERY = 4_000_000
_MAX_BASES = 4_000_000_000
_MAX_CHECKS = 16_000_000
_MAX_EVIDENCE = 500_000


class Limit(Exception):
    """Discard this scan completely if a bound or pairing check fails."""


def _rc(seq):
    return seq.translate(_RC)[::-1]


def _identity(header, mate):
    if not header.startswith(b"@"):
        raise ValueError("Invalid FASTQ header")
    fields = header[1:].split(None, 1)
    if not fields:
        raise ValueError("Empty FASTQ name")
    key = fields[0]
    if mate is None:
        return key
    tagged = key.endswith((b"/1", b"/2"))
    if tagged:
        if key[-1:] != mate or len(key) == 2:
            raise Limit("unverified_mates")
        key = key[:-2]
    casava = len(fields) == 2 and fields[1][:2] in (b"1:", b"2:")
    if casava and fields[1][:1] != mate:
        raise Limit("unverified_mates")
    return key, tagged, casava


def _records(stack, path, mate):
    raw = stack.enter_context(Path(path).open("rb"))
    stream = raw
    if raw.peek(2)[:2] == b"\x1f\x8b":
        stream = stack.enter_context(io.BufferedReader(gzip.GzipFile(fileobj=raw)))
    read = stream.readline
    while title := read(_MAX_RECORD):
        if len(title) == _MAX_RECORD:
            raise Limit("record_limit")
        key = _identity(title, mate)
        seq = read(_MAX_RECORD).rstrip(b"\r\n")
        plus = read(_MAX_RECORD)
        if plus and not plus.startswith(b"+"):
            buf = bytearray(seq)
            while plus and not plus.startswith(b"+"):
                more = plus.rstrip(b"\r\n")
                if not more:
                    raise ValueError("Empty FASTQ sequence line")
                buf.extend(more)
                if len(buf) >= _MAX_RECORD:
                    raise Limit("record_limit")
                plus = read(_MAX_RECORD)
            seq = bytes(buf)
        if max(len(seq), len(plus)) >= _MAX_RECORD:
            raise Limit("record_limit")
        seq = seq.upper()
        if not plus or not seq or _INVALID_BASE.search(seq):
            raise ValueError("Invalid FASTQ sequence or missing separator")
        remaining = len(seq)
        while remaining:
            quality = read(_MAX_RECORD).rstrip(b"\r\n")
            if (
                not quality
                or len(quality) > remaining
                or _INVALID_QUALITY.search(quality)
            ):
                raise ValueError("Invalid FASTQ qualities")
            remaining -= len(quality)
        yield key, seq


def _templates(paths):
    with ExitStack() as stack:
        if len(paths) == 1:
            for _, seq in _records(stack, paths[0], None):
                yield (seq,)
            return
        left = _records(stack, paths[0], b"1")
        right = _records(stack, paths[1], b"2")
        for a, b in zip_longest(left, right):
            if a is None or b is None or a[0] != b[0]:
                raise Limit("unverified_mates")
            yield a[1], b[1]


def _fingerprint(pair):
    strands = sorted(min(seq, _rc(seq)) for seq in pair)
    return hashlib.blake2b(b"\0".join(strands), digest_size=16).digest()


def _index(words):
    index = defaultdict(list)
    hits = {}
    bases = 0
    for key in words:
        if not isinstance(key, str) or len(key) < 17 or key in hits:
            raise ValueError("Expected distinct canonical words of at least 17 bases")
        bases += len(key)
        if len(hits) >= _MAX_WORDS or bases > _MAX_QUERY:
            raise Limit("catalog_limit")
        seq = key.encode("ascii")
        reverse = _rc(seq)
        if seq.strip(b"ACGT") or seq > reverse:
            raise ValueError("Noncanonical or ambiguous query")
        hits[key] = 0
        strands = ((seq, 0),) if reverse == seq else ((seq, 1), (reverse, -1))
        for strand, direction in strands:
            for shift in range(6):
                index[strand[shift : shift + 12]].append(
                    (key, strand, direction, shift)
                )
    return hits, index


def scan(paths, words):
    """Return raw hits, distinct fragment fingerprints and offsets by word.

    Ordered mates and both strands contribute to raw hits, including overlaps.
    Collapse fingerprints across read names, qualities, strands and mate order.
    Use the minimum normalized start per fingerprint across all its occurrences.
    Fingerprints cannot establish that two observations are independent molecules.
    """
    paths = tuple(paths)
    if len(paths) not in (1, 2):
        raise ValueError("Expected one FASTQ or an ordered mate pair")
    hits, index = _index(words)
    if not hits:
        return {}
    observations = {key: {} for key in hits}
    bases = checks = evidence = 0
    lookup = index.get
    try:
        with closing(_templates(paths)) as templates:
            for pair in templates:
                fingerprint = None
                for seq in pair:
                    bases += len(seq)
                    if bases > _MAX_BASES:
                        raise Limit("read_limit")
                    # Every 17+ nt occurrence has exactly one of its first six
                    # 12-base seeds on the grid, even at either read boundary.
                    for pos in range(5, len(seq) - 11, 6):
                        matches = lookup(seq[pos : pos + 12])
                        if not matches:
                            continue
                        checks += len(matches)
                        if checks > _MAX_CHECKS:
                            raise Limit("verification_limit")
                        for key, word, direction, shift in matches:
                            start = pos - shift
                            if not seq.startswith(word, start):
                                continue
                            hits[key] += 1
                            if fingerprint is None:
                                fingerprint = _fingerprint(pair)
                            other = len(seq) - start - len(word)
                            if direction < 0:
                                start = other
                            elif direction == 0:
                                start = min(start, other)
                            support = observations[key]
                            old = support.get(fingerprint)
                            if old is None:
                                evidence += 1
                                if evidence > _MAX_EVIDENCE:
                                    raise Limit("evidence_limit")
                            if old is None or start < old:
                                support[fingerprint] = start
    except (gzip.BadGzipFile, EOFError, zlib.error) as error:
        raise ValueError("Invalid compressed FASTQ") from error
    return {
        key: dict(
            hits=hits[key], fragments=len(support), offsets=len(set(support.values()))
        )
        for key, support in observations.items()
    }
