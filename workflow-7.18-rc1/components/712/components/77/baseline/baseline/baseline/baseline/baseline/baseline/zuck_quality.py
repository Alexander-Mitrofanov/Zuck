"""Compare observed base qualities for one-substitution spacer alternatives.

The Q30 policy uses only native entries and the original Phred+33 reads.
All result rows are retained. The caller chooses how to use the flag.
"""

from collections import Counter, defaultdict
from contextlib import ExitStack
import gzip
import io
from pathlib import Path
import re


_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_INVALID_QUALITY = re.compile(rb"[^!-~]")
_MAX_RECORD = 1 << 20
_MAX_QUERY_BASES = 2_000_000
_MAX_ANCHORS = 262_144
_MAX_CHECKS = 8_000_000
_MAX_READ_BASES = 4_000_000_000


class _BudgetExceeded(Exception):
    """Incomplete scans must never supply the evidence to suppress a call."""


def _rc(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


def _blank(reason):
    return {
        "q30_flag": 0,
        "q30_reason": reason,
        "q30_neighbor": "",
        "q30_pos": "",
        "q30_peer_pos": "",
        "q30_hits": "",
        "q30_peer_hits": "",
        "q30_max": "",
        "q30_peer_max": "",
    }


def _reads(path):
    """Stream plain or gzip FASTQ, including wrapped sequence and quality."""
    with ExitStack() as stack:
        raw = stack.enter_context(Path(path).open("rb"))
        stream = raw
        if raw.peek(2)[:2] == b"\x1f\x8b":
            stream = stack.enter_context(io.BufferedReader(gzip.GzipFile(fileobj=raw)))
        line = stream.readline
        limit = _MAX_RECORD + 1
        while header := line(limit):
            if len(header) >= limit:
                raise _BudgetExceeded("record_limit")
            if not header.startswith(b"@"):
                raise ValueError(f"Invalid FASTQ header in {path}")
            seq = line(limit).rstrip(b"\r\n")
            plus = line(limit)
            while plus and not plus.startswith(b"+"):
                seq += plus.rstrip(b"\r\n")
                if len(seq) > _MAX_RECORD:
                    raise _BudgetExceeded("record_limit")
                plus = line(limit)
            if len(seq) > _MAX_RECORD or len(plus) >= limit:
                raise _BudgetExceeded("record_limit")
            if not plus or not seq:
                raise ValueError(f"Incomplete FASTQ sequence in {path}")
            quality = line(limit).rstrip(b"\r\n")
            while len(quality) < len(seq):
                continuation = line(limit)
                if not continuation:
                    raise ValueError(f"Incomplete FASTQ quality in {path}")
                quality += continuation.rstrip(b"\r\n")
            if len(quality) != len(seq) or _INVALID_QUALITY.search(quality):
                raise ValueError(f"Invalid Phred+33 quality in {path}")
            yield seq.upper(), quality


def _candidates(entries, result):
    """Test mutations against a family index in both orientations."""
    copies = Counter(row["canonical_spacer"] for row in entries)
    if (
        sum(len(r["canonical_spacer"]) + len(r["family_repeat"]) for r in entries)
        > _MAX_QUERY_BASES
    ):
        raise _BudgetExceeded("query_limit")
    families = defaultdict(dict)
    invalid = set()
    for row in entries:
        s, rep = row["canonical_spacer"], row["family_repeat"]
        family = min(rep, _rc(rep)), len(s)
        if not s or not rep or set(s + rep) - set("ACGT"):
            invalid.add(family)
            continue
        if s != min(s, _rc(s)):
            raise ValueError("Noncanonical spacer in native entry")
        families[family][s] = families[family][_rc(s)] = s
    for row in entries:
        s, rep = row["canonical_spacer"], row["family_repeat"]
        family = min(rep, _rc(rep)), len(s)
        out = result[s]
        if copies[s] != 1:
            out["q30_reason"] = "multiple_entries"
            continue
        if str(row["templates"]) != "1":
            out["q30_reason"] = (
                "protected_support" if row["templates"] else "missing_support"
            )
            continue
        if family in invalid or s == _rc(s):
            out["q30_reason"] = "ambiguous_sequence"
            continue
        index = families[family]
        matches = []
        for i, original in enumerate(s):
            for base in "ACGT":
                if base == original:
                    continue
                variant = s[:i] + base + s[i + 1 :]
                peer = index.get(variant)
                if peer is not None and peer != s:
                    j = i if peer == variant else len(s) - 1 - i
                    matches.append((peer, i, j))
            if len(matches) > 1:
                break
        if not matches:
            continue
        if len(matches) != 1 or matches[0][0] == _rc(matches[0][0]):
            out["q30_reason"] = "ambiguous_neighbor"
            continue
        peer, i, j = matches[0]
        out.update(q30_neighbor=peer, q30_pos=i + 1, q30_peer_pos=j + 1)
        yield s, peer, i, j


def _scan(required, paths):
    """Use one sampled seed per potential intact occurrence, including overlaps.

    Every target contains a complete seed at offsets 0 through stride-1.
    Exactly one such seed starts on the sampled grid, regardless of the read
    offset or strand. Verify the whole string before counting the quality.
    """
    shortest = min(map(len, required))
    k = min(14, shortest)
    stride = shortest - k + 1
    if 2 * len(required) * stride > _MAX_ANCHORS:
        raise _BudgetExceeded("anchor_limit")
    index = defaultdict(list)
    scores = {}
    for s, positions in required.items():
        for pos in positions:
            scores[s, pos] = [0, -1]
        for reverse, word in ((False, s.encode()), (True, _rc(s).encode())):
            updates = [
                (len(s) - 1 - pos if reverse else pos, scores[s, pos])
                for pos in positions
            ]
            for offset in range(stride):
                index[word[offset : offset + k]].append((word, offset, updates))
    checks = bases = 0
    for path in paths:
        for sequence, quality in _reads(path):
            bases += len(sequence)
            if bases > _MAX_READ_BASES:
                raise _BudgetExceeded("read_limit")
            for pos in range(stride - 1, len(sequence) - k + 1, stride):
                hits = index.get(sequence[pos : pos + k])
                if not hits:
                    continue
                checks += len(hits)
                if checks > _MAX_CHECKS:
                    raise _BudgetExceeded("comparison_limit")
                for word, offset, updates in hits:
                    start = pos - offset
                    if sequence.startswith(word, start):
                        for site, score in updates:
                            score[0] += 1
                            score[1] = max(score[1], quality[start + site] - 33)
    return scores


def evaluate(entries, paths):
    """Return one evidence row per canonical spacer, with one-based site indices.

    Blank fields are unmeasured. Hit counts include both mates and all intact
    occurrences. They are separate from the caller's template evidence.
    """
    if len(paths) not in (1, 2):
        raise ValueError("Expected one FASTQ or a pair of FASTQs")
    result = {r["canonical_spacer"]: _blank("no_neighbor") for r in entries}
    try:
        pairs = list(_candidates(entries, result))
        if not pairs:
            return result
        required = defaultdict(set)
        for s, peer, i, j in pairs:
            required[s].add(i)
            required[peer].add(j)
        scores = _scan(required, paths)
    except _BudgetExceeded as exc:
        for s in result:
            result[s] = _blank(str(exc))
        return result
    for s, peer, i, j in pairs:
        n, q = scores[s, i]
        m, p = scores[peer, j]
        flag = int(bool(n and m and q < 30 <= p))
        if not n or not m:
            reason = "missing_observation"
        elif flag:
            reason = "lower_quality"
        else:
            reason = "no_q30_contrast"
        result[s].update(
            q30_flag=flag,
            q30_reason=reason,
            q30_hits=n,
            q30_peer_hits=m,
            q30_max=q if n else "",
            q30_peer_max=p if m else "",
        )
    return result
