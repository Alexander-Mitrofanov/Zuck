"""Run independent evidence consumers with a single synchronous FASTQ pass."""

import gzip
import io
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "baseline" / "baseline"))
from baseline.zuck_quality import _BudgetExceeded, _INVALID_QUALITY, _reads  # noqa: E402

_MAX_RECORD = 1 << 20


def _paired_records(path, number):
    """Require synchronized mate identifiers for a same-fragment contradiction."""
    with Path(path).open("rb") as raw:
        stream = (
            io.BufferedReader(gzip.GzipFile(fileobj=raw))
            if raw.peek(2)[:2] == b"\x1f\x8b"
            else raw
        )
        with stream:
            read = stream.readline
            while header := read(_MAX_RECORD):
                seq, plus, quality = (read(_MAX_RECORD) for _ in range(3))
                if max(len(header), len(seq), len(plus), len(quality)) >= _MAX_RECORD:
                    raise _BudgetExceeded("record_limit")
                seq = seq.rstrip(b"\r\n").upper()
                quality = quality.rstrip(b"\r\n")
                if not (
                    header.startswith(b"@")
                    and seq
                    and plus.startswith(b"+")
                    and len(quality) == len(seq)
                ):
                    raise _BudgetExceeded("format_limit")
                if _INVALID_QUALITY.search(quality):
                    raise ValueError("Invalid Phred+33 quality")
                fields = header[1:].split()
                if not fields:
                    raise _BudgetExceeded("unverified_mates")
                key = fields[0]
                if key.endswith((b"/1", b"/2")):
                    if key[-1:] != number or len(key) == 2:
                        raise _BudgetExceeded("unverified_mates")
                    key = key[:-2]
                if (
                    len(fields) > 1
                    and fields[1][:2] in (b"1:", b"2:")
                    and fields[1][:1] != number
                ):
                    raise _BudgetExceeded("unverified_mates")
                yield key, (seq, quality)


def _pairs(paths):
    if len(paths) == 1:
        for read in _reads(paths[0]):
            yield (read,)
        return
    a, b = paths
    for (x, r), (y, s) in zip(
        _paired_records(a, b"1"), _paired_records(b, b"2"), strict=True
    ):
        if x != y:
            raise _BudgetExceeded("unverified_mates")
        yield r, s


def scan(paths, consumers):
    """Prime each generator, send each pair once, and use None for EOF.

    Modules may abstain before or during a scan. A read-level limit
    invalidates the entire evidence stream for every remaining consumer.
    """
    running = dict(consumers)
    result = {}

    def advance(pair, error=None):
        for name, consumer in tuple(running.items()):
            try:
                if error is None:
                    consumer.send(pair)
                else:
                    consumer.throw(_BudgetExceeded(str(error)))
            except StopIteration as finished:
                result[name] = finished.value
                del running[name]

    try:
        advance(None)
        if running:
            try:
                for pair in _pairs(paths):
                    advance(pair)
                    if not running:
                        break
            except _BudgetExceeded as error:
                advance(None, error)
            else:
                advance(None)
        if running:
            raise ValueError("Unfinished evidence scan")
        return result
    finally:
        for consumer in running.values():
            consumer.close()
