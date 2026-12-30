"""Bounded read evidence for a frozen Zuck 7.10 result."""

import subprocess
import hashlib
import gzip
import shutil
import tempfile
from pathlib import Path

RECRUIT = "a6bf4a14e9a552293fdc37b10fe0aa2c32c9d3a58e592210fd2f1ba0f77786f5"


def sha(p):
    with Path(p).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def subset(exe, paths, words, expected):
    if sha(exe) != RECRUIT or len(paths) != 2 or len(words) > 110000:
        raise ValueError("Invalid recruitment inputs")
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        plain = []
        for i, p in enumerate(paths):
            with Path(p).open("rb") as f:
                compressed = f.read(2) == b"\x1f\x8b"
            if compressed:
                out = tmp / f"{i}.fq"
                with gzip.open(p, "rb") as source, out.open("xb") as target:
                    shutil.copyfileobj(source, target)
                p = out
            plain.append(p)
        query = tmp / "query"
        query.write_text("".join(s + "\n" for s in sorted(words)))
        job = subprocess.run([exe, query, *plain], capture_output=True, check=True)
        pairs, kept = map(int, job.stderr.split())
        reads = [line.split("\t") for line in job.stdout.decode().splitlines()]
        if (
            (expected is not None and pairs != expected)
            or len(reads) != kept
            or any(len(z) != 5 for z in reads)
        ):
            raise ValueError("Unexpected read inventory")
        return reads
