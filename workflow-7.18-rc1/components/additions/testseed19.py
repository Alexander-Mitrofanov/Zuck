"""Direct search oracle for the fixed-width context index. All inputs are random text."""

from collections import Counter
import os
from pathlib import Path
from random import Random
import tempfile
import unittest
from fastdetect17 import native
from polish91 import _canon, _rc


def expected(pairs, keys):
    index = {
        t: j * 2 + i for j, w in enumerate(keys) for i, t in enumerate((w, _rc(w)))
    }
    result = []
    count = Counter()
    seen = set()
    for i, ends in enumerate(pairs, 1):
        fp = tuple(sorted(map(_canon, ends)))
        if fp in seen:
            continue
        for mate, seq in enumerate(ends, 1):
            hits = []
            for j in range(len(seq) - 18):
                idx = index.get(seq[j : j + 19])
                if idx is None:
                    continue
                seen.add(fp)
                count[idx // 2] += 1
                if count[idx // 2] <= 4000:
                    hits.append(f"{idx},{j}")
            if hits:
                result.append("\t".join([str(i), str(mate), seq, *hits]))
    return len(pairs), len(seen), result


def write(root, pairs):
    paths = [root / ("read" + str(j) + ".fastq") for j in (1, 2)]
    for j, path in enumerate(paths):
        with path.open("x", encoding="ascii", newline="") as f:
            for i, ends in enumerate(pairs):
                x = ends[j]
                y = x.lower() if i % 4 == 0 else x
                eol = "\r\n" if i % 3 == 0 else "\n"
                print(
                    f"@r{i}/{j + 1} tag", y, "+", "I" * len(x), sep=eol, end=eol, file=f
                )
    return paths


class ExactIndex(unittest.TestCase):
    def setUp(self):
        self.exe = Path(
            os.environ.get("TEST_SEED19", Path(__file__).with_name("seed19"))
        )
        store = tempfile.TemporaryDirectory()
        self.addCleanup(store.cleanup)
        self.root = Path(store.name)

    def test_exact(self):
        rng = Random(71998)
        words = sorted({_canon("".join(rng.choices("ACGT", k=19))) for _ in range(110)})
        pairs = []
        for i in range(960):
            n = rng.choice([1, 18, 19, 29, 100, 124, 150, 160, 511, 1024])
            a = rng.choice(words)
            b = rng.choice(words)
            x = "".join(rng.choices("ACGT", k=n))
            t = "".join(rng.choices("ANGT", k=n))
            if i % 4 != 3:
                x = (a + t[:22] + a + x)[:n]
            if i % 5 != 1:
                t = (
                    (t[:7] + _rc(a) + _rc(b) + b + x + t)[-min(n, 156) :]
                    if i % 2
                    else (b + "N" + _rc(b) + t)[:n]
                )
            pairs.append((_rc(x) if i % 3 == 1 else x, t))
        pairs += pairs[::9] + [(_rc(y), _rc(x)) for x, y in pairs[::7]]
        paths = write(self.root, pairs)
        for queries in [[], words[:1], words[:31], words]:
            self.assertEqual(native(self.exe, paths, queries), expected(pairs, queries))

    def test_overlapping(self):
        rng = Random(71902)
        pairs = [("A" * 1000, "".join(rng.choices("ACGT", k=41))) for i in range(10)]
        w = ["A" * 19]
        self.assertEqual(
            native(self.exe, write(self.root, pairs), w), expected(pairs, w)
        )

    def test_reject(self):
        paths = write(self.root, [("A" * 19, "C" * 19)])
        for q in [
            ["C" * 19, "A" * 19],
            ["A" * 18],
            ["T" * 19],
            ["G" * 18 + "N"],
            ["C" * 19] * 2,
        ]:
            with self.assertRaisesRegex(ValueError, "Invalid context query"):
                native(self.exe, paths, q)
        with self.assertRaisesRegex(ValueError, "Mates out of order"):
            native(self.exe, paths[::-1], [])

    def test_width(self):
        rng = Random(71208)
        keys = sorted({_canon("".join(rng.choices("ACGT", k=19))) for _ in range(2099)})
        pairs = [(keys[2047] + keys[110], keys[6] + keys[0])]
        paths = write(self.root, pairs)
        self.assertEqual(
            native(self.exe, paths, keys[:2048]), expected(pairs, keys[:2048])
        )
        with self.assertRaisesRegex(ValueError, "Invalid context query"):
            native(self.exe, paths, keys)


if __name__ == "__main__":
    unittest.main()
