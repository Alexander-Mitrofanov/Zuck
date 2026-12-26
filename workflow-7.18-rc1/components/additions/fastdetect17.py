"""First-pass repeat selection for a separately evaluated speed experiment."""

from collections import defaultdict, Counter
from pathlib import Path
import tempfile
import subprocess
from polish91 import _canon, _rc


def native(executable, paths, owners=None):
    if len(paths) != 2:
        raise ValueError("Two mates required")
    with tempfile.TemporaryDirectory() as name:
        cmd = [executable, *paths]
        if owners is not None:
            f = Path(name) / "query.txt"
            f.write_text("".join(s + "\n" for s in owners), encoding="ascii")
            cmd.append(f)
        p = subprocess.run(cmd, capture_output=True)
    if p.returncode:
        raise ValueError(p.stderr.decode("utf-8", "replace")[-500:])
    n, retained = map(int, p.stderr.split())
    if not 0 <= retained <= n:
        raise ValueError("Invalid pair count")
    return n, retained, p.stdout.decode("ascii").splitlines()


def apart(vals, k=10, maxn=8):
    # A single point error cannot supply an independent end context.
    support = []
    for s, n in Counter(vals).most_common():
        if all(sum(a != b for a, b in zip(s[:k], t[:k])) >= 3 for t in support):
            support.append(s)
            if len(support) >= maxn:
                break
    return len(support)


def candidates(lines):
    buckets = defaultdict(dict)
    for line in lines:
        ident, mate, offset, repeat, mid, left_end, right_end = line.split("\t")
        fid = int(ident)
        n = len(repeat)
        for a in range(4):
            for b in range(4):
                if not 19 <= n - a - b <= 54 or not 20 <= len(mid) + a + b <= 54:
                    continue
                t = repeat[a : n - b]
                inv = _rc(t)
                if t == inv:
                    continue
                word = repeat[n - b :] + mid + repeat[:a]
                left, right = left_end == "1" and a == 0, right_end == "1" and b == 0
                if inv < t:
                    t = inv
                    word = _rc(word)
                    left, right = right, left
                q = buckets[t]
                if len(q) >= 4000:
                    continue
                key = fid, word
                old = q.get(key, (False, False))
                q[key] = (old[0] or left, old[1] or right)
        if len(buckets) > 400000:
            raise ValueError("Too many candidate families")
    ans = {}
    for t, rows in sorted(buckets.items()):
        if len(rows) < 2:
            continue
        fids = {i for i, w in rows}
        words = sorted({w for i, w in rows})
        if len(words) < 2 or len(fids) < 2:
            continue
        first = {w[0] for w in words}
        last = {w[-1] for w in words}
        if len(first) < 2 and len(last) < 2:
            continue
        lhs = {w for (i, w), (a, b) in rows.items() if a}
        rhs = {w for (i, w), (a, b) in rows.items() if b}
        both = {w for (i, w), (a, b) in rows.items() if a and b}
        if not (lhs or rhs):
            continue
        widths = Counter(map(len, words))
        before = apart([w[::-1] for w in words])
        after = apart(words)
        if max(before, after) < 2:
            continue
        supported = min(len(lhs), len(rhs))
        diverse = min(before, after)
        ans[t] = dict(
            pairs=len(fids),
            words=len(words),
            left=len(lhs),
            right=len(rhs),
            both=len(both),
            ends=supported,
            first=len(first),
            last=len(last),
            letters=min(len(first), len(last)),
            before=before,
            after=after,
            diverse=diverse,
            left_max=max(Counter(w[-1] for w in words).values()) / len(words),
            right_max=max(Counter(w[0] for w in words).values()) / len(words),
            common=widths.most_common(1)[0][0],
            length=len(t),
            mean=sum(map(len, words)) / len(words),
        )
    return ans


def eligible(
    v, *, depth=3, ends=1, diverse=2, letters=1, both=0, fraction=0.0, limit=1
):
    return (
        v["pairs"] >= depth
        and v["words"] >= depth
        and v["ends"] >= max(ends, fraction * v["words"])
        and v["diverse"] >= diverse
        and v["letters"] >= letters
        and v["both"] >= both
        and max(v["left_max"], v["right_max"]) <= limit
    )


def near(a, b):
    if len(a) > len(b):
        a, b = b, a
    for s in [a, _rc(a)]:
        for i in range(-4, len(b) - len(a) + 5):
            if (
                s[max(0, -i) : min(len(a), len(b) - i)]
                == b[max(0, i) : min(len(b), len(a) + i)]
            ):
                return True
    return False


def strength(v):
    return (
        3 * v["both"] + 2 * v["ends"] + min(v["words"], 20) + v["diverse"],
        v["length"],
    )


def select(proposals, *, allow=2, **options):
    seen = []
    for t in sorted(proposals, key=lambda x: strength(proposals[x]), reverse=True):
        v = proposals[t]
        if not eligible(v, **options):
            continue
        if v["both"] < allow and any(near(t, u) for u in seen):
            continue
        seen.append(t)
        if len(seen) > 2048:
            raise ValueError("Too many accepted repeats")
    return sorted(seen)


def discover(executable, paths):
    n, kept, lines = native(executable, paths)
    result = candidates(lines)
    if any(_canon(t) != t for t in result):
        raise ValueError("Incorrect orientation")
    return n, kept, result
