"""Exact shortcuts for dense observations. Count pairs of fingerprints, not rows."""

from collections import defaultdict
from features15 import context as exhaustive_context, paired as exhaustive_pair

CODE = bytes(
    [0 if x == 65 else 1 if x == 67 else 2 if x == 71 else 3 for x in range(256)]
)
MASK = int.from_bytes(b"\x01" * 12, "little")


def pack(word):
    if len(word) != 12 or word.strip("ACGT"):
        raise ValueError("Unexpected neighboring context")
    return int.from_bytes(word.encode("ascii").translate(CODE), "little")


def contacts(a, b):
    if not a or not b:
        return (0, 0, 0)
    if len(a) * len(b) <= 80:
        return exhaustive_context(a, b)
    # Each candidate order in b has a unique bit. Several overlapping
    # observations with the same fingerprint are a single possible neighbor.
    bits = {}
    right = [defaultdict(int), defaultdict(int)]
    for y in b:
        fid = y.frag.fid
        if fid not in bits:
            bits[fid] = 1 << len(bits)
        mask = bits[fid]
        for j, t in enumerate(y.contexts):
            if t:
                right[j][t] |= mask
    maps = [{pack(t): mask for t, mask in col.items()} for col in right]
    prev = [{}, {}]
    total = {}
    for x in a:
        fid = x.frag.fid
        if fid not in total:
            total[fid] = [0, 0, 0]
        vals = total[fid]
        for j, t in enumerate(x.contexts):
            if not t or not maps[j]:
                continue
            if t not in prev[j]:
                k = pack(t)
                common = different = 0
                for other, mask in maps[j].items():
                    diff = k ^ other
                    d = ((diff | (diff >> 1)) & MASK).bit_count()
                    if d <= 1:
                        common |= mask
                    if d >= 5:
                        different |= mask
                prev[j][t] = (common, different)
            same, apart = prev[j][t]
            vals[0] |= same
            vals[j + 1] |= apart
    out = [0, 0, 0]
    for fid, vals in total.items():
        valid = ~bits.get(fid, 0)
        for j, mask in enumerate(vals):
            out[j] += (mask & valid).bit_count()
    return tuple(out)


def paired_hit(obs, d):
    if len(obs) < 8:
        return exhaustive_pair(obs, d)
    groups = defaultdict(list)
    for x in obs:
        groups[x.frag.fid].append(x)
    return any(len(v) > 1 and exhaustive_pair(v, d) for v in groups.values())


def same_pair(full):
    seen = {}
    for x in full:
        fid = x.frag.fid
        if seen.setdefault(fid, x.frag.mate) != x.frag.mate:
            return True
    return False
