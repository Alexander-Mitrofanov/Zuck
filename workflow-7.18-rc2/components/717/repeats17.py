"""Compete overlapping repeat placements in the same read before assigning an interval."""

from collections import defaultdict, Counter
from segments15 import anchors, search_index
from polish91 import _pairs, _rc, _canon


def related(r, t):
    # A shorter repeat must align almost completely to a longer one.
    if len(r) > len(t):
        r, t = t, r
    if len(t) - len(r) > 18:
        return False
    for strand in (r, _rc(r)):
        for i in range(len(t) - len(r) + 1):
            n = 0
            for a, b in zip(strand, t[i:]):
                n += a != b
                if n > 2:
                    break
            if n <= 2:
                return True
    return False


def active(chosen):
    inventory = set(chosen["repeat"])
    available = inventory | {v["repeat"] for v in chosen["links"]}
    targets = sorted(
        t
        for t in available
        if 19 <= len(t) <= 54 and not t.strip("ACGT") and t != _rc(t)
    )
    # Three disjoint short words guarantee a hit under two substitutions.
    idx = defaultdict(set)
    for t in targets:
        for i in range(len(t) - 5):
            idx[_canon(t[i : i + 6])].add(t)
    keys = set()
    for t in targets:
        if t not in inventory:
            continue
        peers = set().union(*(idx[_canon(t[i : i + 6])] for i in range(len(t) - 5)))
        if len(peers) > 128:
            continue
        for other in peers - {t}:
            if related(t, other):
                keys.update([t, other])
        if len(keys) > 256:
            return set()
    return keys


def choices(x, idx, primary):
    hits = anchors(x, idx)
    if len(hits) > 64:
        return
    potential = []
    for r, i, j, left, edits in hits:
        if r not in primary:
            continue
        for t, k, last, right, more in hits:
            if r != t or not 20 <= k - j <= 54:
                continue
            word = x[j:k]
            if (
                word.strip("ACGT")
                or word == _rc(word)
                or any(b * 9 in word for b in "ACGT")
            ):
                continue
            # One matching position scores one unit. A substitution instead
            # costs three. This is a fixed ranking, not a calibrated probability.
            total = left + right - 4 * (edits + more)
            potential.append(
                (i, j, k, last, r, _canon(word), total, min(left, right), edits + more)
            )
    for a in potential:
        i, j, k, last, r, w, score, width, err = a
        competing = [
            b
            for b in potential
            if b != a
            and min(j, b[1]) - max(i, b[0]) >= 8
            and min(last, b[3]) - max(k, b[2]) >= 8
        ]
        margin = min((score - b[6] for b in competing), default=100)
        if margin < 0:
            continue
        rivals = sorted({(b[4], b[5]) for b in competing if b[5] != w})
        yield (r, w), j, width, err, margin, rivals


def maximum(counts):
    # Maximum number of distinct fragment and offset combinations with no
    # identifier reused on either side. Use augmenting paths for ties.
    at = defaultdict(set)
    for fid, offset in counts:
        at[fid].add(offset)
    used = {}

    def claim(fid, seen):
        for p in sorted(at[fid]):
            if p not in seen:
                seen.add(p)
                if p not in used or claim(used[p], seen):
                    used[p] = fid
                    return True
        return False

    for fid in sorted(at):
        claim(fid, set())
    return len(used)


def analyze(chosen, reads):
    keys = active(chosen)
    if not keys:
        return []
    primary = set(chosen["repeat"])
    idx = search_index(keys)
    winners = defaultdict(list)
    voters = defaultdict(set)
    used = set()
    for fid, a, q1, b, q2 in _pairs(reads):
        if fid in used:
            continue
        used.add(fid)
        for mate, seq in enumerate((a, b)):
            for reverse, x in enumerate((seq, _rc(seq))):
                for pair, offset, width, edits, margin, rivals in choices(
                    x, idx, primary
                ):
                    if margin == 0:
                        continue
                    winners[pair].append(
                        (fid, offset, width, edits, margin, mate, reverse, rivals)
                    )
                    voters[pair[1]].add(pair[0])
    rows = []
    for (r, w), observations in sorted(winners.items()):
        reliable = set()
        clean = set()
        best = 0
        rivals = defaultdict(set)
        for fid, offset, width, err, margin, mate, rev, others in observations:
            best = max(best, margin)
            if margin < 2 or width < 9 or err > 2:
                continue
            reliable.add((fid, offset))
            if width >= 12 and not err:
                clean.add((fid, offset))
            for rival in others:
                rivals[rival].add((fid, offset))
        rows.append(
            dict(
                owner=r,
                word=w,
                fragments=len({v[0] for v in observations}),
                starts=maximum(reliable),
                clean=maximum(clean),
                margin=best,
                unambiguous=len(voters[w]) == 1,
                rivals=[
                    dict(owner=t, word=s, support=maximum(counts))
                    for (t, s), counts in sorted(rivals.items())
                ],
            )
        )
    return rows


def call(
    chosen,
    rows,
    *,
    depth=2,
    clean=0,
    move=2,
    relax=False,
    repair=False,
    include=True,
    unique=True,
):
    links = {(x["repeat"], x["spacer"]) for x in chosen["links"]}
    seen = defaultdict(set)
    for t, s in links:
        seen[s].add(t)
    evidence = {(q["owner"], q["word"]): q for q in rows}
    incoming = defaultdict(set)
    accepted = {}
    for pair, v in evidence.items():
        t, s = pair
        if not v["starts"] or (unique and not v["unambiguous"]):
            continue
        if v["starts"] < depth and not (relax and v["clean"] and v["margin"] >= 3):
            continue
        if v["clean"] < clean:
            continue
        if seen.get(s, set()) - {t} and not repair:
            continue
        incoming[s].add(t)
        accepted[pair] = v
    additions = {}
    withdrawals = defaultdict(set)
    for pair, v in accepted.items():
        t, s = pair
        if len(incoming[s]) != 1:
            continue
        if pair not in links:
            if not include:
                continue
            if seen.get(s, set()) - {t}:
                if v["starts"] < move or len(seen[s]) != 1:
                    continue
                old = (next(iter(seen[s])), s)
                if evidence.get(old, {}).get("fragments") or not related(old[0], t):
                    continue
                withdrawals[old].add(pair)
            additions[pair] = v
        for other in v["rivals"]:
            r, w = other["owner"], other["word"]
            if (
                (r, w) not in links
                or w == s
                or len(seen[w]) != 1
                or other["support"] < move
                or len(t) <= len(r)
                or len(t) - len(r) != len(w) - len(s)
                or (s not in w and _rc(s) not in w)
                or evidence.get((r, w), {}).get("fragments")
            ):
                continue
            withdrawals[r, w].add(pair)
    removed = {
        p: next(iter(v))
        for p, v in withdrawals.items()
        if len(v) == 1 and not v & withdrawals.keys()
    }
    if not additions and not removed:
        return chosen, []
    new = (links - removed.keys()) | additions.keys()
    primary = set(chosen["repeat"])
    primary -= {t for t, s in links} - {t for t, s in new}
    result = dict(
        repeat=sorted(primary),
        spacer=sorted({s for t, s in new}),
        links=[
            dict(repeat=t, spacer=s, repeat_primary=int(t in primary))
            for t, s in sorted(new)
        ],
    )
    log = []
    for (t, s), v in sorted(additions.items()):
        log.append(
            dict(
                action="competing placement",
                word=s,
                owner=t,
                starts=v["starts"],
                clean=v["clean"],
                margin=v["margin"],
            )
        )
    for (r, w), (t, s) in sorted(removed.items()):
        if (t, s) not in new:
            raise ValueError("Missing new owner")
        log.append(
            dict(action="nested duplicate", word=w, owner=r, alternative=s, target=t)
        )
    if any(count > 1 for count in Counter(s for t, s in additions).values()):
        raise ValueError("Conflicting additions")
    return result, log
