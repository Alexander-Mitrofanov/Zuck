"""Secondary read evidence for gap errors and words crossing a read boundary."""

from collections import Counter, defaultdict
from polish91 import _canon, _rc
from segments15 import segment, separate, locate, neighbor, LOW, HIGH, count, diff
from features15 import level, adjacent, consensus


def length_context(reads):
    """Infer a dominant length separately for each mate. Abstain on mixed protocols."""
    modes = []
    for i in [1, 3]:
        freq = Counter(len(x[i]) for x in reads)
        if not freq:
            modes.append(None)
            continue
        n, y = max(freq.items(), key=lambda z: (z[1], z[0]))
        modes.append(n if y >= 0.70 * sum(freq.values()) and n >= 75 else None)
    return modes


def evidence(reads, chosen, raw):
    sizes, full, prefix, suffix = segment(chosen, reads)
    current = set(chosen["spacer"])
    known = {q["seq"] for q in raw}
    mode = length_context(reads)
    presence = defaultdict(list)
    candidates = []
    seed = defaultdict(set)
    for s in current:
        for w in (s, _rc(s)):
            for j in range(len(w) - 10):
                seed[w[j : j + 11]].add(w)
    for r, family in sorted(sizes.items()):
        if (
            r not in chosen["repeat"]
            or len(family) < 3
            or len(family) > 1024
            or len(full[r]) > 15000
        ):
            continue
        support = defaultdict(lambda: defaultdict(set))
        for x in full[r]:
            center = mode[x.mate]
            size = len(x.x)
            kind = (
                "usual"
                if size == center
                else "short"
                if center == size + 1
                else "other"
            )
            support[_canon(x.text)][kind].add(x.fid)
        for word, z in support.items():
            presence[word].append(
                dict(
                    owner=r,
                    usual=len(z["usual"]),
                    short=len(z["short"]),
                    other=len(z["other"]),
                )
            )
        lengths = Counter(map(len, family))
        allowed = set(
            range(max(LOW, min(lengths) - 1), min(HIGH, max(lengths) + 1) + 1)
        )
        proposals = defaultdict(Counter)
        arms = full[r], prefix[r], suffix[r]
        if len(arms[1]) + len(arms[2]) > 20000:
            continue
        # A complete observation with only 3–7 bases of the second repeat.
        for direction, pieces in enumerate(arms[1:]):
            for x in pieces:
                seq = x.text
                if x.flank < 12 or x.errors > 1 or seq.strip("ACGT"):
                    continue
                for n in range(3, 8):
                    if len(seq) - n not in allowed:
                        continue
                    if direction == 0 and seq[-n:] == r[:n]:
                        s = seq[:-n]
                    elif direction == 1 and seq[:n] == r[-n:]:
                        s = seq[n:]
                    else:
                        continue
                    proposals[s]["cut"] = max(n, proposals[s]["cut"])
                    proposals[s]["nhooks"] += 1
        # Shorter overlaps, all exact, subject to independent vote checks below.
        right = defaultdict(list)
        for y in arms[2]:
            if (
                12 <= len(y.text) < HIGH
                and y.flank >= 13
                and y.errors <= 1
                and not y.text.strip("ACGT")
            ):
                for h in range(9, min(16, len(y.text))):
                    if len(right[y.text[:h]]) < 48:
                        right[y.text[:h]].append(y)
        for x in arms[1]:
            if not (
                12 <= len(x.text) < HIGH
                and x.flank >= 13
                and x.errors <= 1
                and not x.text.strip("ACGT")
            ):
                continue
            for h in range(9, min(16, len(x.text))):
                for y in right.get(x.text[-h:], ()):
                    if x.fid == y.fid or len(x.text) + len(y.text) - h not in allowed:
                        continue
                    s = x.text + y.text[h:]
                    proposals[s]["join"] = max(h, proposals[s]["join"])
        if len(proposals) > 10000:
            continue
        seen = {}
        for s in list(sorted(proposals)):
            if _canon(s) in current or _canon(s) in known:
                continue
            obs = seen[s] = locate(s, r, arms)
            if len(obs) < 2:
                continue
            w = consensus(s, obs)
            if w and w != s and diff(w, s) <= 2:
                proposals[w]["consensus"] = 1
        for s in sorted(proposals):
            u = _canon(s)
            if (
                u in current
                or u in known
                or _rc(u) == u
                or any(b * 9 in s for b in "ACGT")
            ):
                continue
            obs = seen[s] if s in seen else locate(s, r, arms)
            if not obs or separate(obs) < 2:
                continue
            cols = level(s, obs)
            if cols["gap"]:
                continue
            matches = neighbor(s, family)
            direct = [o for o in obs if o.text == s]
            d, t, _ = matches[0] if matches else (9, "", [])
            p = proposals[s]
            candidates.append(
                dict(
                    seq=u,
                    owner=r,
                    oriented=s,
                    cut=p["cut"],
                    nhooks=p["nhooks"],
                    join=p["join"],
                    consensus=p["consensus"],
                    close=int(adjacent(s, seed)),
                    length=lengths[len(s)],
                    d=d,
                    parent=_canon(t),
                    starts=separate(obs),
                    span=count(obs),
                    distinct=separate(direct),
                    exact=separate([o for o in obs if o.distance == 0]),
                    normal=separate(
                        [o for o in direct if len(o.frag.x) == mode[o.frag.mate]]
                    ),
                    **cols,
                )
            )
    unique = Counter(v["seq"] for v in candidates)
    return dict(
        presence={s: rows[0] for s, rows in presence.items() if len(rows) == 1},
        candidates=[v for v in candidates if unique[v["seq"]] == 1],
        mode=mode,
    )


def gap_pairs(links):
    """One deletion anywhere within the word, same owner and no ambiguous association."""
    by = defaultdict(set)
    for e in links:
        by[e["spacer"]].add(e["repeat"])
    rows = {
        s: next(iter(v))
        for s, v in by.items()
        if len(v) == 1 and not s.strip("ACGT") and LOW <= len(s) <= HIGH
    }
    pairs = defaultdict(set)
    for s, r in sorted(rows.items()):
        for i in range(len(s)):
            t = _canon(s[:i] + s[i + 1 :])
            if rows.get(t) == r:
                pairs[t].add(s)
    return {s: next(iter(v)) for s, v in pairs.items() if len(v) == 1}
