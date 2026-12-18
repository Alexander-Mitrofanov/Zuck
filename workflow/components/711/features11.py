"""Direct evidence for alternative spacers within the same repeat family."""

from collections import defaultdict
from itertools import combinations
from polish91 import _pairs, _rc, _canon, _orientation


def dist(s, t):
    return sum(a != b for a, b in zip(s, t, strict=True))


def families(chosen):
    owners = defaultdict(set)
    for link in chosen["links"]:
        owners[link["spacer"]].add(link["repeat"])
    if sorted(owners) != sorted(chosen["spacer"]):
        raise ValueError("Unassigned or duplicate spacer")
    buckets = defaultdict(list)
    for s, rs in sorted(owners.items()):
        if s != _canon(s):
            raise ValueError("Noncanonical input")
        if len(rs) == 1 and 20 <= len(s) <= 64 and not s.strip("ACGT") and s != _rc(s):
            r = next(iter(rs))
            if len(r) >= 19 and not r.strip("ACGT") and r != _rc(r):
                buckets[r, len(s)].append(s)
    for (r, n), words in sorted(buckets.items()):
        if len(words) > 1024:
            continue
        edges = defaultdict(set)
        for s, t in combinations(words, 2):
            if min(dist(s, t), dist(s, _rc(t))) <= 5:
                edges[s].add(t)
                edges[t].add(s)
        seen = set()
        for s in sorted(edges):
            if s in seen:
                continue
            todo = [s]
            cluster = {s}
            while todo:
                added = edges[todo.pop()] - cluster
                todo.extend(added)
                cluster.update(added)
            seen.update(cluster)
            # Refuse chains, uncertain orientation and very large clouds.
            if len(cluster) > 12 or len(cluster) != len(edges[s]) + 1:
                continue
            aligned = [
                min((t, _rc(t)), key=lambda w: dist(s, w)) for t in sorted(cluster)
            ]
            if all(
                dist(a, b) <= 5 and dist(a, _rc(b)) > 5
                for a, b in combinations(aligned, 2)
            ):
                yield r, aligned


def windows(groups, reads):
    # Recover substitutions and partially spanning reads. The prefilter
    # accepts pairs containing a 13-mer of any original called spacer.
    seeds = defaultdict(set)
    K = 9
    for g, (_, words) in enumerate(groups):
        for w in words:
            for i in range(len(w) - K + 1):
                seeds[w[i : i + K]].add((g, i))
    result = [set() for _ in groups]
    if not groups:
        return result
    for fid, a, qa, b, qb in _pairs(reads):
        for seq, qual in ((a, qa), (b, qb)):
            for x, q in ((seq, qual), (_rc(seq), qual[::-1])):
                seen = set()
                for j in range(len(x) - K + 1):
                    for g, pos in seeds.get(x[j : j + K], ()):
                        i = j - pos
                        if (g, i) in seen:
                            continue
                        seen.add((g, i))
                        n = len(groups[g][1][0])
                        lo = max(0, -i)
                        hi = min(n, len(x) - i)
                        if hi - lo < 17:
                            continue
                        word = x[lo + i : hi + i]
                        if word.strip("ACGT"):
                            continue
                        repeat, words = groups[g]
                        if min(dist(word, w[lo:hi]) for w in words) > min(
                            3, (hi - lo) // 10
                        ):
                            continue
                        left = max(0, i)
                        right = min(len(x), i + n)
                        hooks = _orientation(x, left, right, repeat)
                        result[g].add((fid, i, lo, word, q[left:right], *hooks))
    return result


def describe(owner, words, observations):
    sites = [defaultdict(set) for _ in words[0]]
    qsites = defaultdict(list)
    full = defaultdict(list)
    for fid, i, lo, word, q, h1, h2 in sorted(observations):
        for j, c in enumerate(word, lo):
            sites[j][c].add(fid)
            qsites[j, c].append(ord(q[j - lo]) - 33)
        if len(word) == len(words[0]):
            full[word].append((fid, i, h1, h2))
    consensus = "".join(
        min(m, key=lambda c: (-len(m[c]), c)) if m else "N" for m in sites
    )
    summary = {}
    for word in sorted(set(words) | {consensus} | set(full)):
        obs = full[word]
        diff = [j for j, c in enumerate(word) if c != consensus[j]]
        summary[word] = dict(
            full=len({v[0] for v in obs}),
            offsets=len({v[1] for v in obs}),
            hooks=[len({v[0] for v in obs if v[k]}) for k in (2, 3)],
            both=[len({v[0] for v in obs if v[k] == 3}) for k in (2, 3)],
            diff=diff,
            support=[len(sites[j].get(word[j], ())) for j in diff],
            minq=min((min(qsites[j, word[j]], default=-1) for j in diff), default=-1),
        )
    counts = [{base: len(v) for base, v in m.items()} for m in sites]
    return dict(
        owner=owner,
        words=words,
        consensus=consensus,
        summary=summary,
        counts=counts,
        conflicts=sum(
            sum(map(len, m.values())) - len(set().union(*m.values())) for m in sites
        ),
        fragments=len({v[0] for v in observations}),
        orientations=[len({v[0] for v in observations if v[k]}) for k in (5, 6)],
    )


def inspect(chosen, reads):
    groups = list(families(chosen))
    return [
        describe(r, words, hits)
        for (r, words), hits in zip(groups, windows(groups, reads), strict=True)
    ]
