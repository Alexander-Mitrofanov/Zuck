"""Competing repeat lengths, estimated from independent spacer contexts.

This candidate is separate from the confirmed caller. Inputs are its inventory and
the recruited pair stream. All alignments and lengths are in the repeat's frame.
"""

from collections import Counter, defaultdict
from math import log2
from evidence12 import hits, targets
from polish91 import _pairs, _canon, _rc


def unique_frame(s, group):
    # A full read takes precedence over a partial observation. A tie is unresolved.
    votes = defaultdict(set)
    for fid, offset, lo, text, qualities, f, r in group:
        if bool(f) == bool(r) or len(text) < 15:
            continue
        votes[2 if text == s else int(text == s[lo : lo + len(text)])].add(
            (fid, bool(f))
        )
    if not votes:
        return None
    grade = max(votes)
    pos = {q for q, d in votes[grade] if d}
    neg = {q for q, d in votes[grade] if not d}
    if not pos and not neg or min(len(pos), len(neg)) * 3 >= max(len(pos), len(neg)):
        return None
    return dict(
        word=s if len(pos) > len(neg) else _rc(s),
        grade=grade,
        witnesses=max(len(pos), len(neg)),
        contrary=min(len(pos), len(neg)),
    )


def collapse(rows):
    # Collapse near duplicates before counting branches. Use one representative
    # per connected component, with strong evidence first.
    bylen = defaultdict(list)
    for s, x in rows.items():
        bylen[len(s)].append(s)
    groups = {}
    for n, words in bylen.items():
        entries = sorted(
            words, key=lambda s: (-rows[s]["grade"], -rows[s]["witnesses"], s)
        )
        parent = {s: s for s in entries}
        rank = {s: i for i, s in enumerate(entries)}

        def root(v):
            while parent[v] != v:
                parent[v] = parent[parent[v]]
                v = parent[v]
            return v

        index = defaultdict(list)
        for s in entries:
            x = rows[s]["word"]
            # With at most two differences one of three chunks must be unchanged.
            seen = set()
            for j in range(3):
                label = j, x[j * n // 3 : (j + 1) * n // 3]
                if len(index[label]) > 512:
                    return {}
                for other in index[label]:
                    if other in seen:
                        continue
                    seen.add(other)
                    if sum(a != b for a, b in zip(x, rows[other]["word"])) <= 2:
                        a, b = sorted((root(s), root(other)), key=rank.get)
                        parent[b] = a
                index[label].append(s)
        for s in words:
            groups[s] = root(s)
    return groups


def leading(r, rows):
    component = collapse(rows)
    independent = sorted(set(component.values()))
    total = len(independent)
    if total < 7:
        return []
    freq = Counter({b: 8 for b in "ACGT"})
    for key in independent:
        w = rows[key]["word"]
        freq.update(w[6:-6])
    raw = {b: log2(sum(freq.values()) / n) for b, n in freq.items()}
    models = []
    for gap in range(1, min(16, 54 - len(r)) + 1):
        for head in range(gap + 1):
            tail = gap - head
            grouped = defaultdict(list)
            for s in independent:
                w = rows[s]["word"]
                if len(w) - gap < 20:
                    continue
                tag = w[len(w) - tail :] + r + w[:head]
                grouped[tag].append(s)
            gain = 0.0
            moved = 0
            branches = []
            for tag, group in sorted(grouped.items()):
                n = len(group)
                if n < 3 or tag == _rc(tag) or any(b * 7 in tag for b in "ACGT"):
                    continue
                fixed = tag[:tail] + tag[tail + len(r) :]
                bits = sum(raw[b] for b in fixed)
                saving = n * (bits + log2(n / total)) - 2 * gap - log2(total) * 0.5 - 2
                if saving <= 0:
                    continue
                gain += saving
                moved += n
                branches.append(
                    dict(tag=tag, owner=_canon(tag), n=n, bits=round(saving, 5))
                )
            if not moved:
                continue
            if moved < total:
                gain += (total - moved) * log2((total - moved) / total)
            if gain <= 0:
                continue
            models.append(
                dict(
                    score=round(gain, 5),
                    head=head,
                    tail=tail,
                    moved=moved,
                    total=total,
                    gap=gap,
                    branches=branches,
                )
            )
    return sorted(models, key=lambda v: (-v["score"], v["gap"], v["head"]))[:6]


def support(words, reads):
    # Do new flanks occur together around a single observed repeat? Count both
    # independent pairs and distinct bases beyond that putative repeat.
    index = defaultdict(list)
    for t in sorted(words):
        for u in (t, _rc(t)):
            index[u[:12]].append((u, t))
    by = defaultdict(set)
    context = defaultdict(set)
    used = set()
    if words:
        for fid, first, q1, second, q2 in _pairs(reads):
            if fid in used:
                continue
            used.add(fid)
            for x in (first, second):
                for i in range(len(x) - 11):
                    for u, t in index.get(x[i : i + 12], ()):
                        if not x.startswith(u, i):
                            continue
                        by[t].add(fid)
                        j = i + len(t)
                        if i >= 9 and j + 9 <= len(x):
                            context[t].add(_canon(x[i - 9 : j + 9]))
    return {t: dict(pairs=len(by[t]), contexts=len(context[t])) for t in words}


def prepare(chosen, reads):
    allrows = defaultdict(dict)
    counts = Counter(x["repeat"] for x in chosen["links"])
    words = [
        (s, r) for s, r in targets(chosen) if 7 <= counts[r] <= 1200 and len(r) < 54
    ]
    lookup = hits(words, reads)
    for s, r in words:
        q = unique_frame(s, lookup.get(s, ()))
        if q:
            allrows[r][s] = q
    families = {}
    longer = set()
    for r, rows in sorted(allrows.items()):
        models = leading(r, rows)
        if models:
            families[r] = dict(rows=rows, models=models, family=counts[r])
            longer.update(b["owner"] for v in models for b in v["branches"])
    return dict(families=families, support=support(longer, reads))


def proposals(
    chosen,
    data,
    *,
    minimum=12,
    purity=0.75,
    contexts=2,
    replication=2,
    minimum_branch=3,
    known=False,
    primary=False,
    model_choice=False,
    exact=False,
    short=1,
    allow_single=True,
):
    primary_repeats = set(chosen["repeat"])
    owners = defaultdict(set)
    for x in chosen["links"]:
        owners[x["spacer"]].add(x["repeat"])
    pool = []
    for r, f in sorted(data["families"].items()):
        if primary and r not in primary_repeats:
            continue
        for model in f["models"] if model_choice else f["models"][:1]:
            if model["score"] < minimum or model["gap"] < short:
                continue
            branches = {}
            for b in model["branches"]:
                t = b["owner"]
                count = data["support"][t]
                if (
                    b["n"] >= minimum_branch
                    and count["pairs"] >= replication
                    and count["contexts"] >= contexts
                    and (not known or t in primary_repeats)
                ):
                    branches[b["tag"]] = b
            if (
                sum(b["n"] for b in branches.values()) < purity * model["total"]
                or not branches
                or (not allow_single and len(branches) < 2)
            ):
                continue
            a, b = model["head"], model["tail"]
            for original, v in sorted(f["rows"].items()):
                if exact and v["grade"] != 2:
                    continue
                w = v["word"]
                if len(w) - a - b < 20:
                    continue
                tag = w[len(w) - b :] + r + w[:a]
                if tag not in branches:
                    continue
                dst = _canon(w[a : len(w) - b])
                t = _canon(tag)
                if (
                    owners[original] != {r}
                    or owners.get(dst, set()) - {t}
                    or _rc(dst) == dst
                ):
                    continue
                pool.append(
                    dict(
                        original=original,
                        prior=r,
                        proposal=dst,
                        owner=t,
                        width=model["gap"],
                        head=a,
                        tail=b,
                        score=model["score"],
                        total=model["total"],
                        moved=model["moved"],
                        n=branches[tag]["n"],
                        pairs=data["support"][t]["pairs"],
                        contexts=data["support"][t]["contexts"],
                        strand=v["grade"],
                        known=int(t in primary_repeats),
                        merge=int(dst in owners),
                    )
                )
            break
    # Never perform both parts of a chain in the same pass, or make conflicting assignments.
    dest = defaultdict(set)
    disallowed = set()
    for p in pool:
        dest[p["proposal"]].add(p["owner"])
        disallowed.add(p["original"])
    return [
        p
        for p in pool
        if len(dest[p["proposal"]]) == 1 and p["proposal"] not in disallowed
    ]


def apply(chosen, edits, retain=False):
    if not edits:
        return chosen
    links = {(x["repeat"], x["spacer"]) for x in chosen["links"]}
    reps = set(chosen["repeat"])
    before = {r for r, s in links}
    for e in edits:
        key = e["prior"], e["original"]
        if key not in links:
            raise ValueError("Missing original association")
        if not retain:
            links.remove(key)
        links.add((e["owner"], e["proposal"]))
        reps.add(e["owner"])
    reps -= before - {r for r, s in links}
    return dict(
        repeat=sorted(reps),
        spacer=sorted({s for r, s in links}),
        links=[
            dict(repeat=r, spacer=s, repeat_primary=int(r in reps))
            for r, s in sorted(links)
        ],
    )
