"""Interval candidates and evidence for the experimental two-pass Zuck route.

Only the observed ends, the immediately inferred repeat list and quality
strings enter this module. Distinct fingerprints count once at each site.
"""

from collections import defaultdict, Counter
from itertools import chain
from segments15 import Piece, locate, count, separate, diff
from features15 import variant
from polish91 import _canon, _rc


def fragments(owners, selected, lines):
    primary = set(selected)
    obs = defaultdict(lambda: [[], [], []])
    margins = {}
    for line in lines:
        ident, mate, seq, quality, *hits = line.split("\t")
        sides = defaultdict(list)
        for hit in hits:
            h, pos, err = map(int, hit.split(","))
            r = owners[h // 2]
            if r not in primary:
                continue
            rev = bool(h % 2)
            a = len(seq) - pos - len(r) if rev else pos
            b = a + len(r)
            width = min(len(seq), b) - max(a, 0)
            if width < 8 or err * 9 > width:
                raise ValueError("Invalid local hit")
            sides[rev].append((r, a, b, width, err))
        for rev, keys in sides.items():
            x, q = (_rc(seq), quality[::-1]) if rev else (seq, quality)
            common = (int(ident), int(mate) - 1, rev, x, q)
            proposals = []
            for r, i, j, w, e in keys:
                for t, k, last, width, n in keys:
                    if t != r or not 20 <= k - j <= 54 or "N" in x[j:k]:
                        continue
                    proposals.append(
                        (
                            w + width - 4 * (e + n),
                            i,
                            j,
                            k,
                            last,
                            r,
                            min(w, width),
                            e + n,
                        )
                    )
            assigned = set()
            for score, i, j, k, last, r, w, e in proposals:
                alternatives = [
                    z[0]
                    for z in proposals
                    if (i, j, k, last, r) != z[1:6]
                    and min(j, z[2]) - max(i, z[1]) >= 8
                    and min(last, z[4]) - max(k, z[3]) >= 8
                ]
                assigned.add((r, j, 1))
                assigned.add((r, k, 2))
                advantage = score - max(alternatives) if alternatives else 100
                if advantage < 0:
                    continue
                piece = Piece(*common, j, k, w, e)
                obs[r][0].append(piece)
                margins[(r, piece)] = advantage
            for r, i, j, w, e in keys:
                if any(
                    v - 4 * d > w - 4 * e and min(b, j) - max(a, i) >= 8
                    for t, a, b, v, d in keys
                    if t != r
                ):
                    continue
                if 10 <= len(x) - j <= 61 and (r, j, 1) not in assigned:
                    obs[r][1].append(Piece(*common, j, len(x), w, e))
                if 10 <= i <= 61 and (r, i, 2) not in assigned:
                    obs[r][2].append(Piece(*common, 0, i, w, e))
    return obs, margins


def labels(s, side):
    if side == 0:
        n = len(s)
        for p in (0, n // 3, 2 * n // 3, n - 5):
            yield n, p, s[p : p + 5]
    else:
        t = s if side == 1 else s[::-1]
        for p in range(0, min(20, len(t) - 4), 5):
            yield p, t[p : p + 5]


def index(arms):
    by = []
    for i, parts in enumerate(arms):
        d = defaultdict(list)
        for frag in parts:
            for tag in labels(frag.text, i):
                d[tag].append(frag)
        by.append(d)
    return by


def placements(s, r, by):
    # Keep all compatible partial placements with a common end seed.
    partial = [
        dict.fromkeys(f for tag in labels(s, i) for f in d.get(tag, ()))
        for i, d in enumerate(by)
    ]
    return locate(s, r, partial)


def joins(prefix, suffix):
    # Proper overlaps only. Joining pieces from a single pair is not replication.
    last = defaultdict(list)
    for y in suffix:
        if y.flank < 12 or y.errors > 2 or len(y.text) >= 54 or "N" in y.text:
            continue
        last[y.text[:11]].append(y)
    merged = defaultdict(set)
    for x in prefix:
        u = x.text
        if x.flank < 12 or x.errors > 2 or len(u) >= 54 or "N" in u:
            continue
        for start in range(1, len(u) - 10):
            for y in last.get(u[start : start + 11], []):
                if y.fid == x.fid:
                    continue
                v = y.text
                n = start + len(v)
                if 20 <= n <= 54 and n > len(u) and u[start:] == v[: len(u) - start]:
                    merged[u[:start] + v].add((x.fid, y.fid, len(u) - start))
        if len(merged) > 5000:
            raise ValueError("Join bound exceeded")
    return merged


def terminal(repeat, arms, freq):
    # Candidate with a short piece of the opposite repeat still visible.
    extra = defaultdict(set)
    for side in [1, 2]:
        for x in arms[side]:
            if x.flank < 11 or x.errors > 2 or "N" in x.text:
                continue
            for w in range(3, 8):
                n = len(x.text) - w
                if not 20 <= n <= 54 or freq.get(n, 0) == 0:
                    continue
                if side == 1 and x.text.endswith(repeat[:w]):
                    extra[x.text[:-w]].add((x.fid, w))
                if side == 2 and x.text.startswith(repeat[-w:]):
                    extra[x.text[w:]].add((x.fid, w))
    return extra


def choose(s, obs):
    votes = [{} for c in s]
    for v in obs:
        for i, b in enumerate(v.text, v.lo):
            q = ord(v.qual[i - v.lo]) - 33
            last = votes[i].get(v.fid)
            if last is None:
                votes[i][v.fid] = (b, q)
            elif last[0] != b:
                votes[i][v.fid] = ("?", 0)
            elif last[1] < q:
                votes[i][v.fid] = (b, q)
    cov = []
    margins = []
    weighted = []
    net = []
    top = []
    em = []
    disagreements = 0
    for b, col in zip(s, votes):
        values = Counter()
        weight = Counter()
        for w, q in col.values():
            if w == "?":
                disagreements += 1
                continue
            values[w] += 1
            weight[w] += max(1, min(30, q))
        others = max([v for w, v in values.items() if w != b], default=0)
        c = values[b]
        cov.append(c)
        margins.append(c - others)
        net.append(sum(values.values()))
        best = weight.most_common(2)
        top.append(
            best[0][0] if best and (len(best) == 1 or best[0][1] > best[1][1]) else b
        )
        weighted.append(
            weight[b] - max([v for w, v in weight.items() if w != b], default=0)
        )
        em.append(min((q for w, q in col.values() if w == b), default=0))
    return "".join(top), dict(
        mincov=min(cov),
        mean=sum(cov) / len(cov),
        maxcov=max(cov),
        uncovered=cov.count(0),
        weak=sum(w <= 1 for w in cov),
        floor=min(net),
        margin=min(margins),
        opposed=sum(w < 0 for w in margins),
        tied=margins.count(0),
        quality=min(em),
        weighted=min(weighted),
        q_loss=sum(w < 0 for w in weighted),
        conflict=disagreements,
        total=max(net),
    )


def similar(s, idx):
    # Each candidate and its putative rival are in the same repeat frame.
    same = set(chain.from_iterable(idx.get(tag, ()) for tag in labels(s, 0)))
    for t in sorted(same - {s}):
        d = [i for i in range(len(s)) if s[i] != t[i]]
        if 1 <= len(d) <= 4:
            yield t, d


def fullstats(s, obs, r, margins):
    full = [x for x in obs if x.text == s]
    direct = [x for x in full if x.direct]
    return dict(
        fragments=count(obs),
        starts=separate(obs),
        full=count(full),
        intact=separate(direct),
        exact=separate([x for x in obs if not x.distance]),
        unique=separate([x for x in direct if margins[r, x.frag] >= 2]),
        no_error=separate([x for x in direct if not x.frag.errors]),
        anchor=max((x.frag.flank for x in direct), default=0),
        separation=max((min(12, margins[r, x.frag]) for x in direct), default=-1),
        full_q=max((min(map(ord, x.qual)) - 33 for x in full), default=0),
        opposite=int(len({x.frag.rev for x in full}) > 1),
        flanks=int(len({x.frag.mate for x in full}) > 1),
        both_ends=separate(
            [x for x in direct if x.frag.flank >= 13 and not x.frag.errors]
        ),
        matching_arms=count([x for x in obs if not x.direct and not x.distance]),
        pair_support=int(
            any(
                x.fid == y.fid and x.frag.mate != y.frag.mate
                for x in full
                for y in full
            )
        ),
    )


def family(r, arms, repeat, margins, modes):
    full, prefix, suffix = arms
    if sum(map(len, arms)) > 40000:
        raise ValueError("Too many observed fragments")
    lengths = Counter(len(x.text) for x in full)
    modal = lengths.most_common(1)[0][0] if lengths else 0
    direct = Counter(x.text for x in full)
    joins_seen = joins(prefix, suffix)
    ends = terminal(r, arms, lengths)
    words = set(direct) | set(joins_seen) | set(ends)
    by = index(arms)
    new = set()
    support = {}

    def compute(s):
        if not s or _rc(s) == s or any(b * 9 in s for b in "ACGT"):
            return
        obs = placements(s, r, by)
        if not obs:
            return
        best, v = choose(s, obs)
        if best != s and diff(best, s) <= 3:
            new.add(best)
        q = fullstats(s, obs, r, margins)
        full = [x for x in obs if x.text == s]
        normal = count([x for x in full if len(x.frag.x) == modes[x.frag.mate]])
        first = dict(
            q,
            **v,
            join=max((k for a, b, k in joins_seen.get(s, ())), default=0),
            terminal=max((w for a, w in ends.get(s, ())), default=0),
            regular=normal,
            short=count([x for x in full if len(x.frag.x) + 1 == modes[x.frag.mate]]),
            consensus=diff(best, s),
            place=int(s in direct),
            size_support=lengths[len(s)],
            deviation=abs(len(s) - modal) if modal else 0,
            fraction=lengths[len(s)] / max(1, len(full_anchors)),
            family=len(direct),
            r_pairs=repeat["pairs"],
            r_ends=repeat["ends"],
            r_both=repeat["both"],
            r_diverse=repeat["diverse"],
        )
        # Keep supported terminal candidates. Suppress unsupported arms before
        # computing neighborhood evidence and fitting the candidate model.
        if not q["intact"] and q["starts"] < 2 and first["terminal"] < 5:
            return
        support[s] = (obs, first)

    full_anchors = full
    for s in sorted(words):
        compute(s)
    for s in sorted(new - words):
        compute(s)
    if len(support) > 15000:
        raise ValueError("Candidate count")
    idx = defaultdict(set)
    for s in support:
        for tag in labels(s, 0):
            idx[tag].add(s)
    shorter = defaultdict(set)
    for s in support:
        for j in range(len(s)):
            sub = s[:j] + s[j + 1 :]
            if sub in support:
                shorter[sub].add(s)
    mixed = set()
    results = []
    for s, (obs, stats) in sorted(support.items()):
        rivals = list(similar(s, idx))

        def rank(t):
            q = support[t][1]
            return (
                q["margin"],
                q["mincov"],
                q["exact"],
                q["intact"],
                q["unique"],
                q["weighted"],
                q["starts"],
            )

        peer, edits = max(
            rivals,
            key=lambda item: (rank(item[0]), -len(item[1]), item[0]),
            default=("", []),
        )
        others = support[peer][1] if peer else {}
        if edits:
            evidence = variant(s, peer, edits, obs)
        else:
            evidence = {
                k: 0
                for k in "support ind strong clean opposed other common conflicts mate other_mate shared left right divergent dual replicated nstrand nmate support_q opposed_q shortest end".split()
            }
        if edits and min(evidence["ind"], evidence["other"]) >= 2:
            mixed.add(min(s, peer))
        f = dict(
            stats,
            **{
                "rival_" + k: others.get(k, 0)
                for k in (
                    "exact",
                    "intact",
                    "margin",
                    "weighted",
                    "mincov",
                    "starts",
                    "unique",
                    "place",
                    "full",
                    "consensus",
                    "regular",
                )
            },
        )
        f.update({"allele_" + k: a for k, a in evidence.items()})
        f.update(
            distance=len(edits) or 9,
            peers=len(rivals),
            top=int(not peer or rank(s) > rank(peer)),
            proposed=int(s in new),
            possible_deletion=int(s in shorter),
            longer=max((support[u][1]["intact"] for u in shorter[s]), default=0),
            longer_normal=max(
                (support[u][1]["regular"] for u in shorter[s]), default=0
            ),
        )
        results.append(dict(word=_canon(s), owner=r, peer=_canon(peer), f=f))
    for row in results:
        row["f"]["mixtures"] = len(mixed)
    return results


def extract(owners, selected, lines, proposals):
    observations, margins = fragments(owners, selected, lines)
    counts = [Counter(), Counter()]
    for lns in lines:
        ident, mate, seq, quality, *hits = lns.split("\t")
        counts[int(mate) - 1][len(seq)] += 1
    modes = [d.most_common(1)[0][0] if d else 0 for d in counts]
    output = []
    for r, arms in sorted(observations.items()):
        output.extend(family(r, arms, proposals[r], margins, modes))
    possible = defaultdict(set)
    for row in output:
        possible[row["word"]].add(row["owner"])
    for row in output:
        row["f"]["owners"] = len(possible[row["word"]])
    return output
