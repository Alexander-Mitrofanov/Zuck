"""Accelerated Rapid 1 feature calculation for the independent second package.

The variant, family and final extraction steps retain their original semantics.
Only vote accumulation and dense comparisons use the new exact algorithms.
"""

from collections import defaultdict, Counter
from segments15 import count, diff
from features15 import quality
from fastfeatures17 import (
    fragments,
    labels,
    index,
    placements,
    joins,
    terminal,
    similar,
)
from tallyfast import distinct as separate, tally as choose
from dense18 import contacts as context, paired_hit as paired, same_pair
from polish91 import _canon, _rc


def variant(s, t, d, obs):
    good = []
    bad = []
    conflict = set()
    seen = defaultdict(set)
    for x in obs:
        for i in d:
            if x.lo <= i < x.lo + len(x.text):
                seen[x.fid, i].add(x.base(i))
    for (f, j), bases in seen.items():
        if len(bases) > 1:
            conflict.add(f)
    for x in obs:
        if x.fid in conflict or not x.covers(d):
            continue
        if all(x.base(i) == s[i] for i in d):
            good.append(x)
        if all(x.base(i) == t[i] for i in d):
            bad.append(x)
    strong = [
        x for x in good if len(x.text) >= 17 and x.distance <= 1 and quality(x, d) >= 20
    ]
    plain = [x for x in good if x.distance == 0]
    shared, left, right = context(good, bad)
    return dict(
        support=count(good),
        ind=separate(good),
        strong=separate(strong),
        clean=separate(plain),
        opposed=count(bad),
        other=separate(bad),
        common=count([x for x in bad if x.text == t]),
        conflicts=len(conflict),
        mate=int(paired(good, d)),
        other_mate=int(paired(bad, d)),
        shared=shared,
        left=left,
        right=right,
        divergent=left + right,
        dual=int(left > 0 and right > 0),
        replicated=context(good, good)[0] // 2,
        nstrand=len({x.frag.rev for x in good}),
        nmate=len({x.frag.mate for x in good}),
        support_q=max((quality(x, d) for x in good), default=0),
        opposed_q=max((quality(x, d) for x in bad), default=0),
        shortest=min((len(x.text) for x in good), default=0),
        end=min(d[0], len(s) - d[-1] - 1),
    )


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
        pair_support=int(same_pair(full)),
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
