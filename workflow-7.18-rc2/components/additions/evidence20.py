"""Accelerated feature computation with an explicit, checked interface to the native stage."""

from collections import Counter, defaultdict
import io
import subprocess
from fastfeatures17 import fragments, joins, terminal
from polish91 import _canon

FIELDS = sorted(
    "fragments starts full intact exact unique no_error anchor separation full_q opposite flanks both_ends matching_arms pair_support "
    "mincov mean maxcov uncovered weak floor margin opposed tied quality weighted q_loss conflict total "
    "join terminal regular short consensus place size_support deviation fraction family r_pairs r_ends r_both r_diverse "
    "distance peers top proposed possible_deletion longer longer_normal mixtures".split()
    + [
        "rival_" + name
        for name in "exact intact margin weighted mincov starts unique place full consensus regular".split()
    ]
    + [
        "allele_" + name
        for name in "support ind strong clean opposed other common conflicts mate other_mate shared left right divergent dual replicated nstrand nmate support_q opposed_q shortest end".split()
    ]
)
CONVERT = [float if k in ("mean", "fraction") else int for k in FIELDS]


def packet(observations, margins, modes, proposals):
    buf = io.StringIO()
    buf.write(str(len(observations)) + "\n")
    for r, arms in sorted(observations.items()):
        n = sum(map(len, arms))
        if n > 40000:
            raise ValueError("Too many observed fragments")
        full, prefix, suffix = arms
        lengths = Counter(len(x.text) for x in full)
        modal = lengths.most_common(1)[0][0] if lengths else 0
        merged = joins(prefix, suffix)
        ends = terminal(r, arms, lengths)
        words = {x.text for x in full} | merged.keys() | ends.keys()
        proposal = proposals[r]
        values = [proposal[k] for k in ("pairs", "ends", "both", "diverse")]
        print(r, *modes, modal, *values, n, len(words), file=buf)
        for side, group in enumerate(arms):
            for f in group:
                margin = 0 if side else margins[r, f]
                buf.write(
                    f"{side} {f.fid} {f.mate} {int(f.rev)} {f.left} {f.right} {f.flank} {f.errors} {margin} {f.x} {f.q}\n"
                )
        for s in sorted(words):
            join = max((k for a, b, k in merged.get(s, ())), default=0)
            end = max((k for f, k in ends.get(s, ())), default=0)
            buf.write(f"{s} {join} {end}\n")
    return buf.getvalue().encode("ascii")


def compute(exe, observations, margins, modes, proposals):
    if not observations:
        return []
    buf = packet(observations, margins, modes, proposals)
    p = subprocess.run([exe], input=buf, capture_output=True)
    if p.returncode:
        raise ValueError(
            "Interval stage failed. " + p.stderr.decode("ascii", "replace")[-500:]
        )
    if not p.stdout:
        return []
    records = iter(p.stdout.decode("ascii").splitlines())
    if next(records).split("\t") != ["FIELDS", *FIELDS]:
        raise ValueError("Changed evidence schema")
    previous = ("", "")
    output = []
    for line in records:
        owner, s, t, *values = line.split("\t")
        if (owner, s) <= previous or owner not in observations:
            raise ValueError("Invalid candidate order or repeat")
        previous = owner, s
        row = {k: conv(x) for k, conv, x in zip(FIELDS, CONVERT, values, strict=True)}
        output.append(dict(word=_canon(s), owner=owner, peer=_canon(t), f=row))
    return output


def extract(exe, selected, lines, proposals):
    observations, margins = fragments(selected, selected, lines)
    counts = [Counter(), Counter()]
    for line in lines:
        ident, mate, seq, quality, *hits = line.split("\t")
        counts[int(mate) - 1][len(seq)] += 1
    modes = [d.most_common(1)[0][0] if d else 0 for d in counts]
    output = compute(exe, observations, margins, modes, proposals)
    possible = defaultdict(set)
    for row in output:
        possible[row["word"]].add(row["owner"])
    for row in output:
        row["f"]["owners"] = len(possible[row["word"]])
    return output


def intervals(exe, selected, lines, proposals, confidence):
    result = extract(exe, selected, lines, proposals)
    for row in result:
        owner = row["owner"]
        v = proposals[owner]
        row["f"].update(
            owner_score=confidence[owner],
            owner_letters=v["letters"],
            owner_ends=v["ends"] / max(1, v["words"]),
            owner_complete=v["both"] / max(1, v["words"]),
        )
    return result
