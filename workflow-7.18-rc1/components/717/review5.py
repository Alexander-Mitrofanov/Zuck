"""Reconcile primary R4 and R5 inventories and verify the evidence for restorations."""

import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zuck714r5 as module
from anchors3 import collect
from context14 import flanks
from evidence12 import queries
from stream11 import sha, subset
from zuck712 import check, inputs
from polish91 import _rc

FIELDS = "repeat original proposal action removed added".split()


def reconcile(r4, r5):
    a, b = r4["chosen"], r5["chosen"]
    check(a["repeat"] == b["repeat"] and a["spacer_map"] == r5["r4_map"], "R4 mismatch")
    old = set(a["spacer"])
    new = set(b["spacer"])
    prior = {(x["repeat"], x["spacer"]) for x in a["links"]}
    current = {(x["repeat"], x["spacer"]) for x in b["links"]}
    expected = dict(a["spacer_map"])
    rows = []
    for s, d in sorted(r5["decisions"].items()):
        if not d["accepted"]:
            continue
        v = r5["evidence"][s]
        t, r = v["proposal"], v["owner"]
        check(
            s in old - new and t in new - old and s not in expected,
            "Invalid substitution",
        )
        expected[s] = t
        rows.append(
            dict(
                repeat=r, original=s, proposal=t, action=d["reason"], removed=s, added=t
            )
        )
    for s, v in sorted(r5["minority"].items()):
        t, r = v["proposal"], v["owner"]
        check(
            expected.get(s) == t and (r, t) in prior & current,
            "Missing minority partner",
        )
        if v["restored"]:
            check(s in new - old, "Missing restoration")
            del expected[s]
            rows.append(
                dict(
                    repeat=r,
                    original=s,
                    proposal=t,
                    action="restore",
                    removed="",
                    added=s,
                )
            )
        else:
            check(s not in new, "Review-only type in primary")
    check(expected == b["spacer_map"], "Unexplained replacement")
    for what, words, pairs in [
        ("added", new - old, current - prior),
        ("removed", old - new, prior - current),
    ]:
        actual = [(v["repeat"], v[what]) for v in rows if v[what]]
        check(
            len(actual) == len(pairs)
            and set(actual) == pairs
            and {s for _, s in actual} == words,
            "Unexplained identity or link",
        )
    return rows


def confirm_restore(s, v, obs, frames):
    r = v["owner"]
    own = next(x for x in sorted(obs) if x[3] == s and (x[5] or x[6]))
    (j,) = v["diff"]
    (word,) = [
        t
        for t in (v["proposal"], _rc(v["proposal"]))
        if [i for i, c in enumerate(t) if s[i] != c] == [j]
    ]
    orig = flanks(s, r, own, frames, bool(own[6]))
    opposing = set()
    sides = set()
    for x in obs:
        f, _, lo, w, *_ = x
        if f == own[0] or not lo <= j < lo + len(w) or w[j - lo] != word[j]:
            continue
        for side, other in enumerate(flanks(s, r, x, frames, bool(own[6]))):
            a = orig[side]
            if len(a) != 12 or len(other) != 12 or (a + other).strip("ACGT"):
                continue
            d = sum(x != y for x, y in zip(a, other))
            if d <= 1:
                return False
            if d >= 4:
                opposing.add(f)
            if d >= 5:
                sides.add(side)
    return len(opposing) >= 2 and len(sides) == 2


def check_restorations(base, reads, entry):
    restored = {s: v for s, v in entry["minority"].items() if v["restored"]}
    if not restored:
        return 0
    _, by, frames, extra = collect(base, reads)
    for s, v in restored.items():
        check(
            confirm_restore(s, v, by[s] | extra[s], frames),
            "Restoration lacks support on unambiguous flanks. Retain R4 and review manually.",
        )
    return len(restored)


def load(path, number, policy, files):
    rec = json.loads((path / f"zuck714r{number}.json").read_bytes())
    check(
        rec["version"] == f"7.14-r{number}-research"
        and rec["sources"] == files
        and rec["policy"] == policy,
        "Caller drift",
    )
    required = set(
        "decisions.json repeats.fasta spacers.fasta links.tsv review_spacers.fasta review_repeats.fasta changes.tsv".split()
    )
    if number == 5:
        required.add("minority.tsv")
    check(
        rec["outputs"].keys() == required
        and all(sha(path / k) == rec["outputs"][k] for k in required),
        "Modified export",
    )
    obj = json.loads((path / "decisions.json").read_bytes())
    check(obj["policy"] == policy, "Policy mismatch")
    return rec, obj


def export(args):
    a, r4 = load(args.r4, 4, "overlap-r4", module.prior.sources())
    b, r5 = load(args.r5, 5, "independent-support-r5", module.sources())
    check(
        all(a[k] == b[k] for k in ("inputs", "baseline", "recruit", "recruited")),
        "Different inputs",
    )
    rows = reconcile(r4, r5)
    if any(v["restored"] for v in r5["minority"].values()):
        check(
            args.result711 and args.input_files and args.recruit79,
            "Restoration requires --result711, --input-files and --recruit79",
        )
        _, base, h = inputs(args.result711, args.input_files)
        check(
            h == b["baseline"] and sha(args.recruit79) == b["recruit"], "Wrong baseline"
        )
        reads = subset(args.recruit79, args.input_files, queries(base), None)
        check_restorations(base, reads, r5)
        check(inputs(args.result711, args.input_files)[2] == h, "Inputs changed")
    with args.dest.open("x", encoding="ascii", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("r4", "r5", "dest"):
        p.add_argument(name, type=Path)
    p.add_argument("--input-files", type=Path, nargs=2)
    for name in ("result711", "recruit79"):
        p.add_argument("--" + name, type=Path)
    print(export(p.parse_args()))
