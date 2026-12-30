"""Exploratory repeat-boundary review on a finished 7.12 run. Never overwrites primary results."""

import argparse
import csv
import json
from pathlib import Path
from evidence12 import owners
from fork12 import splits
from stream11 import sha


def review(c):
    moves = splits(c)
    own = owners(c)
    if set(moves) & {t for r, t in moves.values()}:
        raise ValueError("Chained boundary")
    links = sorted(
        {moves.get(v["spacer"], (v["repeat"], v["spacer"])) for v in c["links"]}
    )
    ss = sorted({t for r, t in links})
    if set(ss) != {moves.get(s, ("", s))[1] for s in c["spacer"]}:
        raise ValueError("Review mismatch")
    rows = [
        dict(
            original=s,
            original_owner=next(iter(own[s])),
            proposal=t,
            owner=r,
            trim=len(s) - len(t),
            already_emitted=int(t in own),
        )
        for s, (r, t) in sorted(moves.items())
    ]
    return dict(
        spacer=ss,
        links=[
            dict(repeat=r, spacer=t, repeat_primary=int(r in c["repeat"]))
            for r, t in links
        ],
        proposals=rows,
    )


def run(root, output):
    receipt = root / "zuck712.json"
    manifest = json.loads(receipt.read_bytes())
    ledger = root / "decisions.json"
    if (
        manifest["version"] != "7.12-research"
        or sha(ledger) != manifest["outputs"]["decisions.json"]
    ):
        raise ValueError("Expected unmodified 7.12 result")
    original = json.loads(ledger.read_bytes())["chosen"]
    result = review(original)
    if output.exists():
        raise ValueError("Use a new directory")
    output.mkdir(parents=True)
    with (output / "hypothesis_spacers.fasta").open("x") as f:
        for i, s in enumerate(result["spacer"], 1):
            print(f">hypothesis_{i}", s, sep="\n", file=f)
    for k, names in [
        ("links", "repeat spacer repeat_primary"),
        ("proposals", "original original_owner proposal owner trim already_emitted"),
    ]:
        with (output / (k + ".tsv")).open("x", newline="") as f:
            w = csv.DictWriter(
                f, fieldnames=names.split(), delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            w.writerows(result[k])
    note = dict(
        exploratory=True,
        upstream=sha(receipt),
        policy=manifest["policy"],
        proposals=len(result["proposals"]),
        files={p.name: sha(p) for p in output.iterdir()},
        sources={
            k: sha(Path(__file__).parent / k)
            for k in (
                "review12.py",
                "fork12.py",
                "polish91.py",
                "evidence12.py",
                "stream11.py",
            )
        },
    )
    with (output / "review.json").open("x") as f:
        json.dump(note, f, sort_keys=True)
    return note


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("result712", type=Path)
    p.add_argument("review_directory", type=Path)
    args = p.parse_args()
    print(json.dumps(run(args.result712, args.review_directory)))
