"""Research correction and minority review after frozen R4."""

import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
UPSTREAM = HERE if (HERE / "zuck714r4.py").is_file() else HERE.parent / "zuck714r3"
sys.path.insert(0, str(UPSTREAM))
import zuck714r4 as prior
from stream11 import sha, subset
from evidence12 import queries
from zuck712 import inputs, check
from final5 import correct


def sources():
    files = prior.sources()
    for k in (
        "zuck714r5.py",
        "policy5.py",
        "final5.py",
        "evidence5.py",
        "placement5.py",
        "geometry5.py",
        "neighbors5.py",
    ):
        mod = sys.modules[__name__] if k == "zuck714r5.py" else sys.modules[k[:-3]]
        files[k] = sha(HERE / k)
        check(sha(mod.__file__) == files[k], "Wrong loaded module " + k)
    return files


def run(result, mates, exe, output):
    pins = sources()
    prev, base, h = inputs(result, mates)
    check(not output.exists(), "Use a new output directory")
    reads = subset(exe, mates, queries(base), None)
    changes = correct(base, reads)
    chosen = changes["chosen"]
    check(
        (prev, base, h) == inputs(result, mates) and sources() == pins,
        "Input or software changed",
    )
    output.mkdir(parents=True, exist_ok=False)
    for k in ("repeat", "spacer"):
        for prefix, seqs in (("", chosen[k]), ("review_", sorted(chosen[k + "_map"]))):
            with (output / (prefix + k + "s.fasta")).open("x") as out:
                for i, s in enumerate(seqs, 1):
                    print(f">z714r5_{prefix}{k}_{i}", s, sep="\n", file=out)
    with (output / "links.tsv").open("x", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=["repeat", "spacer", "repeat_primary"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(chosen["links"])
    for name, rows, keys in [
        (
            "changes",
            changes["decisions"],
            [
                "proposal",
                "owner",
                "accepted",
                "reason",
                "span",
                "starts",
                "shared",
                "rest",
                "edge_at",
                "bridge_at",
                "conflicts",
                "mixed",
                "total",
            ],
        ),
        (
            "minority",
            changes["minority"],
            [
                "proposal",
                "owner",
                "reason",
                "restored",
                "original",
                "alt",
                "intact",
                "shared",
                "divergent",
                "original_quality",
                "mixed",
                "total",
            ],
        ),
    ]:
        with (output / (name + ".tsv")).open("x", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "original",
                    *("original_support" if k == "original" else k for k in keys),
                ]
            )
            for s, row in sorted(rows.items()):
                vals = dict(changes["evidence"].get(s, {}), **row)
                writer.writerow([s, *[vals[k] for k in keys]])
    with (output / "decisions.json").open("x") as out:
        json.dump(changes, out, sort_keys=True, allow_nan=False)
    receipt = dict(
        version="7.14-r5-research",
        policy=changes["policy"],
        inputs=prev["inputs"],
        baseline=h,
        recruit=sha(exe),
        recruited=len(reads),
        sources=pins,
        outputs={p.name: sha(p) for p in output.iterdir()},
    )
    with (output / "zuck714r5.json").open("x") as out:
        json.dump(receipt, out, sort_keys=True, allow_nan=False)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("result711", "recruit79", "output"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--input-files", type=Path, nargs=2, required=True)
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.result711, args.input_files, args.recruit79, args.output),
            sort_keys=True,
        )
    )
