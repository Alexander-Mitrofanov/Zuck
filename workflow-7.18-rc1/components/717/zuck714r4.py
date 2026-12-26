"""Research correction for Zuck 7.11 outputs with overlap arbitration."""

import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import zuck714r3 as prior
from stream11 import sha, subset
from evidence12 import queries
from zuck712 import inputs, check
from final4 import correct


def sources():
    files = prior.sources()
    for k in ("zuck714r4.py", "final4.py", "policy4.py", "duplex4.py"):
        mod = sys.modules[__name__] if k == "zuck714r4.py" else sys.modules[k[:-3]]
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
                    print(f">z714r4_{prefix}{k}_{i}", s, sep="\n", file=out)
    with (output / "links.tsv").open("x", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=["repeat", "spacer", "repeat_primary"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(chosen["links"])
    with (output / "changes.tsv").open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "original",
                "proposed",
                "repeat",
                "accepted",
                "reason",
                "support",
                "shared",
                "shortest_overlap",
                "duplex",
                "mixed",
                "mixture_count",
            ]
        )
        for s, d in sorted(changes["decisions"].items()):
            e = changes["evidence"][s]
            writer.writerow(
                [
                    s,
                    e["proposal"],
                    e["owner"],
                    d["accepted"],
                    d["reason"],
                    e["support"],
                    e["shared"],
                    e["short"],
                    int(e["duplex"]),
                    e["mixed"],
                    e["mixture_count"],
                ]
            )
    with (output / "decisions.json").open("x") as out:
        json.dump(changes, out, sort_keys=True, allow_nan=False)
    receipt = dict(
        version="7.14-r4-research",
        policy=changes["policy"],
        inputs=prev["inputs"],
        baseline=h,
        recruit=sha(exe),
        recruited=len(reads),
        sources=pins,
        outputs={p.name: sha(p) for p in output.iterdir()},
    )
    with (output / "zuck714r4.json").open("x") as out:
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
