"""Zuck 7.11 research candidate for a completed Zuck 7.10 library."""

import argparse
import csv
import json
from pathlib import Path
from stream11 import sha, subset, RECRUIT
from resolve11 import refine

PREVIOUS = {
    "zuck710.py": "8e5a0cb952704b938ed9c6e870c90b2397d747c9efa21ad3ca40941e060f7474",
    "polish91.py": "cb574e02f9447355f778378378d69bd6b8ac9ed430372728b701854e1995b2a7",
    "reconstruct91.py": "d2289199108493411b80358b6333442e6d41da5e808ff10f83f8a6e078264925",
    "stream91.py": "930bf72d64703c82748ce8601f9bdb6376e2cb582f0d22581ab6129316e4d920",
}
VERSION = "7.11-research"
MODULES = "zuck711.py resolve11.py features11.py competition11.py polish91.py stream11.py".split()


def check(ok, why):
    if not ok:
        raise ValueError(why)


def inputs(result, mates):
    receipt = result / "zuck710.json"
    h = sha(receipt)
    prev = json.loads(receipt.read_bytes())
    check(
        prev["version"] == "7.10-research"
        and prev["sources"] == PREVIOUS
        and prev["recruit"] == RECRUIT,
        "Expected frozen Zuck 7.10",
    )
    check(
        len(mates) == len(prev["inputs"]) == 2
        and [sha(p) for p in mates] == [m["sha256"] for m in prev["inputs"]],
        "Different mates",
    )
    for f in (
        "decisions.json",
        "links.tsv",
        "spacers.fasta",
        "repeats.fasta",
        "review_spacers.fasta",
        "review_repeats.fasta",
    ):
        check(sha(result / f) == prev["outputs"][f], "Changed 7.10 output")
    chosen = json.loads((result / "decisions.json").read_bytes())["chosen"]
    for k in ("repeat", "spacer"):
        check(
            (result / (k + "s.fasta")).read_text().splitlines()[1::2] == chosen[k],
            "Inventory",
        )
    check(sha(receipt) == h, "Changed baseline")
    return prev, chosen, h


def run(result, mates, exe, output):
    prev, base, h = inputs(result, mates)
    check(not output.exists() or not any(output.iterdir()), "Choose an empty directory")
    # The frozen 7.10 receipt binds both mate files by digest but has no
    # pair count. The recruiter validates the streams and reports the count.
    reads = subset(exe, mates, set(base["spacer"]), None)
    changes = refine(base, reads)
    chosen = changes["chosen"]
    check((prev, base, h) == inputs(result, mates), "Input changed")
    output.mkdir(parents=True, exist_ok=True)
    for k in ("repeat", "spacer"):
        for prefix, seqs in (("", chosen[k]), ("review_", sorted(chosen[k + "_map"]))):
            with (output / (prefix + k + "s.fasta")).open("x") as f:
                for i, s in enumerate(seqs, 1):
                    print(f">z711_{prefix}{k}_{i}", s, sep="\n", file=f)
    with (output / "links.tsv").open("x", newline="") as f:
        out = csv.DictWriter(
            f,
            fieldnames=["repeat", "spacer", "repeat_primary"],
            delimiter="\t",
            lineterminator="\n",
        )
        out.writeheader()
        out.writerows(chosen["links"])
    with (output / "decisions.json").open("x") as f:
        json.dump(changes, f, sort_keys=True, allow_nan=False)
    receipt = dict(
        version=VERSION,
        inputs=prev["inputs"],
        baseline=h,
        recruit=sha(exe),
        recruited=len(reads),
        sources={k: sha(Path(__file__).parent / k) for k in MODULES},
        outputs={p.name: sha(p) for p in output.iterdir()},
    )
    with (output / "zuck711.json").open("x") as f:
        json.dump(receipt, f, sort_keys=True, allow_nan=False)
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("result710", "recruit79", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--input-files", type=Path, nargs=2, required=True)
    opts = p.parse_args()
    print(
        json.dumps(
            run(
                opts.result710,
                opts.input_files,
                opts.recruit79,
                opts.output,
            ),
            sort_keys=True,
        )
    )
