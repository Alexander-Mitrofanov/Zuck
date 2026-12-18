"""Zuck 7.12 research candidate for a completed Zuck 7.11 library."""

import argparse
import csv
import json
from pathlib import Path
from stream11 import sha, subset, RECRUIT
from evidence12 import queries, observe
from refine12 import refine, POLICIES, DEFAULT

PREVIOUS = {
    "zuck711.py": "dbc1d637ea16b74001d8251f4fa15e4158a7d8aad80a6953f2a62bc3d9f7f21a",
    "resolve11.py": "94733e4c70f844bbfea3a801bbd88af37881be62fb9621bcb76eec85b6e9cb2d",
    "features11.py": "9aa4d302cc1cead1ba59edaec02d80b4a752232b73c7a8bce2881ad4607b3d6b",
    "competition11.py": "e81c777f483dfb5bc2b6515f1c5c6274dcc0a8145d19aaebdd1e51e5b58fb2b5",
    "polish91.py": "cb574e02f9447355f778378378d69bd6b8ac9ed430372728b701854e1995b2a7",
    "stream11.py": "ff4c37760836623de5efee5c25c0869c65aa67c73830e76b0cef1de763f174a3",
}
VERSION = "7.12-research"
MODULES = (
    "zuck712.py evidence12.py rules12.py refine12.py polish91.py stream11.py".split()
)


def check(ok, why):
    if not ok:
        raise ValueError(why)


def inputs(result, mates):
    receipt = result / "zuck711.json"
    h = sha(receipt)
    prev = json.loads(receipt.read_bytes())
    check(
        prev["version"] == "7.11-research"
        and prev["sources"] == PREVIOUS
        and prev["recruit"] == RECRUIT,
        "Expected frozen Zuck 7.11",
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
        check(sha(result / f) == prev["outputs"][f], "Changed 7.11 output")
    chosen = json.loads((result / "decisions.json").read_bytes())["chosen"]
    for k in ("repeat", "spacer"):
        check(
            (result / (k + "s.fasta")).read_text().splitlines()[1::2] == chosen[k],
            "Inventory",
        )
    check(sha(receipt) == h, "Changed baseline")
    return prev, chosen, h


def run(result, mates, exe, output, policy=DEFAULT):
    prev, base, h = inputs(result, mates)
    check(not output.exists() or not any(output.iterdir()), "Choose an empty directory")
    # The frozen 7.11 receipt binds both mate files by digest but has no
    # pair count. The recruiter validates the streams and reports the count.
    reads = subset(exe, mates, queries(base), None)
    obs = observe(base, reads)
    changes = refine(base, obs, policy)
    chosen = changes["chosen"]
    check((prev, base, h) == inputs(result, mates), "Input changed")
    output.mkdir(parents=True, exist_ok=True)
    for k in ("repeat", "spacer"):
        for prefix, seqs in (("", chosen[k]), ("review_", sorted(chosen[k + "_map"]))):
            with (output / (prefix + k + "s.fasta")).open("x") as f:
                for i, s in enumerate(seqs, 1):
                    print(f">z712_{prefix}{k}_{i}", s, sep="\n", file=f)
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
        policy=policy,
        inputs=prev["inputs"],
        baseline=h,
        recruit=sha(exe),
        recruited=len(reads),
        sources={k: sha(Path(__file__).parent / k) for k in MODULES},
        outputs={p.name: sha(p) for p in output.iterdir()},
    )
    with (output / "zuck712.json").open("x") as f:
        json.dump(receipt, f, sort_keys=True, allow_nan=False)
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("result711", "recruit79", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--input-files", type=Path, nargs=2, required=True)
    p.add_argument("--policy", choices=POLICIES, default=DEFAULT)
    opts = p.parse_args()
    print(
        json.dumps(
            run(
                opts.result711,
                opts.input_files,
                opts.recruit79,
                opts.output,
                opts.policy,
            ),
            sort_keys=True,
        )
    )
