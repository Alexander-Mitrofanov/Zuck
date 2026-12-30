"""Research correction for Zuck 7.11 outputs and their original paired FASTQs."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE if (HERE / "zuck712.py").is_file() else HERE.parent / "zuck712_20261217"
PREV = HERE if (HERE / "context14.py").is_file() else HERE.parent / "zuck714"
OLDER = {
    "context14.py": "1f4a93209a4d27acc9a4d5741d4f8c2121c5802bbca6870d7aca2468e821480b",
    "witness14.py": "7264372bdb28bda96fe72e2dbb5fa28808a8f828d02900f620e2185a6a192552",
}
for module, expected in OLDER.items():
    if hashlib.sha256((PREV / module).read_bytes()).hexdigest() != expected:
        raise ValueError("Changed dependency " + module)
PINS = {
    "evidence12.py": "d0244350207a70b45642519db0fed1fd16160befe7eff716f14c6a5e7383900c",
    "polish91.py": "cb574e02f9447355f778378378d69bd6b8ac9ed430372728b701854e1995b2a7",
    "refine12.py": "75c4452bbc18222c70bafc251270f28d400e4bee730f7e9c00095f3d03ffe388",
    "rules12.py": "0724ee8cc392425331be81064fdb8b7db5b293bca49da0c7136948c85961303d",
    "stream11.py": "ff4c37760836623de5efee5c25c0869c65aa67c73830e76b0cef1de763f174a3",
    "zuck712.py": "f25b62a894ec8875142a750699a8bc936eba9aa4c929a5f65013dd9537dbd224",
}
for module, expected in PINS.items():
    if hashlib.sha256((BASE / module).read_bytes()).hexdigest() != expected:
        raise ValueError("Changed dependency " + module)
sys.path[:0] = [str(HERE), str(PREV), str(BASE)]
from stream11 import sha, subset
from evidence12 import queries
from zuck712 import inputs, check
from policy3 import correct


def sources():
    files = {
        **PINS,
        **OLDER,
        **{
            k: sha(HERE / k)
            for k in (
                "zuck714r3.py",
                "overlaps.py",
                "anchors3.py",
                "explore.py",
                "policy3.py",
            )
        },
    }
    for k, digest in files.items():
        name = k[:-3]
        mod = sys.modules[__name__] if k == "zuck714r3.py" else sys.modules[name]
        check(sha(mod.__file__) == digest, "Wrong loaded module " + k)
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
                    print(f">z714r3_{prefix}{k}_{i}", s, sep="\n", file=out)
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
                ]
            )
    with (output / "decisions.json").open("x") as out:
        json.dump(changes, out, sort_keys=True, allow_nan=False)
    receipt = dict(
        version="7.14-r3-research",
        policy=changes["policy"],
        inputs=prev["inputs"],
        baseline=h,
        recruit=sha(exe),
        recruited=len(reads),
        sources=pins,
        outputs={p.name: sha(p) for p in output.iterdir()},
    )
    with (output / "zuck714r3.json").open("x") as out:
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
