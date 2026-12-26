"""Follow-up research caller using only the verified prior inventory and original evidence."""
# ruff: noqa: E402
# The isolated Python entry point imports only the adjacent, pinned sources.

import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import caller15
from caller15 import MODEL, load_model
from stream11 import sha, subset
from zuck712 import inputs, check
from evidence12 import queries
from features15 import profile
from reuse15 import layers
from policy15 import estimate
from evidence16 import evidence
from policy16 import refine

VERSION = "7.16-research"
FILES = "caller16.py policy16.py evidence16.py propose16.py base16.py"


def export(result, folder, prefix):
    for kind in ("repeat", "spacer"):
        with (folder / (prefix + kind + "s.fasta")).open("x") as out:
            for i, word in enumerate(result[kind], 1):
                print(f">z716_{prefix}{kind}_{i}", word, sep="\n", file=out)
    with (folder / (prefix + "links.tsv")).open("x", newline="") as out:
        wr = csv.DictWriter(
            out,
            fieldnames=["repeat", "spacer", "repeat_primary"],
            delimiter="\t",
            lineterminator="\n",
        )
        wr.writeheader()
        wr.writerows(result["links"])


def sources():
    files = caller15.sources()
    for k in FILES.split():
        mod = sys.modules[__name__] if k == "caller16.py" else sys.modules[k[:-3]]
        files[k] = sha(HERE / k)
        check(sha(mod.__file__) == files[k], "Source location " + k)
    return files


def infer(base, reads, models):
    r4, r5 = layers(base, reads)
    raw = profile(r5["chosen"], reads)
    scores = estimate(raw, models)
    previous = caller15.decide(r5, raw, scores)
    obs = evidence(reads, r5["chosen"], raw)
    followed = refine(previous, raw, scores, obs)
    return dict(r4=r4, r5=r5, previous=previous, **followed)


def run(base, mates, recruit, model, path):
    check(not path.exists(), "Use a new output directory")
    pins = sources()
    prev, b, h = inputs(base, mates)
    models = load_model(model)
    reads = subset(recruit, mates, queries(b), None)
    result = infer(b, reads, models)
    check(
        inputs(base, mates) == (prev, b, h)
        and pins == sources()
        and sha(model) == MODEL,
        "Inputs changed",
    )
    path.mkdir(parents=True, exist_ok=False)
    for v, prefix in [
        (result["chosen"], ""),
        (result["retain"], "retain_"),
        (result["previous"]["chosen"], "v715_"),
        (result["r5"]["chosen"], "r5_"),
    ]:
        export(v, path, prefix)
    with (path / "changes.tsv").open("x", newline="") as out:
        wr = csv.writer(out, delimiter="\t", lineterminator="\n")
        wr.writerow(["action", "reason", "word", "owner", "alternative"])
        for event in result["changes"]:
            wr.writerow(
                [event[k] for k in ("action", "reason", "word", "owner", "alternative")]
            )
    with (path / "decisions.json").open("x") as f:
        json.dump(result, f, sort_keys=True, allow_nan=False)
    doc = dict(
        version=VERSION,
        inputs=prev["inputs"],
        baseline=h,
        model=MODEL,
        recruit=sha(recruit),
        sources=pins,
        recruited=len(reads),
        outputs={p.name: sha(p) for p in path.iterdir()},
    )
    with (path / "zuck716.json").open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["result711", "output", "recruit79"]:
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--input-files", type=Path, nargs=2, required=True)
    parser.add_argument("--model", type=Path, default=HERE / "models.json.gz")
    args = parser.parse_args()
    print(
        json.dumps(
            run(
                args.result711,
                args.input_files,
                args.recruit79,
                args.model,
                args.output,
            ),
            sort_keys=True,
        )
    )
