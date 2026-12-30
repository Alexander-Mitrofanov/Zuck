"""Research extension for a verified Zuck 7.11 baseline and the same two FASTQs."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
R5 = HERE if (HERE / "zuck714r5.py").is_file() else HERE.parent / "zuck714r5"
sys.path[:0] = [str(HERE), str(R5)]
import zuck714r5
from stream11 import sha, subset
from zuck712 import inputs, check
from evidence12 import queries
from reuse15 import layers
from features15 import profile
from policy15 import estimate, update
from gate15 import choose

MODEL = "d69a86b825296ac20196e4745cbbbcf40e9156607cb9d2c76c66d2ed573b5cdd"
VERSION = "7.15-research"
FILES = "caller15.py gate15.py reuse15.py segments15.py features15.py policy15.py select15.py vectors15.py rank15.py alternatives15.py"


def sources():
    files = zuck714r5.sources()
    for k in FILES.split():
        mod = sys.modules[__name__] if k == "caller15.py" else sys.modules[k[:-3]]
        files[k] = sha(HERE / k)
        check(sha(mod.__file__) == files[k], "Different loaded source " + k)
    return files


def load_model(path):
    import hashlib

    buf = Path(path).read_bytes()
    check(hashlib.sha256(buf).hexdigest() == MODEL, "Unexpected model")
    return json.loads(gzip.decompress(buf))


def decide(r5, raw, scores):
    prior = r5["chosen"]
    add, drop = choose(raw, scores)
    chosen = update(prior, raw, add, drop)
    retain = update(prior, raw, add, {})
    changes = []
    for v in raw:
        s = v["seq"]
        if s in add or s in drop:
            changes.append(
                dict(
                    action="add" if s in add else "withhold",
                    reason=add.get(s, "stronger_neighbor"),
                    alternative=drop.get(s, v["parent"]),
                    score=scores[s],
                    evidence=v,
                )
            )
    changes.sort(key=lambda x: x["evidence"]["seq"])
    check(len(changes) == len(add) + len(drop), "Repeated evidence")
    return dict(chosen=chosen, retain=retain, changes=changes)


def infer(base, reads, models):
    r4, r5 = layers(base, reads)
    raw = profile(r5["chosen"], reads)
    scores = estimate(raw, models)
    return dict(r4=r4, r5=r5, **decide(r5, raw, scores))


def export(w, path, prefix):
    for k in ("repeat", "spacer"):
        with (path / (prefix + k + "s.fasta")).open("x") as out:
            for i, s in enumerate(w[k], 1):
                print(f">z715_{prefix}{k}_{i}", s, sep="\n", file=out)
    with (path / (prefix + "links.tsv")).open("x", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=["repeat", "spacer", "repeat_primary"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(w["links"])


def run(base, mates, recruit, model, path):
    check(not path.exists(), "Output path already exists")
    pins = sources()
    prev, b, h = inputs(base, mates)
    models = load_model(model)
    reads = subset(recruit, mates, queries(b), None)
    result = infer(b, reads, models)
    check(
        inputs(base, mates) == (prev, b, h)
        and pins == sources()
        and sha(model) == MODEL,
        "Input change",
    )
    path.mkdir(parents=True, exist_ok=False)
    export(result["chosen"], path, "")
    export(result["retain"], path, "retain_")
    export(result["r5"]["chosen"], path, "r5_")
    with (path / "changes.tsv").open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        tags = "action reason alternative score".split()
        evidence = "seq owner d full distinct ind other mincov margin mixture divergent shared".split()
        writer.writerow(tags + evidence)
        for event in result["changes"]:
            writer.writerow(
                [event[k] for k in tags]
                + [event["evidence"].get(k, "") for k in evidence]
            )
    with (path / "decisions.json").open("x") as out:
        json.dump(result, out, sort_keys=True, allow_nan=False)
    rec = dict(
        version=VERSION,
        inputs=prev["inputs"],
        baseline=h,
        model=MODEL,
        recruit=sha(recruit),
        sources=pins,
        recruited=len(reads),
        outputs={p.name: sha(p) for p in path.iterdir()},
    )
    with (path / "zuck715.json").open("x") as out:
        json.dump(rec, out, sort_keys=True, allow_nan=False)
    return rec


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("result711", "recruit79", "output"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--input-files", type=Path, nargs=2, required=True)
    parser.add_argument("--model", type=Path, default=HERE / "models.json.gz")
    a = parser.parse_args()
    print(
        json.dumps(
            run(a.result711, a.input_files, a.recruit79, a.model, a.output),
            sort_keys=True,
        )
    )
