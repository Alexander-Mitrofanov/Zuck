"""Zuck 7.17 research extension for related or nested repeats."""

# ruff: noqa: E402
import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import caller16
import policy17
from caller16 import MODEL, load_model, inputs, subset, sha, queries, check
from base16 import make, edges

VERSION = "7.17-research"
FILES = "caller17.py policy17.py borders17.py repeats17.py"


def export(result, folder, prefix):
    for kind in ("repeat", "spacer"):
        with (folder / (prefix + kind + "s.fasta")).open("x") as out:
            for i, word in enumerate(result[kind], 1):
                print(f">z717_{prefix}{kind}_{i}", word, sep="\n", file=out)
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
    files = caller16.sources()
    for k in FILES.split():
        mod = sys.modules[__name__] if k == "caller17.py" else sys.modules[k[:-3]]
        files[k] = sha(HERE / k)
        check(sha(mod.__file__) == files[k], "Source location " + k)
    return files


def finalize(former, chosen, review):
    # Preserve the complete link union, including older discarded identities.
    primary = former["chosen"]
    combined = edges(chosen) | edges(former["retain"])
    repeats = sorted(set(former["retain"]["repeat"]) | set(chosen["repeat"]))
    retain = make(repeats, combined)
    for k in [primary, chosen, former["retain"]]:
        check(
            set(k["spacer"]) == {s for r, s in edges(k)}
            and edges(k) <= combined
            and set(k["repeat"]) <= set(repeats),
            "Broken association",
        )
    changes = []
    a, b = edges(primary), edges(chosen)
    for what, items in [("added", b - a), ("withheld", a - b)]:
        for t, s in sorted(items):
            changes.append(
                dict(
                    action=what,
                    owner=t,
                    word=s,
                    shared=int(any(w == s for r, w in (a if what == "added" else b))),
                )
            )
    check(not changes or review["cuts"] or review["placements"], "Unexplained edit")
    return dict(
        chosen=chosen, retain=retain, changes=changes, review=review, earlier=former
    )


def extend(former, reads):
    chosen, review = policy17.resolve(former["chosen"], reads)
    return finalize(former, chosen, review)


def infer(base, reads, models):
    return extend(caller16.infer(base, reads, models), reads)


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
        (result["earlier"]["chosen"], "v716_"),
        (result["earlier"]["previous"]["chosen"], "v715_"),
        (result["earlier"]["r5"]["chosen"], "r5_"),
    ]:
        export(v, path, prefix)
    with (path / "changes.tsv").open("x", newline="") as out:
        wr = csv.writer(out, delimiter="\t", lineterminator="\n")
        wr.writerow(["action", "word", "owner", "shared"])
        for event in result["changes"]:
            wr.writerow([event[k] for k in ("action", "word", "owner", "shared")])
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
    with (path / "zuck717.json").open("x") as f:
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
