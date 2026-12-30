"""Apply the family protection rule to a verified standalone review directory."""

import argparse
from pathlib import Path
import csv
import json
import sys
import hashlib

HERE = Path(__file__).resolve().parent
GUARD = "18adb79fd1d6ec321e8773421f34b766043d90ab8c87e9d3af3ec77868e0c461"
COUNCIL = "82984801f6ae182a5529806777ace5a440024861521b6b0f339472a9c3a7df04"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(root, out):
    check(
        not out.exists() or not any(out.iterdir()), "Choose an empty output directory"
    )
    check(
        digest(HERE / "council.py") == COUNCIL and digest(HERE / "guard88.py") == GUARD,
        "Unexpected workflow",
    )
    sys.path.insert(0, str(HERE))
    import council

    check(Path(council.__file__).resolve() == HERE / "council.py", "Unexpected reader")
    file = root / "council.json"
    initial = digest(file)
    receipt = json.loads(file.read_text())
    model_path = HERE / "standalone.json"
    model = json.loads(council.verify(model_path, council.STANDALONE).read_text())
    check(
        receipt["code"] == COUNCIL
        and receipt["model"] == council.STANDALONE
        and receipt["xml"] is None
        and receipt["version"] == model["version"],
        "Expected the standalone workflow",
    )
    screen = council.dependencies(model)["screen80"]
    from guard88 import protect

    targets = ("repeat", "spacer")
    paths = {"scores.tsv", "alternatives.tsv", "primary/links.tsv"} | {
        f"primary/{p}{k}s.fasta" for k in targets for p in ("", "review_")
    }
    check(paths == receipt["outputs"].keys(), "Unexpected standalone inventory")

    def verify():
        council.verify(file, initial)
        for k in paths:
            council.verify(root / k, receipt["outputs"][k])

    verify()
    calls = read_table(root / "scores.tsv")
    links = read_table(root / "primary/links.tsv")
    pairs = [(item["repeat"], item["spacer"], None) for item in links]
    keep = protect(calls, pairs)
    check(len(set(pairs)) == len(pairs) == receipt["links"], "Unexpected owner count")
    for v in calls:
        k = v["target"]
        check(
            int(v["primary"])
            == int(float(v["strict"]) >= model["models"][k]["thresholds"]["primary"]),
            "Inconsistent flag",
        )
    original = {
        k: {z["sequence"] for z in calls if z["target"] == k and int(z["primary"])}
        for k in targets
    }
    headers = {}
    for k in targets:
        a, b = [screen.fasta(root / f"primary/{p}{k}s.fasta") for p in ("", "review_")]
        check(
            a.keys() == original[k]
            and not a.keys() & b.keys()
            and a.keys() | b.keys()
            == {z["sequence"] for z in calls if z["target"] == k},
            "Mismatched FASTA",
        )
        headers[k] = a | b
    verify()
    out.mkdir(parents=True, exist_ok=True)
    stats = {}
    outputs = {}
    for k in targets:
        check(original[k] <= keep[k] <= headers[k].keys(), "Partition drift")
        for p, words in [("", keep[k]), ("review_", headers[k].keys() - keep[k])]:
            path = out / f"{p}{k}s.fasta"
            with path.open("x") as f:
                for s in sorted(words):
                    print(headers[k][s], s, sep="\n", file=f)
            check(
                screen.fasta(path) == {s: headers[k][s] for s in words}, "Header drift"
            )
            outputs[path.name] = digest(path)
        stats[k] = dict(
            standalone=len(original[k]),
            primary=len(keep[k]),
            review=len(headers[k]) - len(keep[k]),
        )
    records = [
        dict(
            target=z["target"],
            sequence=z["sequence"],
            strict=z["strict"],
            standalone=z["primary"],
            primary=int(z["sequence"] in keep[z["target"]]),
        )
        for z in calls
    ]
    pairs_out = [
        dict(
            repeat=r,
            spacer=s,
            repeat_primary=int(r in keep["repeat"]),
            spacer_primary=int(s in keep["spacer"]),
        )
        for r, s, _ in pairs
    ]
    for k, data, fields in [
        ("scores.tsv", records, "target sequence strict standalone primary"),
        ("links.tsv", pairs_out, "repeat spacer repeat_primary spacer_primary"),
    ]:
        council.dump(out / k, data, fields.split())
        outputs[k] = digest(out / k)
    orphan = keep["spacer"] - {s for r, s, _ in pairs if r in keep["repeat"]}
    verify()
    result = dict(
        version="zuck-council-family-1",
        code=digest(Path(__file__)),
        guard=GUARD,
        standalone_receipt=initial,
        model=receipt["model"],
        outputs=outputs,
        counts=stats,
        links=len(pairs),
        review_only_owners=len(orphan),
    )
    with (out / "family.json").open("x") as stream:
        json.dump(result, stream, sort_keys=True, allow_nan=False, indent=2)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(run(a.input, a.output), sort_keys=True))
