#!/usr/bin/env python3
"""Zuck Rapid. Independent discovery with separate repeat and link rankers."""

# ruff: noqa: E402
import argparse
import gzip
import json
import os
import platform
import sys
import tempfile
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from runrapid import require, sha, score, choose, plain, export, verify as files


def verify(root):
    pins = files(root)
    require(
        {"runfast.py", "rivalfast.py", "swiftorder.py"} <= set(pins),
        "Missing model code",
    )
    return pins


def rank(data, model):
    from swiftorder import features

    return {k: score(model, v) for k, v in features(data)}


def owners(scores, threshold):
    selected = sorted(k for k, q in scores.items() if q >= threshold)
    require(len(selected) <= 2048, "Too many selected repeats")
    return selected


def intervals(selected, lines, proposals, confidence):
    from fastfeatures17 import extract

    result = extract(selected, selected, lines, proposals)
    for row in result:
        owner = row["owner"]
        v = proposals[owner]
        row["f"].update(
            owner_score=confidence[owner],
            owner_letters=v["letters"],
            owner_ends=v["ends"] / max(1, v["words"]),
            owner_complete=v["both"] / max(1, v["words"]),
        )
    return result


def accept(rows, values, rule):
    matched = choose(rows, values, rule)
    cutoff = rule.get("owner_min", 0)
    if cutoff:
        matched = [i for i in matched if rows[i]["f"]["owner_score"] >= cutoff]
    minimum = rule.get("group_min", 1)
    if minimum > 1:
        counts = {}
        for i in matched:
            counts.setdefault(rows[i]["owner"], set()).add(rows[i]["word"])
        matched = [i for i in matched if len(counts[rows[i]["owner"]]) >= minimum]
    return matched


def call(binary, paths, settings, model):
    from fastdetect17 import discover, native

    start = perf_counter()
    n, kept, proposals = discover(binary, paths)
    confidence = rank(proposals, model["owner"])
    selected = owners(confidence, settings["repeat"])
    st = perf_counter()
    total, recruited, lines = native(binary, paths, selected)
    require(n == total, "Different pair count on second pass")
    placement = perf_counter()
    rows = intervals(selected, lines, proposals, confidence)
    features = perf_counter()
    scores = [score(model["link"], v["f"]) for v in rows]
    picks = accept(rows, scores, settings["rule"])
    links = sorted({(rows[i]["owner"], rows[i]["word"]) for i in picks})
    repeats = sorted({r for r, s in links}) if settings.get("linked_only") else selected
    chosen = dict(
        repeat=repeats,
        spacer=sorted({s for r, s in links}),
        links=[dict(repeat=t, spacer=s, repeat_primary=1) for t, s in links],
    )
    selected_ids = set(picks)
    evidence = [
        dict(
            word=v["word"],
            owner=v["owner"],
            peer=v["peer"],
            score=p,
            accepted=int(i in selected_ids),
            **{
                k: v["f"][k]
                for k in (
                    "intact",
                    "starts",
                    "mincov",
                    "unique",
                    "margin",
                    "weighted",
                    "distance",
                    "join",
                    "terminal",
                )
            },
        )
        for i, (v, p) in enumerate(zip(rows, scores, strict=True))
    ]
    timing = dict(
        discover=st - start,
        place=placement - st,
        features=features - placement,
        rank=perf_counter() - features,
    )
    return dict(
        chosen=chosen,
        pairs=n,
        discovery_pairs=kept,
        placement_pairs=recruited,
        selected={k: dict(proposals[k], score=confidence[k]) for k in selected},
        candidates=evidence,
    ), timing


def run(paths, dest):
    require(
        platform.machine() == "x86_64"
        and sys.platform == "linux"
        and sys.version_info >= (3, 11),
        "Use Linux x86-64 with Python 3.11+",
    )
    require(
        not dest.exists() and not dest.is_relative_to(ROOT),
        "Need a new output directory outside this package",
    )
    require(
        len(paths) == 2
        and all(p.is_file() for p in paths)
        and not paths[0].samefile(paths[1]),
        "Supply distinct ordered paired files",
    )
    digest = verify(ROOT)
    binary = ROOT / "rapid17"
    require(os.access(binary, os.X_OK), "Give the verified scanner execute permission")
    params = json.loads((ROOT / "settings.json").read_bytes())
    require(
        params["binary"] == digest["rapid17"]
        and params["model"] == digest["forest.json.gz"],
        "Unexpected model or scanner",
    )
    model = json.loads(gzip.decompress((ROOT / "forest.json.gz").read_bytes()))
    before = [sha(p) for p in paths]
    with tempfile.TemporaryDirectory() as name:
        inputs = plain(paths, Path(name))
        data, times = call(binary, inputs, params, model)
    require(
        digest == verify(ROOT) and before == [sha(p) for p in paths], "Changed input"
    )
    outputs = export(dest, data)
    require(
        len(outputs) == 4 and all(sha(dest / k) == h for k, h in outputs.items()),
        "Export drift",
    )
    doc = dict(
        version=params["version"],
        pairs=data["pairs"],
        inputs=before,
        package=sha(ROOT / "SHA256SUMS"),
        outputs=outputs,
        times=times,
    )
    with (dest / "run.json").open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-files", type=Path, nargs=2, required=True, metavar=("R1", "R2")
    )
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    print(
        json.dumps(
            run([p.resolve() for p in args.input_files], args.output_folder.resolve()),
            sort_keys=True,
            allow_nan=False,
        )
    )
