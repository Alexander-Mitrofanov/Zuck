#!/usr/bin/env python3
"""Zuck Rapid 2. Compare the selected family screen with the original call policy."""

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

from runfast import rank, owners, accept, verify as previous
from runrapid import require, plain, sha, score, export
from gate18 import screened
from fastdetect17 import discover, native

VERSION = "Zuck Rapid 2-research"
SPEED = "Zuck Rapid 1-accelerated"
NEEDED = "rapid18 rapid18.cpp runquick.py gate18.py dense18.py tallyfast.py quickfeatures.py gate.json.gz variant.json".split()


def verify(root):
    pins = previous(root)
    require(set(NEEDED) <= set(pins), "Missing optimized components")
    return pins


def intervals(selected, lines, proposals, confidence):
    from quickfeatures import extract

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


def call(executable, paths, settings, model, gate=None):
    start = perf_counter()
    n, kept, proposals = discover(executable, paths)
    confidence = rank(proposals, model["owner"])
    selected = owners(confidence, settings["repeat"])
    st = perf_counter()
    if gate is not None:
        selected, audit = screened(
            selected, confidence, proposals, gate["config"], gate["model"]
        )
    else:
        audit = {}
    filtered = perf_counter()
    total, recruited, lines = native(executable, paths, selected)
    require(n == total, "Mismatched pass")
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
        screen=filtered - st,
        place=placement - filtered,
        features=features - placement,
        rank=perf_counter() - features,
    )
    return (
        dict(
            chosen=chosen,
            pairs=n,
            discovery_pairs=kept,
            placement_pairs=recruited,
            selected={k: dict(proposals[k], score=confidence[k]) for k in selected},
            candidates=evidence,
        ),
        timing,
        audit,
    )


def run(paths, dest, unchanged=False):
    require(
        platform.machine() == "x86_64"
        and sys.platform == "linux"
        and sys.version_info >= (3, 11),
        "Use Linux x86-64 and Python 3.11+",
    )
    require(
        not dest.exists() and not dest.is_relative_to(ROOT),
        "Use a new output directory outside this package",
    )
    require(
        len(paths) == 2
        and all(x.is_file() for x in paths)
        and not paths[0].samefile(paths[1]),
        "Supply distinct ordered paired files",
    )
    digest = verify(ROOT)
    config = json.loads((ROOT / "variant.json").read_bytes())
    scanner = config["scanner"]
    require(
        scanner in ("rapid17", "rapid18")
        and digest[scanner] == config["digest"]
        and digest["gate.json.gz"] == config["gate"]
        and config["version"] == VERSION,
        "Incorrect release configuration",
    )
    exe = ROOT / scanner
    require(os.access(exe, os.X_OK), "Give the verified scanner execute permission")
    settings = json.loads((ROOT / "settings.json").read_bytes())
    require(
        settings["binary"] == digest["rapid17"]
        and settings["model"] == digest["forest.json.gz"],
        "Unexpected legacy model",
    )
    model = json.loads(gzip.decompress((ROOT / "forest.json.gz").read_bytes()))
    gate = (
        None
        if unchanged
        else json.loads(gzip.decompress((ROOT / "gate.json.gz").read_bytes()))
    )
    before = [sha(p) for p in paths]
    with tempfile.TemporaryDirectory() as name:
        inputs = plain(paths, Path(name))
        result, times, audit = call(exe, inputs, settings, model, gate)
    require(
        digest == verify(ROOT) and before == [sha(p) for p in paths], "Changed input"
    )
    outputs = export(dest, result)
    if not unchanged:
        info = dict(configuration=gate["config"], families=audit)
        proof = dest / "screen.json"
        with proof.open("x") as f:
            json.dump(info, f, sort_keys=True, allow_nan=False)
        outputs[proof.name] = sha(proof)
    require(
        len(outputs) == (4 if unchanged else 5)
        and all(sha(dest / k) == v for k, v in outputs.items()),
        "Different outputs",
    )
    doc = dict(
        version=SPEED if unchanged else VERSION,
        scanner=scanner,
        pairs=result["pairs"],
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
    parser.add_argument(
        "--all-families",
        action="store_true",
        help="Use the original Rapid 1 family list and thresholds",
    )
    args = parser.parse_args()
    print(
        json.dumps(
            run(
                [p.resolve() for p in args.input_files],
                args.output_folder.resolve(),
                args.all_families,
            ),
            sort_keys=True,
            allow_nan=False,
        )
    )
