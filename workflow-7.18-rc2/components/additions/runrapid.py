#!/usr/bin/env python3
"""Research fast path. Two read passes, independent discovery and a fitted interval ranking."""

# ruff: noqa: E402
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import sys
import tempfile
from time import perf_counter

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(root):
    doc = root / "SHA256SUMS"
    pinned = {}
    for line in doc.read_text("ascii").splitlines():
        h, k = line.split("  ", 1)
        p = root / k
        require(
            Path(k).name == k
            and k not in pinned
            and p.is_file()
            and not p.is_symlink()
            and sha(p) == h,
            "Package drift " + k,
        )
        pinned[k] = h
    required = {
        "runrapid.py",
        "rapid17",
        "rapid17.cpp",
        "fastdetect17.py",
        "fastfeatures17.py",
        "segments15.py",
        "features15.py",
        "polish91.py",
        "settings.json",
        "forest.json.gz",
    }
    require(
        required <= set(pinned) and {x.name for x in root.glob("*.py")} <= set(pinned),
        "Missing or unlisted code",
    )
    return pinned


def score(model, x):
    require(
        model["format"] == "zuck78-fp-forest-v1" and model["trees"], "Unknown model"
    )
    numbers = [float(x[k]) for k in model["fields"]]
    require(all(map(math.isfinite, numbers)), "Invalid feature")
    scores = []
    for node in model["trees"]:
        while type(node) is list:
            j, t, a, b = node
            node = a if numbers[j] <= t else b
        require(0 <= node <= 1, "Invalid tree")
        scores.append(node)
    return 1 - math.fsum(scores) / len(scores)


def choose(rows, w, rule):
    # Rank each link independently. The optional best-owner rule retains tied leaders.
    q = []
    for i, (v, p) in enumerate(zip(rows, w, strict=True)):
        if p < rule["cutoff"]:
            continue
        f = v["f"]
        if rule.get("require_coverage") and not f["mincov"]:
            continue
        if (
            rule.get("exclude_short")
            and f["longer_normal"]
            and f["short"]
            and not f["regular"]
            and f["full"] == 1
        ):
            continue
        if rule.get("no_ties") and f["owners"] > 1 and not f["unique"]:
            continue
        q.append(i)
    if rule.get("owner"):
        winners = {}
        for i in q:
            s = rows[i]["word"]
            winners[s] = max(winners.get(s, -1), w[i])
        q = [i for i in q if w[i] == winners[rows[i]["word"]]]
    return q


def call(binary, paths, settings, model):
    from fastdetect17 import discover, select, native
    from fastfeatures17 import extract

    start = perf_counter()
    n, kept, proposals = discover(binary, paths)
    selected = select(proposals, **settings["repeat"])
    st = perf_counter()
    total, recruited, lines = native(binary, paths, selected)
    require(n == total, "Different pair count on second pass")
    placement = perf_counter()
    rows = extract(selected, selected, lines, proposals)
    features = perf_counter()
    scores = [score(model, v["f"]) for v in rows]
    picks = choose(rows, scores, settings["rule"])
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
        selected={k: proposals[k] for k in selected},
        candidates=evidence,
    ), timing


def export(output, data):
    dest = output
    dest.mkdir(exist_ok=False, parents=True)
    for k in ("repeat", "spacer"):
        with (dest / (k + "s.fasta")).open("x") as f:
            for i, s in enumerate(data["chosen"][k], 1):
                print(f">rapid_{k}_{i}", s, sep="\n", file=f)
    with (dest / "links.tsv").open("x", newline="") as f:
        writer = csv.DictWriter(
            f, delimiter="\t", fieldnames=["repeat", "spacer", "repeat_primary"]
        )
        writer.writeheader()
        writer.writerows(data["chosen"]["links"])
    with (dest / "decisions.json").open("x") as f:
        json.dump(data, f, sort_keys=True, allow_nan=False)
    return {f.name: sha(f) for f in dest.iterdir()}


def plain(paths, tmp):
    result = []
    for i, p in enumerate(paths):
        with p.open("rb") as s:
            gz = s.read(2) == b"\x1f\x8b"
        if gz:
            target = tmp / f"mate{i}.fq"
            with gzip.open(p, "rb") as src, target.open("xb") as f:
                shutil.copyfileobj(src, f)
            p = target
        result.append(p)
    return result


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
