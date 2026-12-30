#!/usr/bin/env python3
"""Run the pinned stages through 7.11 and produce only the 7.16 extension outputs."""

# ruff: noqa: E402
import argparse
import importlib.util
import json
from pathlib import Path
import platform
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run716 import MANIFEST, digest, verify


def check(ok, why):
    if not ok:
        raise ValueError(why)


def launcher(dist):
    manifest = dist / "SHA256SUMS"
    check(digest(manifest) == MANIFEST, "Unexpected Zuck 7.12 release")
    program = dist / "zuck.py"
    matches = [
        line.split("  ", 1)[0]
        for line in manifest.read_text().splitlines()
        if line.endswith("  zuck.py")
    ]
    check(
        not program.is_symlink() and matches == [digest(program)],
        "Unverified distribution launcher",
    )
    spec = importlib.util.spec_from_file_location("verified_distribution", program)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    check(mod.verify() == MANIFEST, "Incomplete release")
    return mod


def steps(root, paths, baseline):
    x, y, z, ml, t, report = (
        baseline / k for k in ("7.7", "7.8", "7.9", "standalone", "7.10", "7.11")
    )
    mates = ["--input-files", *paths]
    recruit = ["--recruit79", root / "components/79/recruit79"]
    common = ["--zuck-results", x]
    yield "77", "zuck77", x, [*mates, "--output-folder", x], "zuck77.json", 77
    yield (
        "78",
        "classify78",
        y,
        [*common, *mates, "--output-folder", y],
        "zuck78.json",
        78,
    )
    yield (
        "79",
        "zuck79",
        z,
        [*common, "--classified", y, *mates, "--output-folder", z],
        "zuck79.json",
        79,
    )
    yield (
        "ml",
        "council",
        ml,
        [
            "--result77",
            x,
            "--result78",
            y,
            "--result79",
            z,
            "--standalone",
            "--output",
            ml,
        ],
        "council.json",
        86,
    )
    yield (
        "710",
        "zuck710",
        t,
        ["--result79", z, "--standalone", ml, *mates, *recruit, "--output", t],
        "zuck710.json",
        710,
    )
    yield (
        "711",
        "zuck711",
        report,
        ["--result710", t, *mates, *recruit, "--output", report],
        "zuck711.json",
        711,
    )


def main(dist, mates, path, model):
    check(
        sys.platform == "linux"
        and platform.machine() == "x86_64"
        and sys.version_info >= (3, 11),
        "Use Linux x86-64 and Python 3.11+",
    )
    check(
        not path.exists()
        and not path.is_relative_to(dist)
        and not path.is_relative_to(HERE),
        "Use a new output directory outside both packages",
    )
    check(
        all(p.is_file() for p in mates) and not mates[0].samefile(mates[1]),
        "Supply two distinct input files",
    )
    if (HERE / "SHA256SUMS").is_file():
        verify(HERE)
    import caller16

    check(model.is_file() and digest(model) == caller16.MODEL, "Unexpected model")
    release = launcher(dist)
    start = [digest(p) for p in mates]
    path.mkdir(parents=True, exist_ok=False)
    baseline = path / "baseline"
    baseline.mkdir()
    times = {}
    receipts = {}
    for key, script, dest, args, name, seed in steps(dist, mates, baseline):
        ts = time.perf_counter()
        receipts[dest.name] = release.invoke(
            dest.name,
            dist / "components" / key / (script + ".py"),
            args,
            dest,
            name,
            seed,
        )
        times[dest.name] = time.perf_counter() - ts
    base = baseline / "7.11"
    folder = path / "7.16"
    ts = time.perf_counter()
    doc = caller16.run(base, mates, dist / "components/79/recruit79", model, folder)
    times["7.16"] = time.perf_counter() - ts
    check(
        [x["sha256"] for x in doc["inputs"]] == start == [digest(p) for p in mates]
        and doc["baseline"] == receipts["7.11"],
        "Changed inputs",
    )
    check(
        doc == json.loads((folder / "zuck716.json").read_bytes())
        and len(doc["outputs"]) == 14
        and all(digest(folder / k) == h for k, h in doc["outputs"].items()),
        "Export verification failed",
    )
    check(release.verify() == MANIFEST, "Release changed")
    if (HERE / "SHA256SUMS").is_file():
        verify(HERE)
    result = dict(
        directory=str(folder),
        version=doc["version"],
        release=MANIFEST,
        baseline=str(base),
        inputs=doc["inputs"],
        mode="direct",
        stages=receipts,
        timings=times,
        receipt_sha256=digest(folder / "zuck716.json"),
    )
    with (path / "run.json").open("x") as f:
        json.dump(result, f, indent=2, sort_keys=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dist", type=Path, required=True)
    p.add_argument("--input-files", nargs=2, type=Path, required=True)
    p.add_argument("--output-folder", type=Path, required=True)
    p.add_argument("--model", type=Path, default=HERE / "models.json.gz")
    args = p.parse_args()
    print(
        json.dumps(
            main(
                args.dist.resolve(),
                [a.resolve() for a in args.input_files],
                args.output_folder.resolve(),
                args.model.resolve(),
            ),
            sort_keys=True,
        )
    )
