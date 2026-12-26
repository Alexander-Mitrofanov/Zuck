#!/usr/bin/env python3
"""Run the pinned stages through 7.11 and apply Zuck 7.17. Optionally reuse a verified baseline."""

# ruff: noqa: E402
import argparse
import json
from pathlib import Path
import platform
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from direct716 import steps, check, launcher, verify, digest, MANIFEST


def main(dist, mates, path, model, base=None):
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
    import caller17

    check(model.is_file() and digest(model) == caller17.MODEL, "Unexpected model")
    release = launcher(dist)
    start = [digest(p) for p in mates]
    check(
        base is None or (base.is_dir() and not path.is_relative_to(base)),
        "Use an independent verified baseline",
    )
    path.mkdir(parents=True, exist_ok=False)
    times = {}
    receipts = {}
    fresh = base is None
    if fresh:
        baseline = path / "baseline"
        baseline.mkdir()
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
    else:
        receipts["7.11"] = digest(base / "zuck711.json")
    folder = path / "7.17"
    ts = time.perf_counter()
    doc = caller17.run(base, mates, dist / "components/79/recruit79", model, folder)
    times["7.17"] = time.perf_counter() - ts
    check(
        [x["sha256"] for x in doc["inputs"]] == start == [digest(p) for p in mates]
        and doc["baseline"] == receipts["7.11"],
        "Changed inputs",
    )
    check(
        doc == json.loads((folder / "zuck717.json").read_bytes())
        and len(doc["outputs"]) == 17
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
        mode="direct" if fresh else "reuse",
        stages=receipts,
        timings=times,
        receipt_sha256=digest(folder / "zuck717.json"),
    )
    with (path / "run.json").open("x") as f:
        json.dump(result, f, indent=2, sort_keys=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist", type=Path, required=True)
    parser.add_argument(
        "--input-files", type=Path, nargs=2, required=True, metavar=("R1", "R2")
    )
    parser.add_argument("--output-folder", type=Path, required=True)
    parser.add_argument("--model", type=Path, default=HERE / "models.json.gz")
    parser.add_argument("--result711", type=Path)
    opt = parser.parse_args()
    print(
        json.dumps(
            main(
                opt.dist.resolve(),
                [p.resolve() for p in opt.input_files],
                opt.output_folder.resolve(),
                opt.model.resolve(),
                opt.result711.resolve() if opt.result711 else None,
            ),
            sort_keys=True,
        )
    )
