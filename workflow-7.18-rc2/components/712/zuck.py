#!/usr/bin/env python3
"""Zuck 7.12 research distribution for paired short reads."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

VERSION = "7.12-research"
HOME = Path(__file__).resolve().parent
POLICIES = ("joint", "replicated", "phase", "observed")
EXPORTS = {
    "links.tsv",
    "decisions.json",
    "spacers.fasta",
    "repeats.fasta",
    "review_spacers.fasta",
    "review_repeats.fasta",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify():
    manifest = HOME / "SHA256SUMS"
    expected = set()
    for line in manifest.read_text().splitlines():
        digest, name = line.split("  ", 1)
        p = HOME / name
        require(
            p.resolve().is_relative_to(HOME)
            and p not in expected
            and not p.is_symlink()
            and p.is_file()
            and sha(p) == digest,
            "Invalid package file: " + name,
        )
        expected.add(p)
    actual = {p for p in (HOME / "components").rglob("*") if not p.is_dir()}
    require(
        bool(actual)
        and actual == {p for p in expected if p.is_relative_to(HOME / "components")}
        and {HOME / "zuck.py", HOME / "components.json"} <= expected,
        "Incomplete or unexpected package files",
    )
    for p in actual:
        if p.name in {"Zuck", "zuck-kmer-spectrum", "scan78", "recruit79"}:
            require(os.access(p, os.X_OK), f"Missing execute permission: {p}")
    return sha(manifest)


def invoke(name, script, args, folder, receipt, seed):
    print("Running " + name, file=sys.stderr, flush=True)
    env = dict(
        os.environ,
        PYTHONNOUSERSITE="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONHASHSEED=str(seed),
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="4",
        OMP_THREAD_LIMIT="4",
        MKL_NUM_THREADS="1",
    )
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    with (folder.parent / (folder.name + ".log")).open("xb") as log:
        proc = subprocess.run(
            [sys.executable, "-s", "-B", script, *args],
            cwd=folder.parent,
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    if proc.returncode:
        raise ValueError(f"{name} failed ({proc.returncode}). See {log.name}")
    return sha(folder / receipt)


def run(files, out, policy, source, digest):
    require(
        sys.platform == "linux" and platform.machine() == "x86_64",
        "Linux x86-64 required",
    )
    require(
        all(p.is_file() for p in files) and not files[0].samefile(files[1]),
        "Supply two distinct, ordered FASTQ files",
    )
    require(
        not out.is_relative_to(HOME / "components"), "Keep results outside components/"
    )
    if source:
        require(
            (source / "zuck711.json").is_file() and not out.is_relative_to(source),
            "Provide a completed 7.11 directory and a separate output directory",
        )
    inputs = [dict(path=str(p), sha256=sha(p)) for p in files]
    out.mkdir(parents=True, exist_ok=False)
    base = HOME / "components"
    mates = ["--input-files", *files]
    recruit = ["--recruit79", base / "79" / "recruit79"]
    receipts = {}
    if source is None:
        a, b, c, ml, t, source = (
            out / x for x in ("7.7", "7.8", "7.9", "standalone", "7.10", "7.11")
        )
        common = ["--zuck-results", a]
        steps = [
            ("77", "zuck77", a, [*mates, "--output-folder", a], "zuck77.json", 77),
            (
                "78",
                "classify78",
                b,
                [*common, *mates, "--output-folder", b],
                "zuck78.json",
                78,
            ),
            (
                "79",
                "zuck79",
                c,
                [*common, "--classified", b, *mates, "--output-folder", c],
                "zuck79.json",
                79,
            ),
            (
                "ml",
                "council",
                ml,
                [
                    "--result77",
                    a,
                    "--result78",
                    b,
                    "--result79",
                    c,
                    "--standalone",
                    "--output",
                    ml,
                ],
                "council.json",
                86,
            ),
            (
                "710",
                "zuck710",
                t,
                ["--result79", c, "--standalone", ml, *mates, *recruit, "--output", t],
                "zuck710.json",
                710,
            ),
            (
                "711",
                "zuck711",
                source,
                ["--result710", t, *mates, *recruit, "--output", source],
                "zuck711.json",
                711,
            ),
        ]
        for key, script, dest, args, receipt, seed in steps:
            receipts[dest.name] = invoke(
                dest.name, base / key / (script + ".py"), args, dest, receipt, seed
            )
    else:
        receipts["7.11"] = sha(source / "zuck711.json")

    final = out / "7.12"
    receipts["7.12"] = invoke(
        "7.12",
        base / "712" / "zuck712.py",
        [
            "--result711",
            source,
            *mates,
            *recruit,
            "--policy",
            policy,
            "--output",
            final,
        ],
        final,
        "zuck712.json",
        712,
    )
    result = json.loads((final / "zuck712.json").read_bytes())
    original = [x["sha256"] for x in inputs]
    require(
        result["version"] == VERSION
        and result["policy"] == policy
        and result["baseline"] == receipts["7.11"]
        and [x["sha256"] for x in result["inputs"]]
        == original
        == [sha(p) for p in files],
        "Unexpected baseline, policy or input identity",
    )
    require(
        set(result["outputs"]) == EXPORTS
        and all(sha(final / k) == h for k, h in result["outputs"].items()),
        "Output mismatch",
    )
    chosen = json.loads((final / "decisions.json").read_bytes())["chosen"]
    require(verify() == digest, "Distribution changed during the run")
    report = dict(
        version=VERSION,
        policy=policy,
        inputs=inputs,
        package_sha256=digest,
        previous=str(source),
        receipt_sha256=receipts,
        counts=dict(
            spacers=len(chosen["spacer"]),
            repeats=len(chosen["repeat"]),
            edits=len(chosen["spacer_map"]),
        ),
        result="7.12",
    )
    tmp = out / "run.json.tmp"
    with tmp.open("x") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    tmp.rename(out / "run.json")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="check the extracted distribution and exit",
    )
    parser.add_argument("--input-files", nargs=2, type=Path, metavar=("R1", "R2"))
    parser.add_argument(
        "--output-folder", type=Path, help="new directory for all stages"
    )
    parser.add_argument(
        "--result711",
        type=Path,
        help="reuse frozen 7.11 results with the original mates",
    )
    parser.add_argument(
        "--policy", choices=POLICIES, help="7.12 policy (default: joint)"
    )
    args = parser.parse_args()
    if sys.version_info < (3, 11):
        parser.error("Use Python 3.11 or later")
    if args.verify and any(
        (args.input_files, args.output_folder, args.result711, args.policy)
    ):
        parser.error("Use --verify by itself")
    if not args.verify and not (args.input_files and args.output_folder):
        parser.error("--input-files R1 R2 and --output-folder are required")
    try:
        digest = verify()
        if args.verify:
            print("Verified Zuck " + VERSION + " SHA256SUMS " + digest)
            return
        report = run(
            [p.resolve() for p in args.input_files],
            args.output_folder.resolve(),
            args.policy or "joint",
            args.result711.resolve() if args.result711 else None,
            digest,
        )
        print(json.dumps(report, sort_keys=True))
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
