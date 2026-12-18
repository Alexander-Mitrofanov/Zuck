#!/usr/bin/env python3
"""Run the pinned 7.6 engine and assess linked support for direct competitors."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

HOME = Path(__file__).resolve().parent
VERSION = "7.7-research"
sys.path.insert(0, str(HOME / "baseline"))
import resolve77 as core  # noqa: E402


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def select(base, folder, paths, info, policy):
    data = core.load(base)
    limited = bool(info["limit"] or any(info["limits"].values()))
    evidence, limit = core.links(*data, paths, limited=limited)
    audit = core.decide(evidence, policy, limit)
    drop = core.removed(audit)
    if set(audit) != data[0] or len(audit) != info["counts"]["competition"]:
        raise ValueError("Inconsistent 7.6 competition inventory")
    if (limited or limit) and drop:
        raise ValueError("Incomplete linkage evidence")
    with (folder / "linkage.tsv").open("x", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=core.FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(audit.values())
    lines = (base / "competition.fasta").read_text().splitlines()
    with (folder / "linked.fasta").open("x") as f:
        for name, seq in zip(lines[::2], lines[1::2], strict=True):
            if seq not in drop:
                f.write(name + "\n" + seq + "\n")
    shutil.copyfile(base / "spacers.fasta", folder / "spacers.fasta")
    return dict(
        limit=limit,
        counts=dict(
            previous=len(audit), withheld=len(drop), linked=len(audit) - len(drop)
        ),
        outputs={
            name: sha(folder / name)
            for name in ("spacers.fasta", "linked.fasta", "linkage.tsv")
        },
    )


def run(paths, out):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new or empty output directory")
    for line in (HOME / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if sha(HOME / name) != digest:
            raise ValueError("Package drift " + name)
    policy = json.loads((HOME / "policy.json").read_text())
    inputs = [dict(path=str(p), sha256=sha(p)) for p in paths]
    base = out / "v76"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HOME / "baseline/zuck76.py"),
            "--input-files",
            *map(str, paths),
            "--output-folder",
            str(base),
        ],
        check=True,
        stdout=sys.stderr,
    )
    info = json.loads((base / "zuck76.json").read_text())
    if (
        info["version"] != "7.6-research"
        or info["inputs"] != inputs
        or info["policy"] != policy["baseline"]
    ):
        raise ValueError("Different baseline or inputs")
    for name, digest in info["outputs"].items():
        if sha(base / name) != digest:
            raise ValueError("Incomplete 7.6 output")
    results = select(base, out, paths, info, policy["rule"])
    if inputs != [dict(path=str(p), sha256=sha(p)) for p in paths]:
        raise ValueError("Read inputs changed")
    summary = dict(
        version=VERSION,
        inputs=inputs,
        regime=info["regime"],
        limits=info["limits"],
        baseline_sha256=sha(base / "zuck76.json"),
        policy=policy,
        code_sha256={
            p.name: sha(p) for p in HOME.iterdir() if p.suffix in (".py", ".json")
        },
        **results,
    )
    with (out / "zuck77.json").open("x") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument("--input-files", type=Path, nargs="+", required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    paths = [p.absolute() for p in args.input_files]
    if len(paths) not in (1, 2) or not all(p.is_file() for p in paths):
        parser.error("Provide one FASTQ or an ordered pair")
    try:
        run(paths, args.output_folder.resolve())
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
