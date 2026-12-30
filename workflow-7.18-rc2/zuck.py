#!/usr/bin/env python3
"""Zuck for Linux x86-64. Select a recovery policy explicitly for uniform paired short reads."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import signal
import subprocess
import sys
import tempfile
import zlib

HOME = Path(__file__).resolve().parent
PARTS = HOME / "components"
ENGINE = PARTS / "recovery"
VERSION = "7.18-rc2"
CLASSIC = ("joint", "replicated", "phase", "observed")
NEW = {"short125": "short125", "recovery-joint": "joint"}
FINAL = "7.18"
FILES = {
    "links.tsv",
    "decisions.json",
    "run.json",
    "spacers.fasta",
    "repeats.fasta",
    "review_spacers.fasta",
}
PROGRAMS = {
    "Zuck",
    "zuck-kmer-spectrum",
    "scan78",
    "recruit79",
    "rapid17",
    "rapid18",
    "seed19",
    "evidence20",
}
ROOT_FILES = {
    "README.md",
    "RELEASE.md",
    "LICENSE.txt",
    "UPSTREAM.md",
    "BUILD.json",
    "components.json",
    "zuck.py",
}


def need(ok, why):
    if not ok:
        raise ValueError(why)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open("rb") as f:
        return json.load(f)


def verify():
    manifest = HOME / "SHA256SUMS"
    need(
        not manifest.is_symlink() and manifest.is_file(),
        "Missing distribution manifest",
    )
    listed = {}
    for line in manifest.read_text("ascii").splitlines():
        digest, name = line.split("  ", 1)
        p = HOME / name
        need(
            name not in listed
            and p.is_relative_to(HOME)
            and p.resolve() == p
            and p.is_file()
            and not p.is_symlink()
            and sha(p) == digest,
            "Missing or changed package file " + name,
        )
        listed[name] = digest
    need(PARTS.is_dir() and not PARTS.is_symlink(), "Missing components directory")
    actual = set(ROOT_FILES)
    for p in PARTS.rglob("*"):
        need(not p.is_symlink(), "Unexpected link in components")
        if not p.is_dir():
            actual.add(str(p.relative_to(HOME)))
    need(set(listed) == actual, "Incomplete or unexpected package files")
    build = read(HOME / "BUILD.json")
    config = read(HOME / "components.json")
    need(
        build["version"] == config["version"] == VERSION
        and build["packaged_selector"] == listed["components/recovery/schedule97.py"]
        and config["recovery"]["recovery-table93.json.gz"]
        == listed["components/recovery/recovery-table93.json.gz"],
        "Release or model mismatch",
    )
    binaries = build["native"]
    need(
        len(binaries) == len(PROGRAMS) and {Path(k).name for k in binaries} == PROGRAMS,
        "Native program inventory",
    )
    for p, h in binaries.items():
        need(
            listed.get(p) == h and os.access(HOME / p, os.X_OK),
            "Missing execute permission or program " + p,
        )
    return sha(manifest)


def fasta(path, label, words):
    with path.open("x", encoding="ascii", newline="\n") as out:
        for i, s in enumerate(sorted(words), 1):
            print(f">z718_{label}_{i}", s, sep="\n", file=out)


def inventories(folder):
    with (folder / "links.tsv").open(encoding="ascii", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        need(next(rows, None) == ["repeat", "spacer"], "Invalid link header")
        pairs = [tuple(row) for row in rows]
    need(
        pairs == sorted(set(pairs))
        and all(
            len(row) == 2 and all(x and not x.strip("ACGTN") for x in row)
            for row in pairs
        ),
        "Invalid or duplicate association",
    )
    repeats = {r for r, _ in pairs}
    words = {s for _, s in pairs}
    rejected = set()
    calls = set(pairs)
    for s, (_, hits, total, used, owners) in read(folder / "decisions.json").items():
        need(
            s
            and not s.strip("ACGTN")
            and 0 <= hits <= total
            and owners
            and used is (s in words)
            and (not used or all((r, s) in calls for r in owners)),
            "Inconsistent recovery decision",
        )
        if not used:
            rejected.add(s)
    groups = {"repeat": repeats, "spacer": words, "review_spacer": rejected}
    return groups, dict(
        repeats=len(repeats),
        spacers=len(words),
        links=len(pairs),
        review_spacers=len(rejected),
    )


def processed_inputs(files, tmp):
    decoded = []
    for i, src in enumerate(files, 1):
        with src.open("rb") as f:
            compressed = f.read(2) == b"\x1f\x8b"
        if compressed:
            dst = tmp / f"R{i}.fastq"
            with gzip.open(src, "rb") as source, dst.open("xb") as target:
                shutil.copyfileobj(source, target, 1024 * 1024)
            decoded.append(dst)
        else:
            decoded.append(src)
    return decoded


def supervise(command, log):
    """Keep the decoded input files alive until the selector has drained its workers."""
    interrupted = []
    saved = {}

    def cancel(number, frame):
        interrupted.append(number)

    try:
        for sig in (signal.SIGINT, signal.SIGTERM):
            saved[sig] = signal.signal(sig, cancel)
        with log.open("xb") as stream:
            need(not interrupted, "Recovery cancelled before startup")
            task = subprocess.run(
                command,
                stdout=stream,
                stderr=subprocess.STDOUT,
                stdin=subprocess.DEVNULL,
            )
    finally:
        for sig, old in saved.items():
            signal.signal(sig, old)
    need(not interrupted, "Recovery cancelled. See " + str(log))
    return task


def run_selected(files, out, policy, package, *, overlap=False):
    raw = [dict(path=str(p), sha256=sha(p)) for p in files]
    out.mkdir(parents=True, exist_ok=False)
    final = out / FINAL
    with tempfile.TemporaryDirectory(prefix="zuck-input-") as tmp:
        plain = processed_inputs(files, Path(tmp))
        decoded = [sha(p) for p in plain]
        need(len(set(decoded)) == 2, "The decoded mates are identical")
        cmd = [
            sys.executable,
            "-IB",
            ENGINE / "schedule97.py",
            "--policy",
            NEW[policy],
            "--input-files",
            *plain,
            "--additions",
            PARTS / "additions",
            "--seven",
            PARTS / "717",
            "--dist",
            PARTS / "712",
            "--table",
            ENGINE / "recovery-table93.json.gz",
            "--output",
            final,
        ]
        if overlap:
            cmd.append("--overlap-stages")
        log = out / "recovery.log"
        task = supervise(cmd, log)
        if task.returncode:
            with log.open("rb") as f:
                f.seek(max(0, log.stat().st_size - 2000))
                detail = f.read().decode("utf-8", "replace").strip().splitlines()
            hint = detail[-1] if detail else "No diagnostic returned"
            raise ValueError(
                f"Recovery failed. {hint}. Check {log} and any stage logs."
            )
        record = read(final / "run.json")
        need(
            record == read(log)
            and record["execution"]["overlap_requested"] is overlap
            and record["inputs"] == decoded
            and decoded == [sha(p) for p in plain],
            "The selected command or decoded inputs changed",
        )
    groups, counts = inventories(final)
    for kind, words in groups.items():
        fasta(final / (kind + "s.fasta"), kind, words)
    additional = read(final / "additions" / "run.json")
    need(
        [v["sha256"] for v in raw] == [sha(p) for p in files]
        and additional["inputs"] == decoded
        and additional["pairs"] == record["pairs"],
        "An input changed during processing",
    )
    report = dict(
        version=VERSION,
        result=FINAL,
        package_sha256=package,
        policy=policy,
        method=record["method"],
        inputs=raw,
        decoded_sha256=decoded,
        width=record["width"],
        pairs=record["pairs"],
        counts=counts,
        warnings=additional["warnings"],
        outputs={f: sha(final / f) for f in sorted(FILES)},
    )
    validate(out, report, package)
    need(verify() == package, "Distribution changed while running")
    partial = out / "run.json.tmp"
    with partial.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    partial.rename(out / "run.json")
    return report


def validate(out, doc, package):
    need(
        doc["version"] == VERSION
        and doc["package_sha256"] == package
        and doc["policy"] in NEW
        and doc["result"] == FINAL
        and set(doc["outputs"]) == FILES,
        "Unexpected recovery result",
    )
    p = out / FINAL
    need(p.is_dir() and not p.is_symlink(), "Missing output folder")
    for name in FILES:
        f = p / name
        need(
            f.is_file() and not f.is_symlink() and sha(f) == doc["outputs"][name],
            "Missing or changed result " + name,
        )
    rec = read(p / "run.json")
    expect_joint = doc["policy"] == "recovery-joint" or doc["width"] <= 125
    groups, counts = inventories(p)
    execution = rec["execution"]
    requested = execution["overlap_requested"]
    expected = ("overlap" if requested else "serial") if expect_joint else "single"
    need(
        type(requested) is bool
        and execution["schedule"] == expected
        and set(rec["seconds"])
        == ({"additions", "seven"} if expect_joint else {"additions"})
        and all(0 < t <= execution["wall_seconds"] for t in rec["seconds"].values()),
        "Inconsistent recovery schedule",
    )
    need(
        100 <= doc["width"] <= 150
        and rec["policy"] == NEW[doc["policy"]]
        and rec["method"]
        == doc["method"]
        == ("Joint recovery" if expect_joint else "Rapid recovery")
        and rec["script"] == sha(ENGINE / "schedule97.py")
        and rec["table"] == sha(ENGINE / "recovery-table93.json.gz")
        and rec["inputs"] == doc["decoded_sha256"]
        and rec["pairs"] == doc["pairs"] > 0
        and rec["width"] == doc["width"]
        and counts == doc["counts"]
        and rec["links"] == counts["links"]
        and rec["words"] == counts["spacers"]
        and rec["outputs"]
        == {k: doc["outputs"][k] for k in ("links.tsv", "decisions.json")},
        "Result and selector disagree",
    )
    for name, words in groups.items():
        expected = "".join(
            f">z718_{name}_{i}\n{s}\n" for i, s in enumerate(sorted(words), 1)
        )
        need(
            (p / (name + "s.fasta")).read_bytes() == expected.encode("ascii"),
            "Mismatched FASTA " + name,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument(
        "--verify", action="store_true", help="verify the extracted package"
    )
    parser.add_argument(
        "--verify-result",
        type=Path,
        metavar="DIR",
        help="check a completed 7.18 recovery result",
    )
    parser.add_argument(
        "--overlap-stages",
        action="store_true",
        help="allow concurrent parent commands for Joint recovery (uses more resources)",
    )
    parser.add_argument("--input-files", nargs=2, type=Path, metavar=("R1", "R2"))
    parser.add_argument(
        "--output-folder", type=Path, help="new directory for the results"
    )
    parser.add_argument(
        "--policy",
        choices=(*NEW, *CLASSIC),
        help="short125 selects by read length, recovery-joint always runs both searches. The default is 7.12 joint.",
    )
    parser.add_argument(
        "--result711",
        type=Path,
        help="reuse a 7.11 baseline with a classic 7.12 policy",
    )
    args = parser.parse_args()
    if (
        sys.version_info < (3, 11)
        or sys.platform != "linux"
        or platform.machine() != "x86_64"
    ):
        parser.error("Use Linux x86-64 with Python 3.11 or later")
    if args.verify or args.verify_result:
        if (args.verify and args.verify_result) or any(
            (
                args.input_files,
                args.output_folder,
                args.policy,
                args.result711,
                args.overlap_stages,
            )
        ):
            parser.error("Run each verification option by itself")
        h = verify()
        if args.verify:
            print("Verified Zuck", VERSION, "SHA256SUMS", h)
        else:
            validate(args.verify_result, read(args.verify_result / "run.json"), h)
            print("Verified Zuck", VERSION, "recovery result", args.verify_result)
        return
    if not args.input_files or not args.output_folder:
        parser.error("--input-files R1 R2 and --output-folder are required")
    if args.overlap_stages and args.policy not in NEW:
        parser.error("--overlap-stages applies only to recovery policies")
    if args.policy in NEW and args.result711:
        parser.error("--result711 applies only to classic 7.12 policies")
    files = [f.resolve() for f in args.input_files]
    need(
        all(f.is_file() for f in files) and not files[0].samefile(files[1]),
        "Provide two distinct FASTQ files",
    )
    out = args.output_folder.resolve()
    need(
        not args.output_folder.is_symlink()
        and not out.exists()
        and not out.is_relative_to(PARTS),
        "Use a fresh output directory outside components",
    )
    package = verify()
    if args.policy in NEW:
        report = run_selected(
            files, out, args.policy, package, overlap=args.overlap_stages
        )
        print(json.dumps(report, sort_keys=True, allow_nan=False))
    else:
        # Keep the original CLI, output structure and completion record for existing workflows.
        cmd = [
            sys.executable,
            "-IB",
            PARTS / "712" / "zuck.py",
            "--input-files",
            *files,
            "--output-folder",
            out,
            "--policy",
            args.policy or "joint",
        ]
        if args.result711:
            cmd.extend(["--result711", args.result711.resolve()])
        raise SystemExit(subprocess.run(cmd, stdin=subprocess.DEVNULL).returncode)


if __name__ == "__main__":
    try:
        main()
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        EOFError,
        csv.Error,
        zlib.error,
    ) as error:
        raise SystemExit("Zuck error: " + str(error)) from None
