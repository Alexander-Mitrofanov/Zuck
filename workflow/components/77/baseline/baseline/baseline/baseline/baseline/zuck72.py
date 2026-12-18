#!/usr/bin/env python3
"""Run the pinned 7.1 research caller, then audit families and fragment evidence."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import zuck_fragments
import zuck_period

HOME = Path(__file__).resolve().parent
VERSION = "7.2-research"
VIEWS = {
    "primary": "spacers.fasta",
    "inclusive": "inclusive.fasta",
    "period": "period_only.fasta",
    "error": "error_only.fasta",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fasta(path):
    lines = path.read_text().splitlines()
    inventory = set(lines[1::2])
    if len(lines) != 2 * len(inventory) or any(
        not h.startswith(">") for h in lines[::2]
    ):
        raise ValueError(f"Expected distinct single-line spacer records in {path}")
    return inventory


def audit(entries, native, paths):
    periods = zuck_period.evaluate(entries, native)
    errors = zuck_fragments.evaluate(entries, native, paths)
    if set(periods) != native or set(errors) != native:
        raise ValueError("Incomplete audit")
    rows = []
    result = {name: set() for name in VIEWS}
    for s in sorted(native):
        p, e = periods[s], errors[s]
        keep = not (p["period_flag"] or e["error_flag"])
        result["inclusive"].add(s)
        if keep:
            result["primary"].add(s)
        if not p["period_flag"]:
            result["period"].add(s)
        if not e["error_flag"]:
            result["error"].add(s)
        rows.append(dict(canonical_spacer=s, retained=int(keep), **p, **e))
    return rows, result


def run(reads, out):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new or empty output directory")
    base = out / "v71"
    release = HOME / "baseline"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(release / "zuck71.py"),
            "--input-files",
            *map(str, reads),
            "--output-folder",
            str(base),
        ],
        check=True,
        stdout=sys.stderr,
    )
    info = json.loads((base / "zuck71.json").read_text())
    inputs = [dict(path=str(p), sha256=sha(p)) for p in reads]
    if info["version"] != "7.1-research" or info["inputs"] != inputs:
        raise ValueError("Wrong baseline version or inputs")
    native = fasta(base / "spacers.fasta")
    raw = table(base / "native70/read_first_entries.tsv")
    if len(native) != info["counts"]["primary"] or native != {
        r["canonical_spacer"] for r in table(base / "review.tsv") if int(r["primary"])
    }:
        raise ValueError("7.1 primary inventory mismatch")
    rows, views = audit(raw, native, reads)
    with (out / "decisions.tsv").open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            (
                "canonical_spacer",
                "retained",
                *zuck_period.FIELDS,
                *zuck_fragments.FIELDS,
            ),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    for name, file in VIEWS.items():
        with (out / file).open("x") as f:
            for i, s in enumerate(sorted(views[name]), 1):
                f.write(f">spacer_{i}\n{s}\n")
    summary = dict(
        version=VERSION,
        inputs=inputs,
        regime=info["regime"],
        baseline_sha256=sha(base / "zuck71.json"),
        code_sha256={
            k: sha(HOME / k)
            for k in ("zuck72.py", "zuck_period.py", "zuck_fragments.py")
        },
        counts={name: len(types) for name, types in views.items()},
        outputs={k: sha(out / k) for k in [*VIEWS.values(), "decisions.tsv"]},
    )
    rendered = json.dumps(summary, indent=2, sort_keys=True)
    (out / "zuck72.json").write_text(rendered + "\n")
    print(rendered)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument("--input-files", type=Path, nargs="+", required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    reads = [p.absolute() for p in args.input_files]
    if len(reads) not in (1, 2) or not all(p.is_file() for p in reads):
        parser.error("Provide one or two FASTQ files")
    try:
        run(reads, args.output_folder.resolve())
    except (ValueError, OSError, subprocess.CalledProcessError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
