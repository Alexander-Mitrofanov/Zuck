#!/usr/bin/env python3
"""Run Zuck 7.1 research discovery and retain all the evidence for review."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import zuck_quality as quality
import zuck_review as review

HOME = Path(__file__).resolve().parent
VERSION = "7.1-research"
INVENTORIES = ("primary", "strict", "ml", "local")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def entries(folder):
    rows = table(folder / "read_first_entries.tsv")
    raw = (folder / "read_first_spacers.fasta").read_text().splitlines()
    inventory = {r["canonical_spacer"] for r in rows}
    metadata = json.loads((folder / "run_manifest.json").read_text())
    if (
        len(raw) != 2 * len(inventory)
        or set(raw[1::2]) != inventory
        or any(not h.startswith(">") for h in raw[0::2])
        or metadata["counts"]["read_first_combined_spacer_types"] != len(inventory)
    ):
        raise ValueError("Inconsistent discovery outputs")
    return rows


def inventories(rows, reads, regime):
    evidence = review.evaluate(rows, regime)
    flags = quality.evaluate(rows, reads)
    result = {k: set() for k in INVENTORIES}
    for s, row in evidence.items():
        row.update(flags[s])
        primary = not row["q30_flag"]
        corroborated = row["ml_review"].startswith("review_") and (
            (row["off_panel_score"] >= 0.5 and row["sparse15"])
            or (row["absent_score"] >= 0.5 and row["weaker_neighbor"])
        )
        row.update(
            primary=int(primary),
            strict=int(primary and not row["sparse15"]),
            ml=int(primary and not corroborated),
            local=int(primary),
        )
        for k in INVENTORIES:
            if row[k]:
                result[k].add(s)
    return result, evidence


def local_proposals(folder, native, reads):
    rows = entries(folder)
    support = {
        r["family_repeat"]: (int(r["templates"]), int(r["contexts"]))
        for r in table(folder / "read_first_families.tsv")
    }
    ranked = review.evaluate(rows, "mixed")
    flags = quality.evaluate(rows, reads)
    for r in rows:
        s = r["canonical_spacer"]
        if s in native or r["origin"] != "sparse_junction":
            continue
        n, c = support.get(r["family_repeat"], (0, 0))
        keep = (
            2 <= n <= 12
            and c >= 2
            and ranked[s]["family_count"] == 1
            and not ranked[s]["shared15"]
            and not flags[s]["q30_flag"]
        )
        yield dict(
            canonical_spacer=s,
            family_repeat=r["family_repeat"],
            family_templates=n,
            contexts=c,
            shared15=ranked[s]["shared15"],
            q30_flag=flags[s]["q30_flag"],
            admitted=int(keep),
        )


def write_table(path, columns, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=columns, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def run(reads, out, rescue):
    core = HOME / "core"
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Choose a new or empty output folder")
    inputs = [{"path": str(p), "sha256": digest(p)} for p in reads]
    native = out / "native70"
    command = [
        sys.executable,
        "-B",
        str(core / "zuck_depth.py"),
        "adaptive",
        "--input-files",
        *map(str, reads),
        "--output-folder",
        str(native),
    ]
    subprocess.run(command, stdout=sys.stderr, check=True)
    route = json.loads((native / "coverage_routing.json").read_text())
    regime = route["regime"]
    if route["routing"]["native_exit_status"] != 0:
        raise ValueError("Discovery incomplete")
    result, evidence = inventories(entries(native), reads, regime)
    fields = [
        "canonical_spacer",
        *review.OUTPUT_FIELDS,
        *quality._blank(""),
        *INVENTORIES,
    ]
    write_table(
        out / "review.tsv",
        fields,
        (dict(canonical_spacer=s, **row) for s, row in evidence.items()),
    )
    second = rescue and regime == "mixed"
    if second:
        other = out / "local_raw"
        subprocess.run(
            [
                str(core / "Zuck"),
                "--settings",
                str(core / "v7.0.conf"),
                "--input-files",
                *map(str, reads),
                "--output-folder",
                str(other),
                "--read-first-shallow-rescue",
                "true",
                "--read-first-family-admission",
                "true",
                "--read-first-sparse-junctions",
                "true",
            ],
            stdout=sys.stderr,
            check=True,
        )
        proposals = list(local_proposals(other, evidence, reads))
        write_table(
            out / "local_review.tsv",
            [
                "canonical_spacer",
                "family_repeat",
                "family_templates",
                "contexts",
                "shared15",
                "q30_flag",
                "admitted",
            ],
            proposals,
        )
        result["local"].update(
            r["canonical_spacer"] for r in proposals if r["admitted"]
        )
    for k, types in result.items():
        path = out / ("spacers.fasta" if k == "primary" else k + "_spacers.fasta")
        with path.open("x") as stream:
            for i, s in enumerate(sorted(types), 1):
                stream.write(f">spacer_{i}\n{s}\n")
    files = [
        "zuck71.py",
        "zuck_quality.py",
        "zuck_review.py",
        "model.json",
        "core/Zuck",
        "core/zuck-kmer-spectrum",
        "core/v7.0.conf",
        "core/zuck_depth.py",
        "core/zuck_depth_model.py",
    ]
    summary = dict(
        version=VERSION,
        inputs=inputs,
        regime=regime,
        local_requested=rescue,
        local_ran=second,
        native=len(evidence),
        counts={k: len(v) for k, v in result.items()},
        sha256={k: digest(HOME / k) for k in files},
    )
    text = json.dumps(summary, indent=2, sort_keys=True)
    (out / "zuck71.json").write_text(text + "\n")
    print(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument("--input-files", type=Path, nargs="+", required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    parser.add_argument(
        "--local-rescue",
        action="store_true",
        help="Try local family recovery on predicted mixed libraries",
    )
    args = parser.parse_args()
    if len(args.input_files) not in (1, 2) or not all(
        p.is_file() for p in args.input_files
    ):
        parser.error("Provide one or two FASTQ files")
    try:
        run(
            [p.absolute() for p in args.input_files],
            args.output_folder.resolve(),
            args.local_rescue,
        )
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
