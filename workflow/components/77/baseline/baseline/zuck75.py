#!/usr/bin/env python3
"""Score repeat-family and spacer evidence with Zuck 7.5."""

from pathlib import Path
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import confidence as cf

HOME = Path(__file__).resolve().parent
VERSION = "7.5-research"
ARRAY_FIELDS = (
    "family_repeat",
    "confidence",
    "support",
    "purity",
    "strict",
    "size",
    "members_high",
    "repeat_length",
    "mean_length",
    "length_cv",
    "spacer_similarity",
    "repeat_spacer_similarity",
    "unit_period",
    "shared_fraction",
    "complete_fraction",
    "missing_fraction",
)
CALL_FIELDS = (
    "canonical_spacer",
    "confidence",
    "score",
    "strict",
    "individual",
    "purity",
    "rank",
    "families",
    "high_families",
    "peer_retained",
    "junction_fragments",
    "noise_child_witnesses",
)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(path, fields, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def fasta(path):
    lines = path.read_text().splitlines()
    result = set(lines[1::2])
    if len(lines) != 2 * len(result) or not all(h.startswith(">") for h in lines[::2]):
        raise ValueError("Invalid baseline spacer inventory")
    return result


def views(calls, policy):
    return {
        name: {s for s, row in calls.items() if row["score"] >= policy["spacer"][cut]}
        for name, cut in (
            ("supported", "possible"),
            ("high", "high"),
            ("strict", "strict"),
        )
    }


def export(base, out, model):
    data = cf.extract(base)
    policy = model["policy"]
    for target in ("array", "spacer"):
        z = policy[target]
        if not 0 <= z["possible"] <= z["high"] <= z["strict"] <= 1:
            raise ValueError("Invalid confidence thresholds")
    arrays, calls = cf.classify(data, model)
    native = fasta(base / "spacers.fasta")
    if set(calls) != native:
        raise ValueError("Incomplete review inventory")
    subsets = views(calls, policy)
    files = ["arrays.tsv", "spacers.tsv", "members.tsv", "spacers.fasta"]
    shutil.copyfile(base / "spacers.fasta", out / "spacers.fasta")
    owners = {s: [] for s in native}
    for r in sorted(arrays):
        seqs = data["members"][r]
        arrays[r].update(
            family_repeat=r,
            strict=int(arrays[r]["support"] >= policy["array"]["strict"]),
            members_high=len(seqs & subsets["high"]),
            **data["families"][r],
        )
        for s in seqs:
            owners[s].append(r)
    for s, row in calls.items():
        obs = data["individual"][s]
        row.update(
            canonical_spacer=s,
            strict=int(s in subsets["strict"]),
            families=len(owners[s]),
            high_families=sum(arrays[r]["confidence"] == "high" for r in owners[s]),
            **{
                k: obs[k]
                for k in (
                    "peer_retained",
                    "junction_fragments",
                    "noise_child_witnesses",
                )
            },
        )
    write(
        out / "arrays.tsv",
        ARRAY_FIELDS,
        sorted(arrays.values(), key=lambda x: (-x["support"], x["family_repeat"])),
    )
    order = sorted(calls, key=lambda s: (-calls[s]["score"], s))
    write(out / "spacers.tsv", CALL_FIELDS, (calls[s] for s in order))
    write(
        out / "members.tsv",
        ("family_repeat", "canonical_spacer", "family_confidence", "spacer_confidence"),
        (
            dict(
                family_repeat=r,
                canonical_spacer=s,
                family_confidence=arrays[r]["confidence"],
                spacer_confidence=calls[s]["confidence"],
            )
            for s in order
            for r in owners[s]
        ),
    )
    for k, selected in subsets.items():
        filename = k + ".fasta"
        files.append(filename)
        with (out / filename).open("x") as stream:
            for i, s in enumerate(order, 1):
                if s in selected:
                    stream.write(
                        f">z75_{i} confidence={calls[s]['confidence']} score={calls[s]['score']:.6f}\n{s}\n"
                    )
    return dict(
        counts=dict(
            primary=len(native),
            families=len(arrays),
            high_families=sum(row["confidence"] == "high" for row in arrays.values()),
            **{k: len(v) for k, v in subsets.items()},
        ),
        outputs={name: sha(out / name) for name in files},
    )


def run(paths, out):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new or empty output directory")
    model_path = HOME / "confidence.json"
    manifest = (HOME / "SHA256SUMS").read_text().splitlines()
    if sha(model_path) + "  confidence.json" not in manifest:
        raise ValueError("Confidence model digest mismatch")
    model = json.loads(model_path.read_text())
    inputs = [dict(path=str(p), sha256=sha(p)) for p in paths]
    base = out / "v74"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HOME / "baseline/zuck74.py"),
            "--input-files",
            *map(str, paths),
            "--output-folder",
            str(base),
        ],
        check=True,
        stdout=sys.stderr,
    )
    info = json.loads((base / "zuck74.json").read_text())
    if (
        info["inputs"] != inputs
        or info["version"] != "7.4-research"
        or info["policy"] != dict(candidate=False, primary=[], precision=True)
    ):
        raise ValueError("Unexpected baseline")
    result = export(base, out, model)
    if inputs != [dict(path=str(p), sha256=sha(p)) for p in paths]:
        raise ValueError("Input drift")
    summary = dict(
        version=VERSION,
        inputs=inputs,
        regime=info["regime"],
        limits=info["limits"],
        baseline_sha256=sha(base / "zuck74.json"),
        policy=model["policy"],
        code_sha256={
            p.name: sha(p) for p in HOME.iterdir() if p.suffix in (".py", ".json")
        },
        **result,
    )
    (out / "zuck75.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument("--input-files", type=Path, nargs="+", required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    paths = [p.absolute() for p in args.input_files]
    if len(paths) not in (1, 2) or not all(p.is_file() for p in paths):
        parser.error("Supply one or two ordered FASTQs")
    try:
        run(paths, args.output_folder.resolve())
    except (ValueError, OSError, subprocess.CalledProcessError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
