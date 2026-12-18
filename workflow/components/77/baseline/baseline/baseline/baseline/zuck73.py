#!/usr/bin/env python3
"""Call spacers with the frozen Zuck 7.2 package and the selected 7.3 policy."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys


HOME = Path(__file__).resolve().parent
VERSION = "7.3-research"
VIEWS = {
    "primary": "spacers.fasta",
    "inclusive": "inclusive.fasta",
    "baseline": "v72/spacers.fasta",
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


PRIMARY = ("clip", "mate", "partial", "tail", "polish", "strict")
EXPERIMENTS = (
    "precision",
    "full",
    "siblings",
    "asymmetry",
    "small",
    "triplet",
    "rotation",
    "threshold",
)
MODULES = {
    "noise": ("zuck_noise", {"clip", "mate", "precision", "full"}),
    "rescue": ("zuck_rescue", {"partial", "tail"}),
    "polish": ("zuck_polish", {"polish", "strict"}),
    "context": (
        "zuck_context",
        {"precision", "siblings", "asymmetry", "small", "triplet", "rotation"},
    ),
    "rank": ("zuck_rank", {"rank", "threshold"}),
}


def read(path):
    return json.loads(path.read_text())


def keyed(path):
    rows = table(path)
    result = {r["canonical_spacer"]: r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate evidence in {path}")
    return result


def writer(path, fields, rows):
    with path.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def selections(policy):
    enabled = set(policy["primary"])
    if enabled - set(PRIMARY) or {"polish", "strict"} <= enabled:
        raise ValueError("Invalid 7.3 policy")
    if policy["precision"]:
        enabled.add("precision")
    if policy["rank"]:
        enabled.add("rank")
    if policy["candidate"]:
        enabled.update((*PRIMARY, *EXPERIMENTS, "rank"))
    return enabled


def combine(native, changes, enabled):
    """Apply all operations to the same parent set. Do not cascade exclusions."""
    enabled = set(enabled)
    remove, add = set(), set()
    for name in sorted(enabled):
        delta = changes[name]
        r = set(delta["remove"])
        a = set(delta["add"])
        if r - native or a & native or r & set(delta.get("parents", ())):
            raise ValueError("Inconsistent delta " + name)
        remove.update(r)
        add.update(a)
    for name in enabled:
        if remove.intersection(changes[name].get("parents", ())):
            raise ValueError("Suppression removed the proposed parent")
    return (native - remove) | add


def audit(base, reads, out, policy, regime):
    import importlib

    native = fasta(base / "spacers.fasta")
    previous = keyed(base / "decisions.tsv")
    review = keyed(base / "v71/review.tsv")
    if (
        native != {s for s, r in previous.items() if int(r["retained"])}
        or not native <= review.keys()
    ):
        raise ValueError("Inconsistent baseline")
    entries = table(base / "v71/native70/read_first_entries.tsv")
    active = selections(policy)
    chosen = policy["primary"]
    sys.path.insert(0, str(HOME / "baseline"))
    modules = {
        k: importlib.import_module(name)
        for k, (name, arms) in MODULES.items()
        if active & arms
    }
    outputs = []
    changes = {k: {"add": [], "remove": []} for k in sorted(active - {"rank"})}
    evidence = {}
    limits = {}
    observations = {}
    consumers = {
        k: module.consumer(
            entries, native, reads, regime if k == "rescue" else previous
        )
        for k, module in modules.items()
        if k in ("noise", "rescue", "polish")
    }
    if consumers:
        from zuck_stream import scan

        observations = scan(reads, consumers)
    for name in ("noise", "polish", "context", "rescue"):
        if name not in modules:
            continue
        module = modules[name]
        if name == "rescue":
            rows = observations[name]
            fields = module.FIELDS
            for r in rows:
                if int(r["accepted"]) and r["mode"] in changes:
                    changes[r["mode"]]["add"].append(r["canonical_spacer"])
        else:
            if name == "context":
                data = module.evaluate(
                    entries,
                    native,
                    review,
                    previous,
                    evidence["noise"],
                    policy["candidate"],
                )
            else:
                data = observations[name]
            if set(data) != native:
                raise ValueError("Incomplete evidence")
            evidence[name] = data
            fields = ("canonical_spacer", *module.FIELDS)
            rows = [dict(canonical_spacer=s, **data[s]) for s in sorted(native)]
            for arm in MODULES[name][1] & changes.keys():
                flag = arm + "_flag"
                if flag not in fields:
                    continue
                remove = [s for s in sorted(native) if data[s][flag]]
                changes[arm]["remove"] = remove
                if arm in ("clip", "mate", "full", "precision"):
                    changes[arm]["parents"] = sorted(
                        {evidence["noise"][s]["noise_parent"] for s in remove}
                    )
                if name == "polish":
                    changes[arm]["add"] = sorted(data[s]["correction"] for s in remove)
        limits[name] = sorted(
            {
                r["reason"]
                for r in rows
                if r.get("reason", "").endswith("_limit")
                or r.get("reason") == "unverified_mates"
            }
        )
        target = name + ".tsv"
        writer(out / target, fields, rows)
        outputs.append(target)
    risk = {}
    if "rank" in modules:
        risk = modules["rank"].evaluate(
            native, review, previous, read(HOME / "rank.json")
        )
        if "threshold" in changes:
            changes["threshold"]["remove"] = [
                s for s in sorted(native) if risk[s] >= 0.5
            ]
    scores = {s: risk.get(s, float(review[s]["absent_score"])) for s in native}
    queue = sorted(
        native, key=lambda s: (-scores[s], hashlib.sha256(s.encode("ascii")).digest())
    )
    views = {"primary": combine(native, changes, chosen)}
    if policy["precision"]:
        views["precision"] = combine(native, changes, (*chosen, "precision"))
    views["inclusive"] = native | views["primary"]
    writer(
        out / "audit.tsv",
        (
            "canonical_spacer",
            "retained",
            "score",
            "queue_position",
            "review",
            "absent_score",
            "rank",
        ),
        (
            dict(
                canonical_spacer=s,
                retained=int(s in views["primary"]),
                score=scores[s],
                queue_position=i,
                review=int(i <= (len(queue) + 9) // 10),
                absent_score=review[s]["absent_score"],
                rank=risk.get(s, ""),
            )
            for i, s in enumerate(queue, 1)
        ),
    )
    (out / "changes.json").write_text(
        json.dumps(changes, indent=2, sort_keys=True) + "\n"
    )
    outputs.extend(("audit.tsv", "changes.json"))
    for name, seqs in views.items():
        filename = VIEWS.get(name, "precision.fasta")
        with (out / filename).open("x") as stream:
            for i, s in enumerate(sorted(seqs), 1):
                stream.write(f">spacer_{i}\n{s}\n")
        outputs.append(filename)
    return dict(
        counts={"baseline": len(native), **{k: len(v) for k, v in views.items()}},
        limits=limits,
        outputs={k: sha(out / k) for k in outputs},
    )


def run(reads, out):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new or empty output directory")
    policy = read(HOME / "policy.json")
    selections(policy)
    inputs = [dict(path=str(p), sha256=sha(p)) for p in reads]
    base = out / "v72"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HOME / "baseline/zuck72.py"),
            "--input-files",
            *map(str, reads),
            "--output-folder",
            str(base),
        ],
        check=True,
        stdout=sys.stderr,
    )
    info = read(base / "zuck72.json")
    if info["version"] != "7.2-research" or info["inputs"] != inputs:
        raise ValueError("Unexpected baseline or inputs")
    results = audit(base, reads, out, policy, info["regime"])
    if inputs != [dict(path=str(p), sha256=sha(p)) for p in reads]:
        raise ValueError("Input changed during audit")
    summary = dict(
        version=VERSION,
        policy=policy,
        inputs=inputs,
        regime=info["regime"],
        baseline_sha256=sha(base / "zuck72.json"),
        code_sha256={
            p.name: sha(p) for p in HOME.iterdir() if p.suffix in (".py", ".json")
        },
        **results,
    )
    rendered = json.dumps(summary, indent=2, sort_keys=True)
    (out / "zuck73.json").write_text(rendered + "\n")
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
