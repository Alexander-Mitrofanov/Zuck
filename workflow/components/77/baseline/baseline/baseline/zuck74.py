#!/usr/bin/env python3
"""Call spacers with the frozen Zuck 7.3 package and the selected 7.4 policy."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys


HOME = Path(__file__).resolve().parent
VERSION = "7.4-research"

PRIMARY = ("polish", "quiet", "reserve")
SCREEN = {"quiet", "reserve", "selective", "clip", "unguarded"}
REPAIR = {"polish", "full", "witness"}
ARMS = tuple(sorted(SCREEN | REPAIR))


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


def validate(policy):
    if (
        set(policy) != {"candidate", "primary", "precision"}
        or type(policy["candidate"]) is not bool
        or type(policy["precision"]) is not bool
        or type(policy["primary"]) is not list
        or len(policy["primary"]) != len(set(policy["primary"]))
        or set(policy["primary"]) - set(PRIMARY)
    ):
        raise ValueError("Invalid 7.4 policy")
    return (
        set(ARMS)
        if policy["candidate"]
        else set(policy["primary"]) | ({"selective"} if policy["precision"] else set())
    )


def supported(n, q, native):
    return (
        n["noise_parent"] in native
        and q["q30_neighbor"] == n["noise_parent"]
        and int(n["noise_edits"] or 0) == 1
        and int(q["q30_hits"] or 0) == 1
        and int(q["q30_peer_hits"] or 0) >= 6
        and int(n["noise_child_witnesses"] or 0) == 1
        and int(n["noise_parent_junctions"] or 0) >= 4
        and int(n["noise_parent_offsets"] or 0) >= 3
        and int(n["noise_site_fragments"] or 0) >= 4
        and int(n["noise_site_offsets"] or 0) >= 3
    )


def propose(native, previous, review, audit, noise, polish, reserve, witness, active):
    delta = {k: {} for k in sorted(active)}
    protected = {}
    quiet = not any(
        int(r["error_flag"]) or r["error_reason"].endswith("_limit")
        for r in previous.values()
    )

    def change(k, s, p):
        if k not in delta:
            return
        if not p or s == p or (k in SCREEN) != (p in native) or len(s) != len(p):
            raise ValueError("Invalid proposed change")
        delta[k][s] = p

    for s in sorted(native):
        if s in noise:
            n = noise[s]
            p = n["noise_parent"]
            if int(n["clip_flag"]):
                change("clip", s, p)
            if supported(n, review[s], native):
                change("unguarded", s, p)
                if quiet and float(audit[s]["rank"]) >= 0.5:
                    change("selective", s, p)
                    if previous[s]["error_reason"] in (
                        "weak_parent",
                        "insufficient_family_evidence",
                    ):
                        change("quiet", s, p)
        if s in reserve and int(reserve[s]["reserve_flag"]):
            p = reserve[s]["parent"]
            change("reserve", s, p)
            sibling = reserve[s]["sibling"]
            if sibling not in native or sibling in (s, p):
                raise ValueError("Invalid sibling")
            protected[s] = sibling
        if s in polish:
            row = polish[s]
            if int(row["polish_flag"]) and row["reason"] == "junction_consensus":
                p = row["correction"]
                change("polish", s, p)
                if s in witness:
                    if int(witness[s]["full_flag"]):
                        change("full", s, p)
                    if int(witness[s]["verified_flag"]):
                        change("witness", s, p)
    return dict(changes=delta, siblings=protected, quiet=quiet)


def combine(native, data, names):
    """Apply proposals simultaneously, vetoing any loss of a parent or reserve."""
    changes = {}
    protected = set()
    for k in sorted(set(names)):
        for s, p in data["changes"][k].items():
            if s not in native or s == p or changes.setdefault(s, p) != p:
                raise ValueError("Conflicting change")
            if k in SCREEN:
                if p not in native:
                    raise ValueError("Missing parent")
                protected.add(p)
            if k == "reserve":
                protected.add(data["siblings"][s])
    for s in protected:
        changes.pop(s, None)
    return changes


def inventory(native, edits):
    return (native - edits.keys()) | set(edits.values())


def analyze(base, paths, out, policy):
    active = validate(policy)
    native = fasta(base / "spacers.fasta")
    audit = keyed(base / "audit.tsv")
    previous = keyed(base / "v72/decisions.tsv")
    review = keyed(base / "v72/v71/review.tsv")
    entries = table(base / "v72/v71/native70/read_first_entries.tsv")
    if set(audit) != native or native != {
        s for s, r in previous.items() if int(r["retained"])
    }:
        raise ValueError("Baseline evidence mismatch")
    modules = {}
    if active & REPAIR:
        import zuck_polish

        modules["polish"] = zuck_polish
    if active & SCREEN:
        import zuck_noise

        modules["noise"] = zuck_noise
    fields = {k: m.FIELDS for k, m in modules.items()}
    observations = {}
    if modules:
        from zuck_stream import scan

        observations = scan(
            paths,
            {
                k: m.consumer(entries, native, paths, previous)
                for k, m in modules.items()
            },
        )

    def as_text(rows):
        return {
            s: dict(canonical_spacer=s, **{k: str(v) for k, v in row.items()})
            for s, row in rows.items()
        }

    noise = as_text(observations.get("noise", {}))
    polish = as_text(observations.get("polish", {}))
    if "reserve" in active:
        import zuck_reserve

        fields["reserve"] = zuck_reserve.FIELDS
        observations["reserve"] = zuck_reserve.evaluate(
            entries, native, review, previous, noise
        )
    if active & {"witness", "full"}:
        import zuck_witness

        fields["witness"] = zuck_witness.FIELDS
        observations["witness"] = zuck_witness.evaluate(entries, native, paths, polish)
    limits = {}
    outputs = []
    for name, rows in observations.items():
        dest = name + ".tsv"
        writer(
            out / dest,
            ("canonical_spacer", *fields[name]),
            (dict(canonical_spacer=s, **rows[s]) for s in sorted(rows)),
        )
        outputs.append(dest)
        limits[name] = sorted(
            {
                r["reason"]
                for r in rows.values()
                if r["reason"].endswith("_limit") or r["reason"] == "unverified_mates"
            }
        )
    proposals = propose(
        native,
        previous,
        review,
        audit,
        noise,
        polish,
        observations.get("reserve", {}),
        observations.get("witness", {}),
        active,
    )
    (out / "changes.json").write_text(
        json.dumps(proposals, sort_keys=True, indent=2) + "\n"
    )
    primary = combine(native, proposals, policy["primary"])
    selected = inventory(native, primary)
    precision = (
        combine(native, proposals, [*policy["primary"], "selective"])
        if policy["precision"]
        else primary
    )
    views = {"spacers": selected, "inclusive": native | selected}
    if policy["precision"]:
        views["precision"] = inventory(native, precision)
    for name, types in views.items():
        dest = name + ".fasta"
        with (out / dest).open("x") as f:
            for i, s in enumerate(sorted(types), 1):
                f.write(f">spacer_{i}\n{s}\n")
        outputs.append(dest)

    def audit_row(s):
        replacement = primary.get(s, "")
        action = (
            "keep"
            if not replacement
            else "suppress"
            if replacement in native
            else "correct"
        )
        return dict(
            canonical_spacer=s,
            action=action,
            replacement=replacement,
            precision_change=precision.get(s, "") if policy["precision"] else "",
            rank=audit[s]["rank"],
            queue_position=audit[s]["queue_position"],
            review=audit[s]["review"],
        )

    writer(
        out / "audit.tsv",
        (
            "canonical_spacer",
            "action",
            "replacement",
            "precision_change",
            "rank",
            "queue_position",
            "review",
        ),
        (
            audit_row(s)
            for s in sorted(native, key=lambda s: int(audit[s]["queue_position"]))
        ),
    )
    outputs.extend(("changes.json", "audit.tsv"))
    return dict(
        counts=dict(baseline=len(native), **{k: len(v) for k, v in views.items()}),
        limits=limits,
        outputs={k: sha(out / k) for k in outputs},
    )


def run(reads, out):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new or empty output directory")
    policy = read(HOME / "policy.json")
    validate(policy)
    inputs = [dict(path=str(p), sha256=sha(p)) for p in reads]
    base = out / "v73"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HOME / "baseline/zuck73.py"),
            "--input-files",
            *map(str, reads),
            "--output-folder",
            str(base),
        ],
        check=True,
        stdout=sys.stderr,
    )
    info = read(base / "zuck73.json")
    if info["version"] != "7.3-research" or info["inputs"] != inputs:
        raise ValueError("Unexpected baseline or inputs")
    results = analyze(base, reads, out, policy)
    if inputs != [dict(path=str(p), sha256=sha(p)) for p in reads]:
        raise ValueError("Input changed during audit")
    summary = dict(
        version=VERSION,
        policy=policy,
        inputs=inputs,
        regime=info["regime"],
        baseline_sha256=sha(base / "zuck73.json"),
        code_sha256={
            p.name: sha(p) for p in HOME.iterdir() if p.suffix in (".py", ".json")
        },
        **results,
    )
    rendered = json.dumps(summary, indent=2, sort_keys=True)
    (out / "zuck74.json").write_text(rendered + "\n")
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
