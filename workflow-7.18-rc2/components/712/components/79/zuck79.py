#!/usr/bin/env python3
"""Discover additional spacers in paired reads from a Zuck 7.8 r2 analysis."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import zlib
from assembly79 import canon, candidates
from policy79 import select

HOME = Path(__file__).resolve().parent
VERSION = "7.9-research"
NATIVE = Path("v76/v75/v74/v73/v72/v71/native70/read_first_entries.tsv")
ROLES = ("repeat", "spacer")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def manifest():
    files = {}
    for line in (HOME / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ", 1)
        check(Path(name).name == name and name not in files, "Invalid manifest")
        check(sha(HOME / name) == h, "Changed package file " + name)
        files[name] = h
    check(
        {"zuck79.py", "assembly79.py", "policy79.py", "recruit79", "policy.json"}
        <= files.keys(),
        "Incomplete distribution",
    )
    return files


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def inputs(folder, classified, paths, policy):
    original = folder / "zuck77.json"
    native = folder / NATIVE
    receipt = classified / "zuck78.json"
    info = json.loads(receipt.read_text())
    check(
        info["version"] == "7.8-research-r2" and info["default"] == "linked",
        "Expected a 7.8 r2 result",
    )
    check(
        all(info["code_sha256"][k] == h for k, h in policy["upstream"].items()),
        "Different upstream classifier",
    )
    check(
        info["baseline_sha256"] == sha(original)
        and info["native_sha256"] == sha(native),
        "Discovery evidence changed",
    )
    check(
        len(paths) == 2
        and [sha(p) for p in paths] == [b["sha256"] for b in info["inputs"]],
        "Different read files or order",
    )
    raw = table(native)
    linked = {}
    scores = {}
    for k in ROLES:
        fasta = classified / (k + "s.fasta")
        tsv = classified / (k + "s.tsv")
        for p in (fasta, tsv):
            check(sha(p) == info["outputs"][p.name], "Changed 7.8 results")
        rows = scores[k] = table(tsv)
        seqs = linked[k] = fasta.read_text().splitlines()[1::2]
        check(
            seqs == [z["sequence"] for z in rows if z["exported"] == "1"],
            "Mismatched default sequences",
        )
        key = "spacer" if k == "spacer" else "family_repeat"
        discovered = {canon(z[key]) for z in raw}
        check(
            discovered == {z["sequence"] for z in rows if z["disagreement_risk"] != ""},
            "Missing candidate scores",
        )
    return dict(raw=raw, linked=linked, scores=scores, limited=info["limit"]), info


def decompress(path, root, i):
    with path.open("rb") as f:
        if f.read(2) != b"\x1f\x8b":
            return path
    target = root / f"R{i}.fastq"
    with gzip.open(path, "rb") as a, target.open("xb") as b:
        shutil.copyfileobj(a, b, 1024 * 1024)
    return target


def review(evidence, rule):
    if evidence["limited"]:
        return [], [], set(evidence["linked"]["spacer"])
    rows, cuts = candidates(evidence)
    return select(evidence, rows, cuts, rule)


def write(out, rows, cuts, linked, chosen, approve):
    out.mkdir(exist_ok=True, parents=True)
    names = []
    for name, data, keys in (
        ("candidates.tsv", rows, ["sequence", "repeat", "decision"]),
        ("boundaries.tsv", cuts, ["repeat", "proposed"]),
    ):
        p = out / name
        names.append(p)
        with p.open("x", newline="") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=list(data[0]) if data else keys,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(data)
    baseline = set(linked["spacer"])
    exported = chosen if approve else baseline
    for name, words in (
        ("repeats", linked["repeat"]),
        ("spacers", exported),
        ("research_spacers", chosen),
        ("additions", chosen - baseline),
    ):
        p = out / (name + ".fasta")
        names.append(p)
        with p.open("x") as f:
            for i, s in enumerate(sorted(words), 1):
                f.write(f">z79_{name}_{i}\n{s}\n")
    return {p.name: sha(p) for p in names}


def classify(folder, classified, paths, out):
    paths = [p.resolve() for p in paths]
    check(not out.exists() or not any(out.iterdir()), "Use an empty output directory")
    files = manifest()
    policy = json.loads((HOME / "policy.json").read_text())
    previous = sha(classified / "zuck78.json")
    evidence, info = inputs(folder, classified, paths, policy)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        pairs = 0
        reads = []
        if not evidence["limited"]:
            queries = root / "repeats.txt"
            queries.write_text(
                "".join(
                    s + "\n"
                    for s in sorted(
                        {canon(z["family_repeat"]) for z in evidence["raw"]}
                    )
                )
            )
            plain = [decompress(p, root, i) for i, p in enumerate(paths, 1)]
            job = subprocess.run(
                [HOME / "recruit79", queries, *plain], capture_output=True
            )
            check(
                job.returncode == 0,
                "Recruitment failed " + job.stderr.decode(errors="replace")[:200],
            )
            pairs, retained = map(int, job.stderr.split())
            reads = [line.split("\t") for line in job.stdout.decode().splitlines()]
            check(len(reads) == retained, "Truncated evidence")
        evidence["reads"] = reads
        rows, cuts, chosen = review(evidence, policy["rule"])
    check(
        files == manifest()
        and sha(classified / "zuck78.json") == previous
        and sha(folder / NATIVE) == info["native_sha256"]
        and [sha(p) for p in paths] == [b["sha256"] for b in info["inputs"]],
        "Inputs changed during scoring",
    )
    baseline = set(evidence["linked"]["spacer"])
    check(baseline <= chosen, "Missing baseline calls")
    approved = policy["approved"] and not evidence["limited"]
    outputs = write(out, rows, cuts, evidence["linked"], chosen, approved)
    receipt = dict(
        version=VERSION,
        inputs=info["inputs"],
        baseline_sha256=previous,
        package=files,
        policy=policy,
        limit=evidence["limited"],
        pairs=pairs,
        recruited=len(reads),
        rows=len(rows),
        baseline=len(baseline),
        additions=len(chosen - baseline),
        exported=len(chosen if approved else baseline),
        outputs=outputs,
    )
    with (out / "zuck79.json").open("x") as f:
        json.dump(receipt, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("--zuck-results", type=Path, required=True)
    parser.add_argument("--classified", type=Path, required=True)
    parser.add_argument(
        "--input-files", type=Path, nargs=2, metavar=("R1", "R2"), required=True
    )
    parser.add_argument("--output-folder", type=Path, required=True)
    opts = parser.parse_args()
    try:
        result = classify(
            opts.zuck_results, opts.classified, opts.input_files, opts.output_folder
        )
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        EOFError,
        zlib.error,
    ) as error:
        parser.error(str(error))
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
