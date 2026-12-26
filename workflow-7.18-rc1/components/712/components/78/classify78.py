#!/usr/bin/env python3
"""Run the corrected Zuck 7.8 research classifiers on a completed 7.7 result."""

import argparse
import csv
import json
from pathlib import Path
import tempfile
import zlib
import features78
import family78
import reader78
import zuck78 as base

VIEWS = ("f1", "budget", "retention", "family")
REQUIRED = base.PAYLOAD | {
    "classify78.py",
    "family78.py",
    "agreement.json",
    "family.json",
}


def classify(raw, support, linked, model, agreement, rule, limited):
    base._check(
        model["format"] == "zuck78-v1" and agreement["format"] == "zuck78-agreement-v1",
        "Unexpected format",
    )
    base._check(
        not any(model["recommended"].values()), "This version requires the 7.7 fallback"
    )
    features = features78.extract(raw, support)
    risk = family78.risks(features, agreement["models"], model["models"])
    owner = family78.support(raw, risk)
    family = family78.decide(linked, risk, owner, rule, limited)
    views = {}
    for k in base.TARGETS:
        previous = set(linked[k])
        views[k] = dict(exported=previous, family=family[k])
        for name in VIEWS[:-1]:
            cutoff = agreement["policy"][k][name]
            chosen = {s for s, p in risk[k].items() if p < cutoff} | (
                previous - risk[k].keys()
            )
            views[k][name] = previous if limited else chosen
    return risk, owner, views


def export(out, k, risk, owner, views):
    groups = views[k]
    names = ("exported", *VIEWS)
    words = sorted(risk[k].keys() | groups["exported"])
    files = {}
    table = out / f"{k}s.tsv"
    with table.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "sequence",
                "disagreement_risk",
                "error_risk",
                "minimum_owner_risk",
                *names,
            ]
        )
        for s in words:
            writer.writerow(
                [
                    s,
                    risk[k].get(s),
                    risk["absent"].get(s) if k == "spacer" else None,
                    owner.get(s) if k == "spacer" else None,
                    *(int(s in groups[n]) for n in names),
                ]
            )
    files[table.name] = base.sha(table)
    for name in names:
        prefix = "" if name == "exported" else name + "_"
        path = out / f"{prefix}{k}s.fasta"
        with path.open("x") as stream:
            for i, s in enumerate(words, 1):
                if s in groups[name]:
                    stream.write(f">z78_{k}_{i}\n{s}\n")
        files[path.name] = base.sha(path)
    return dict(
        native=len(risk[k]), **{name: len(groups[name]) for name in names}
    ), files


def run(folder, mates, out):
    folder, out = Path(folder).resolve(), Path(out).resolve()
    paths = [Path(p).absolute() for p in mates]
    base._check(
        len(paths) == 2 and all(p.is_file() for p in paths), "Expected a FASTQ pair"
    )
    base._check(
        not out.exists() or not any(out.iterdir()), "Use an empty output folder"
    )
    files = base._package()
    base._check(REQUIRED <= files.keys(), "Incomplete distribution")
    model, agreement, rule = [
        json.loads((base.HOME / n).read_text())
        for n in ("model.json", "agreement.json", "family.json")
    ]
    upstream = folder / "zuck77.json"
    native = folder / reader78.NATIVE
    before = [base.sha(p) for p in (*paths, upstream, native)]
    raw, linked, limited = base._upstream(folder, before[:2])
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        pair = [base._plain(path, work, i) for i, path in enumerate(paths, 1)]
        support, _ = reader78.scan(
            base.HOME / "scan78", work, features78.words(raw), pair
        )
    risk, owner, views = classify(raw, support, linked, model, agreement, rule, limited)
    base._check(
        before == [base.sha(p) for p in (*paths, upstream, native)]
        and files == base._package(),
        "Inputs changed during scoring",
    )
    out.mkdir(exist_ok=True, parents=True)
    outputs, counts = {}, {}
    for k in base.TARGETS:
        counts[k], hashes = export(out, k, risk, owner, views)
        outputs.update(hashes)
    info = dict(
        version="7.8-research-r2",
        inputs=[
            dict(path=str(p), sha256=h) for p, h in zip(paths, before[:2], strict=True)
        ],
        baseline_sha256=before[2],
        native_sha256=before[3],
        code_sha256=files,
        policy=agreement["policy"],
        family_rule=rule,
        limit=limited,
        default="linked",
        counts=counts,
        outputs=outputs,
    )
    with (out / "zuck78.json").open("x") as f:
        json.dump(info, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck 7.8-research-r2")
    parser.add_argument(
        "--input-files", type=Path, nargs=2, required=True, metavar=("R1", "R2")
    )
    parser.add_argument("--zuck-results", type=Path, required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    try:
        info = run(args.zuck_results, args.input_files, args.output_folder)
    except (
        ValueError,
        TypeError,
        KeyError,
        OSError,
        EOFError,
        IndexError,
        zlib.error,
    ) as e:
        parser.error(str(e))
    print(json.dumps(info, sort_keys=True))


if __name__ == "__main__":
    main()
