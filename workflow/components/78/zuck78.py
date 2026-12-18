#!/usr/bin/env python3
"""Score the native repeat and spacer candidates from a Zuck 7.7 run."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import tempfile
import zlib

import features78
import forest78
import reader78

HOME = Path(__file__).resolve().parent
VERSION = "7.8-research"
TARGETS = ("repeat", "spacer")
FIELDS = (
    "sequence",
    "risk",
    "native",
    "baseline",
    "chosen",
    "exported",
    "decision",
    "reason",
)
PAYLOAD = {
    "zuck78.py",
    "features78.py",
    "reader78.py",
    "forest78.py",
    "scan78",
    "model.json",
}


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _package():
    files = {}
    for line in (HOME / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        name = name.removeprefix("./")
        _check(Path(name).name == name and name not in files, "Invalid package entry")
        _check(sha(HOME / name) == digest, "Changed package file " + name)
        files[name] = digest
    _check(PAYLOAD <= files.keys(), "Incomplete package manifest")
    return files


def choose(raw, support, linked, model, limited=False):
    """Score only native types. Preserve any unscored members of the baseline."""
    _check(model["format"] == "zuck78-v1", "Unexpected model format")
    data = features78.extract(raw, support)
    risk, chosen = {}, {}
    for target in TARGETS:
        rule = model["policy"][target]
        mode = rule["mode"]
        _check(mode in ("independent", "overlay", "baseline"), "Unknown policy mode")
        base = set(linked[target])
        tree = model["models"][target]
        scores = risk[target] = {
            s: forest78.predict(tree, features) for s, features in data[target].items()
        }
        if limited or mode == "baseline":
            chosen[target] = base
            continue
        drop = float(rule["drop"])
        _check(math.isfinite(drop), "Invalid drop threshold")
        keep = {s for s, score in scores.items() if score < drop}
        if mode == "overlay":
            rescue = float(rule["rescue"])
            _check(math.isfinite(rescue), "Invalid rescue threshold")
            keep = (base & keep) | {s for s, score in scores.items() if score < rescue}
        chosen[target] = keep | (base - scores.keys())
    return risk, chosen


def _upstream(folder, digests):
    """Verify the receipt chain, its inventories, and ordered original file bytes."""
    levels = (("", "77"), ("v76", "76"), ("v76/v75", "75"))
    receipts = []
    primary = None
    for level, code in levels:
        root = folder / level
        path = root / ("zuck" + code + ".json")
        info = json.loads(path.read_text())
        _check(
            info["version"] == "7." + code[1] + "-research", "Unexpected Zuck version"
        )
        _check(
            [z["sha256"] for z in info["inputs"]] == digests,
            "Different input reads or order",
        )
        if receipts:
            previous = receipts[-1]
            _check(previous["baseline_sha256"] == sha(path), "Broken receipt chain")
            _check(previous["policy"]["baseline"] == info["policy"], "Policy mismatch")
            _check(previous["limits"] == info["limits"], "Inconsistent scan limits")
        required = {
            "77": {"linked.fasta", "linkage.tsv"},
            "76": {"competition.fasta", "competition.tsv"},
            "75": {"arrays.tsv", "spacers.tsv", "members.tsv", "strict.fasta"},
        }[code]
        outputs = info["outputs"]
        _check(required <= outputs.keys(), "Incomplete output manifest")
        for name, digest in outputs.items():
            _check(Path(name).name == name, "Invalid output name")
            _check(sha(root / name) == digest, "Changed Zuck output " + name)
        if primary is None:
            primary = outputs["spacers.fasta"]
        _check(primary == outputs["spacers.fasta"], "Conflicting primary inventories")
        receipts.append(info)
    top, previous, older = receipts
    raw_path = folder / reader78.NATIVE
    with raw_path.open() as stream:
        header = set(stream.readline().rstrip("\r\n").split("\t"))
        _check(
            {
                "origin",
                "family_repeat",
                "spacer",
                "canonical_spacer",
                "templates",
                "full_pairs",
            }
            <= header,
            "Invalid native evidence header",
        )
    raw, full, linked = reader78.inventories(folder)
    base = folder / "v76/v75"
    # The 7.5 receipt covers the exported members, not every raw discovery row.
    # Reconcile both the full discovery inventory and the exported family map.
    inventory = {z["canonical_spacer"] for z in raw}
    lines = (raw_path.parent / "read_first_spacers.fasta").read_text().splitlines()
    counts = json.loads((raw_path.parent / "run_manifest.json").read_text())["counts"]
    _check(
        len(lines) == 2 * len(inventory)
        and all(h.startswith(">") for h in lines[::2])
        and set(lines[1::2]) == inventory
        and counts["read_first_combined_spacer_types"] == len(inventory),
        "Incomplete native discovery inventory",
    )
    primary = set(full["spacer"])
    pairs = {
        (features78.canon(z["family_repeat"]), z["canonical_spacer"])
        for z in raw
        if z["canonical_spacer"] in primary
    }
    members = reader78.table(base / "members.tsv")
    _check(
        len(members) == len(pairs)
        and pairs == {(z["family_repeat"], z["canonical_spacer"]) for z in members}
        and {s for r, s in pairs} == primary
        and {r for r, s in pairs} == set(full["repeat"]),
        "Native family membership disagrees with 7.5",
    )
    scores = reader78.table(base / "spacers.tsv")
    strict = {z["canonical_spacer"] for z in scores if z["strict"] == "1"}
    _check(
        len(scores) == len(full["spacer"]) == older["counts"]["primary"]
        and {z["canonical_spacer"] for z in scores} == set(full["spacer"])
        and len(full["repeat"]) == older["counts"]["families"]
        and len(strict) == older["counts"]["strict"],
        "Different 7.5 inventory",
    )
    candidates = strict
    for path, counts, source, result in (
        ("v76/competition.tsv", previous["counts"], "strict75", "competition"),
        ("linkage.tsv", top["counts"], "previous", "linked"),
    ):
        rows = reader78.table(folder / path)
        keep = {z["canonical_spacer"] for z in rows if z["decision"] == "retain"}
        _check(
            len(rows) == len(candidates) == counts[source]
            and {z["canonical_spacer"] for z in rows} == candidates
            and all(z["decision"] in ("retain", "withhold") for z in rows)
            and len(keep) == counts[result]
            and len(rows) - len(keep) == counts["withheld"],
            "Inconsistent decisions in " + path,
        )
        candidates = keep
    _check(candidates == set(linked["spacer"]), "Linked inventory mismatch")
    limited = bool(top["limit"] or previous["limit"] or any(top["limits"].values()))
    return raw, linked, limited


def _plain(path, work, i):
    """The upstream digest covers the supplied bytes, including any gzip wrapper."""
    with path.open("rb") as stream:
        if stream.read(2) != b"\x1f\x8b":
            return path
    target = work / f"R{i}.fastq"
    with gzip.open(path, "rb") as src, target.open("xb") as dst:
        shutil.copyfileobj(src, dst, 1024 * 1024)
    return target


def _export(folder, target, scores, base, chosen, mode, approved, limited):
    use_ml = approved and not limited and mode != "baseline"
    exported = chosen if use_ml else base
    name = target + "s"
    paths = [
        folder / f"{name}.tsv",
        folder / f"diagnostic_{name}.fasta",
        folder / f"{name}.fasta",
    ]
    with (
        paths[0].open("x", newline="") as stream,
        paths[1].open("x") as diagnostic,
        paths[2].open("x") as final,
    ):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for index, seq in enumerate(sorted(scores.keys() | base), 1):
            old, trial, keep = seq in base, seq in chosen, seq in exported
            if keep:
                decision = "retain" if old else "rescue"
            else:
                decision = "withhold" if old else "exclude"
            if seq not in scores:
                reason = "unscored_baseline"
            elif limited:
                reason = "upstream_limit"
            elif not approved:
                reason = "diagnostic_only"
            else:
                reason = mode
            writer.writerow(
                (
                    seq,
                    scores.get(seq, ""),
                    int(seq in scores),
                    int(old),
                    int(trial),
                    int(keep),
                    decision,
                    reason,
                )
            )
            fasta = f">z78_{target}_{index}\n{seq}\n"
            if trial:
                diagnostic.write(fasta)
            if keep:
                final.write(fasta)
    return (
        dict(
            native=len(scores),
            baseline=len(base),
            chosen=len(chosen),
            exported=len(exported),
        ),
        {p.name: sha(p) for p in paths},
    )


def run(folder, paths, out):
    """Score one completed Zuck 7.7 output directory without rerunning discovery."""
    folder, out = Path(folder).resolve(), Path(out).resolve()
    paths = [Path(p).absolute() for p in paths]
    _check(
        len(paths) == 2 and all(p.is_file() for p in paths), "Expected two FASTQ mates"
    )
    _check(
        not out.exists() or not any(out.iterdir()),
        "Use a new or empty output directory",
    )
    files = _package()
    model = json.loads((HOME / "model.json").read_text())
    digests = [sha(path) for path in paths]
    baseline = sha(folder / "zuck77.json")
    native = sha(folder / reader78.NATIVE)
    raw, linked, limited = _upstream(folder, digests)
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        mates = [_plain(path, work, i) for i, path in enumerate(paths, 1)]
        support, _ = reader78.scan(HOME / "scan78", work, features78.words(raw), mates)
    risk, chosen = choose(raw, support, linked, model, limited)
    _check(
        digests == [sha(path) for path in paths]
        and baseline == sha(folder / "zuck77.json")
        and native == sha(folder / reader78.NATIVE)
        and files == _package(),
        "Changed inputs during classification",
    )
    recommended = {k: model.get("recommended", {}).get(k, False) for k in TARGETS}
    _check(
        all(isinstance(x, bool) for x in recommended.values()), "Invalid recommendation"
    )
    out.mkdir(exist_ok=True, parents=True)
    counts, outputs = {}, {}
    for target in TARGETS:
        counts[target], result = _export(
            out,
            target,
            risk[target],
            set(linked[target]),
            chosen[target],
            model["policy"][target]["mode"],
            recommended[target],
            limited,
        )
        outputs.update(result)
    receipt = dict(
        version=VERSION,
        inputs=[
            dict(path=str(p), sha256=d) for p, d in zip(paths, digests, strict=True)
        ],
        baseline_sha256=baseline,
        native_sha256=native,
        model_sha256=files["model.json"],
        code_sha256=files,
        policy=model["policy"],
        recommended=recommended,
        limit="upstream_limit" if limited else "",
        counts=counts,
        outputs=outputs,
    )
    with (out / "zuck78.json").open("x") as f:
        json.dump(receipt, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="Zuck " + VERSION)
    parser.add_argument("--zuck-results", type=Path, required=True)
    parser.add_argument(
        "--input-files", type=Path, nargs=2, metavar=("R1", "R2"), required=True
    )
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    try:
        receipt = run(args.zuck_results, args.input_files, args.output_folder)
    except (
        ValueError,
        KeyError,
        TypeError,
        IndexError,
        OSError,
        EOFError,
        zlib.error,
    ) as exc:
        parser.error(str(exc))
    print(json.dumps(receipt, sort_keys=True))


if __name__ == "__main__":
    main()
