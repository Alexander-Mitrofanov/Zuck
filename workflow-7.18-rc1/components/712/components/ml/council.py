"""Score original 7.9 families and spacers and export reversible confidence tiers."""

import argparse
import csv
import hashlib
import importlib
import json
from pathlib import Path
import sys
import tempfile

HOME = Path(__file__).resolve().parent
MODEL = "01ada308c82f631aa7fda415cd612546846ce75f029604f6547966600b02a053"
DEPENDENCIES = {
    "screen80.py": [
        "zuck79_followup_20261216",
        "087ff0df9e72059a681b4b4b648369c808b851224ab95c6dfcd4f213774be08c",
    ],
    "evidence80.py": [
        "zuck79_followup_20261216",
        "ffd91cfc74051bd5473a9c5b0d21f5fa3d0f1cf64992955d229f1da4f944b707",
    ],
    "rank84.py": [
        "zuck79_precision_20261216",
        "d148163371790339f95e0de66515321eff666124506d8f1387c1d323b1d2bb84",
    ],
    "bridge.py": [
        "zuck79_crass_20261216",
        "657bd870a698e14f0340bfbc09448688bd421563e5d63c07c19df3bdf42f6286",
    ],
    "context82.py": [
        "zuck79_crass_20261216",
        "50a4d0a42c4c323a301bddd4fa327aec27b5711cf0c53f10fe72c76a1f3dea66",
    ],
    "forest78.py": [
        "7.8",
        "0f0eab727a086e9c22ef55aec28920d40042f8a2dd31f244458142f7bd8d261b",
    ],
}
ALTERNATIVE_FIELDS = "sequence proposal repeat suggest error_risk disagreement_risk owners proposal_owners alternatives originals supported stable changed direct fragments offsets min_depth anchor edits qmin conflicts reason".split()


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(path, h):
    if digest(path) != h:
        raise ValueError(f"Digest mismatch {path}")
    return path


def dependencies(model):
    check_paths = {}
    for file, (folder, h) in DEPENDENCIES.items():
        roots = [HOME, HOME.parent / folder]
        if file == "forest78.py":
            roots = [
                HOME,
                HOME.parent / "zuck78_consensus_20261216/source",
                HOME.parents[1] / "releases/7.8/source",
            ]
        path = next(
            (d / file for d in roots if (d / file).is_file() and digest(d / file) == h),
            None,
        )
        if path is None:
            raise ValueError("Missing or changed " + file)
        check_paths[file] = path
    for file in ("signals86.py", "structure86.py", "alternative86.py"):
        check_paths[file] = verify(HOME / file, model["sources"][file])
    sys.path[:0] = list(
        dict.fromkeys(str(path.parent) for path in check_paths.values())
    )
    modules = {}
    for k, path in check_paths.items():
        obj = importlib.import_module(path.stem)
        if Path(obj.__file__).resolve() != path.resolve():
            raise ValueError("Module collision " + k)
        modules[path.stem] = obj
    return modules


def dump(path, entries, keys):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=keys, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(entries)


STANDALONE = "c86ad3db9e065951bfeff4fe53b3df77791ea78dbb032e1334f61cfc7b2abc2f"


def classify_alone(forest, model, matrices):
    calls = []
    for target, data in sorted(matrices.items()):
        bind = model["models"][target]
        fields = bind["strict"]["fields"]
        for s, z in sorted(data.items()):
            value = forest.predict(bind["strict"], {k: z[k] for k in fields})
            calls.append(
                dict(
                    target=target,
                    sequence=s,
                    strict=value,
                    primary=int(value >= bind["thresholds"]["primary"]),
                )
            )
    return calls


def run(a):
    pin = STANDALONE if a.standalone else MODEL
    path = a.model or HOME / ("standalone.json" if a.standalone else "model.json")
    model = json.loads(verify(path, pin).read_text())
    mods = dependencies(model)
    scorer = mods["signals86"]
    scan = mods["screen80"]
    out = a.output
    if out.exists() and any(out.iterdir()):
        raise ValueError("Use an empty destination")
    xml = None if a.standalone else digest(a.crass_xml)
    groups = [] if a.standalone else mods["bridge"].xml_groups(a.crass_xml)
    # Use the pinned reader to validate the upstream manifest chain. Ignore its decisions.
    with tempfile.TemporaryDirectory() as work:
        meta = scan.run(a.result77, a.result78, a.result79, Path(work))
    if meta["limited"]:
        raise ValueError("Upstream evidence limited, retain original Zuck output")

    def checked(p):
        return verify(p, meta["files"][str(p.resolve())])

    def rows(p):
        return scan.table(checked(p))

    sources = {
        k: scan.fasta(checked(a.result79 / (k + "s.fasta"))) for k in scorer.TARGETS
    }
    raw = rows(a.result77 / scan.NATIVE)
    members = rows(a.result77 / "v76/v75/members.tsv")
    scores = {k: rows(a.result78 / (k + "s.tsv")) for k in scorer.TARGETS}
    linked = {
        k: {z["sequence"] for z in v if z["exported"] == "1"} for k, v in scores.items()
    }
    cuts = rows(a.result79 / "boundaries.tsv")
    for row in cuts:
        for k in row.keys() - {"repeat", "proposed"}:
            row[k] = int(row[k])
    pred = dict(
        cuts=cuts,
        chosen=set(sources["spacer"]),
        rows=rows(a.result79 / "candidates.tsv"),
    )
    matrices, links, alternatives = scorer.family_features(
        raw, members, scores, linked, pred, groups
    )
    if a.standalone:
        calls = classify_alone(mods["forest78"], model, matrices)
        labels = ["primary"]
        score_fields = ["target", "sequence", "strict", "primary"]
    else:
        calls = scorer.predict(mods["forest78"], model, matrices)
        labels = scorer.TIERS
        score_fields = ["target", "sequence", "strict", "broad", *labels]
    if any(set(matrices[k]) != sources[k].keys() for k in scorer.TARGETS):
        raise ValueError("Score coverage failure")
    out.mkdir(parents=True, exist_ok=True)
    outputs = {}
    stats = {}

    def track(file):
        outputs[str(file.relative_to(out))] = digest(file)

    for k, records, fields in [
        ("scores", calls, score_fields),
        ("alternatives", alternatives, ALTERNATIVE_FIELDS),
    ]:
        path = out / (k + ".tsv")
        dump(path, records, fields)
        track(path)
    for tier in labels:
        folder = out / tier
        folder.mkdir()
        chosen = {k: scorer.partition(calls, tier, k) for k in scorer.TARGETS}
        for target in scorer.TARGETS:
            records = sources[target]
            keep = chosen[target]
            for prefix, words in [("", keep), ("review_", records.keys() - keep)]:
                path = folder / (prefix + target + "s.fasta")
                with path.open("x") as f:
                    for s in sorted(words):
                        print(records[s], s, sep="\n", file=f)
                if scan.fasta(path).keys() != words:
                    raise ValueError("Incomplete partition")
                track(path)
        path = folder / "links.tsv"
        dump(
            path,
            [
                dict(
                    repeat=r,
                    spacer=s,
                    repeat_primary=int(r in chosen["repeat"]),
                    spacer_primary=int(s in chosen["spacer"]),
                )
                for r, s, _ in links
            ],
            ["repeat", "spacer", "repeat_primary", "spacer_primary"],
        )
        track(path)
        owned = {s for r, s, _ in links if r in chosen["repeat"]}
        stats[tier] = dict(
            repeats=len(chosen["repeat"]),
            spacers=len(chosen["spacer"]),
            review_only_owners=len(chosen["spacer"] - owned),
        )
    for k, h in meta["files"].items():
        verify(Path(k), h)
    if not a.standalone:
        verify(a.crass_xml, xml)
    verify(a.model or HOME / ("standalone.json" if a.standalone else "model.json"), pin)
    result = dict(
        version=model["version"],
        code=digest(Path(__file__)),
        dependencies=DEPENDENCIES,
        model=pin,
        inputs=meta["files"],
        xml=xml,
        counts=stats,
        links=len(links),
        outputs=outputs,
        suggestions=sum(v["suggest"] for v in alternatives),
        thresholds={k: m["thresholds"] for k, m in model["models"].items()},
    )
    with (out / "council.json").open("x") as f:
        json.dump(result, f, sort_keys=True, allow_nan=False, indent=2)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("result77", "result78", "result79", "output"):
        p.add_argument("--" + k, type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--standalone", action="store_true")
    mode.add_argument("--crass-xml", type=Path)
    p.add_argument("--model", type=Path)
    print(json.dumps(run(p.parse_args()), sort_keys=True))
