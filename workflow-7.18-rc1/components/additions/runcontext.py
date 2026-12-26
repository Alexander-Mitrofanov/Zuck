#!/usr/bin/env python3
"""Zuck Rapid 3 research command for paired reads, with an endpoint decision audit."""

# ruff: noqa: E402
import argparse
import gzip
import json
import os
import platform
import sys
import tempfile
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))


from runquick import intervals, verify as previous
from runfast import accept, rank, owners
from runrapid import require, plain, sha, score, export
from fastdetect17 import native, discover
from gate18 import screened
from rank19 import ratings, select
from wide19 import collect
from ring19 import vector, blend

VERSION = "Zuck Rapid 3-research"
NEEDED = "runcontext.py rank19.py wide19.py branch19.py ring19.py seed19 seed19.cpp context.json.gz policy.json".split()


def verify(root):
    pins = previous(root)
    require(set(NEEDED) <= set(pins), "Missing endpoint components")
    return pins


def validate(config, components):
    policy = config["owners"]
    mode = config["model"]
    require(
        mode in ("legacy", "plain", "context", "minority")
        and config["adjust"] in (0, 1)
        and 0 < config["cut"] <= 1
        and config["blend"] in (0, 0.5, 1.0)
        and (mode == "legacy") == (config["blend"] == 0)
        and bool(components["link"]) == (mode != "legacy")
        and bool(components["owner"]) == (policy is not None),
        "Invalid configuration",
    )
    if policy is not None:
        require(
            policy["model"] in ("paired", "context", "combined")
            and 0 <= policy["rule"]["cut"] <= 1,
            "Invalid repeat model",
        )
    return policy is not None or mode in ("context", "minority")


def first(exe, paths, settings, model, gate):
    n, discovery, raw = discover(exe, paths)
    prior = rank(raw, model["owner"])
    selected = owners(prior, settings["repeat"])
    kept, base = screened(selected, prior, raw, gate["config"], gate["model"])
    return (
        dict(
            pairs=n,
            discovery=discovery,
            context_pairs=0,
            queries=0,
            saturated=0,
            uncovered=0,
        ),
        raw,
        prior,
        selected,
        kept,
        base,
        {},
    )


def revise(raw, old, kept, features, config, components):
    rule = config["owners"]
    if rule is None:
        return kept, raw, {t: old[t] for t in kept}, {}
    predicted = ratings(features, components["owner"])
    selected, proposals, confidence = select(
        raw, old, features, predicted, dict(rule["rule"], weight=config["adjust"])
    )
    return selected, proposals, confidence, predicted


def linkscores(rows, features, model, config, components):
    prior = [score(model["link"], v["f"]) for v in rows]
    if config["model"] == "legacy":
        return prior, prior
    x = vector(rows, features, prior, rich=config["model"] != "plain")
    alt = [score(components["link"], v) for v in x]
    return prior, blend(prior, alt, config["blend"])


def detail(notes, base, features, old, predicted, confidence, context):
    fields = (
        "min_choices",
        "min_diversity",
        "min_fraction",
        "min_minor",
        "pairs",
        "words",
        "unique",
        "spanning",
        "competitive",
        "origin",
    )
    families = {}
    for t in sorted(set(base) | features.keys() | confidence.keys()):
        x = features.get(t, {})
        screen = base.get(t)
        families[t] = dict(
            discovery=old.get(t),
            first=bool(screen),
            screened=bool(screen and screen["kept"]),
            context=predicted.get(t),
            selected=confidence.get(t),
            counts={k: x[k] for k in fields if k in x},
        )
    return dict(scan=notes, context_used=context, families=families)


def call(executable, index, paths, settings, model, gate, config, components):
    start = perf_counter()
    context = validate(config, components)
    if context:
        v = collect(executable, index, paths, settings, model, gate)
    else:
        v = first(executable, paths, settings, model, gate)
    notes, raw, old, initial, kept, base, evidence_rows = v
    n = notes["pairs"]
    require(set(base) == set(initial), "Missing first-pass evidence")
    st = perf_counter()
    selected, proposals, confidence, predicted = revise(
        raw, old, kept, evidence_rows, config, components
    )
    audit = detail(notes, base, evidence_rows, old, predicted, confidence, context)
    filtered = perf_counter()
    total, recruited, lines = native(executable, paths, selected)
    require(n == total, "Mismatched pass")
    placement = perf_counter()
    rows = intervals(selected, lines, proposals, confidence)
    features = perf_counter()
    prior, scores = linkscores(rows, evidence_rows, model, config, components)
    picks = accept(rows, scores, dict(owner=True, cutoff=config["cut"]))
    links = sorted({(rows[i]["owner"], rows[i]["word"]) for i in picks})
    repeats = sorted({r for r, s in links}) if settings.get("linked_only") else selected
    chosen = dict(
        repeat=repeats,
        spacer=sorted({s for r, s in links}),
        links=[dict(repeat=t, spacer=s, repeat_primary=1) for t, s in links],
    )
    selected_ids = set(picks)
    evidence = [
        dict(
            word=v["word"],
            owner=v["owner"],
            peer=v["peer"],
            score=p,
            previous_interval=prior[i],
            accepted=int(i in selected_ids),
            **{
                k: v["f"][k]
                for k in (
                    "intact",
                    "starts",
                    "mincov",
                    "unique",
                    "margin",
                    "weighted",
                    "distance",
                    "join",
                    "terminal",
                )
            },
        )
        for i, (v, p) in enumerate(zip(rows, scores, strict=True))
    ]

    timing = dict(
        discover=st - start,
        screen=filtered - st,
        place=placement - filtered,
        features=features - placement,
        rank=perf_counter() - features,
    )
    return (
        dict(
            chosen=chosen,
            pairs=n,
            discovery_pairs=notes["discovery"],
            placement_pairs=recruited,
            selected={k: dict(proposals[k], score=confidence[k]) for k in selected},
            candidates=evidence,
        ),
        timing,
        audit,
    )


def run(paths, dest):
    require(
        platform.machine() == "x86_64"
        and sys.platform == "linux"
        and sys.version_info >= (3, 11),
        "Use Linux x86-64 and Python 3.11+",
    )
    require(
        not dest.exists() and not dest.is_relative_to(ROOT),
        "Use a new output directory outside this package",
    )
    require(
        len(paths) == 2
        and all(x.is_file() for x in paths)
        and not paths[0].samefile(paths[1]),
        "Supply distinct ordered paired files",
    )
    digest = verify(ROOT)

    policy = json.loads((ROOT / "policy.json").read_bytes())
    config = policy["configuration"]
    require(
        policy["version"] == VERSION
        and policy["files"]
        == {
            k: digest[k]
            for k in (
                "rapid18",
                "seed19",
                "gate.json.gz",
                "forest.json.gz",
                "context.json.gz",
                "settings.json",
            )
        },
        "Mismatched release",
    )
    require(
        all(os.access(ROOT / k, os.X_OK) for k in ("rapid18", "seed19")),
        "Give both verified scanners execute permission",
    )
    settings = json.loads((ROOT / "settings.json").read_bytes())
    require(
        settings["linked_only"]
        and settings["binary"] == digest["rapid17"]
        and settings["model"] == digest["forest.json.gz"],
        "Unexpected legacy model",
    )
    model, gate, components = [
        json.loads(gzip.decompress((ROOT / k).read_bytes()))
        for k in ("forest.json.gz", "gate.json.gz", "context.json.gz")
    ]
    before = [sha(p) for p in paths]
    with tempfile.TemporaryDirectory() as name:
        inputs = plain(paths, Path(name))
        result, times, audit = call(
            ROOT / "rapid18",
            ROOT / "seed19",
            inputs,
            settings,
            model,
            gate,
            config,
            components,
        )
    require(
        digest == verify(ROOT) and before == [sha(p) for p in paths], "Changed input"
    )
    outputs = export(dest, result)
    proof = dest / "context.json"
    with proof.open("x") as f:
        json.dump(
            dict(configuration=config, **audit), f, sort_keys=True, allow_nan=False
        )
    outputs[proof.name] = sha(proof)
    require(
        len(outputs) == 5 and all(sha(dest / k) == v for k, v in outputs.items()),
        "Different outputs",
    )
    doc = dict(
        version=VERSION,
        pairs=result["pairs"],
        inputs=before,
        package=sha(ROOT / "SHA256SUMS"),
        outputs=outputs,
        times=times,
        warnings={
            k: audit["scan"][k] for k in ("uncovered", "saturated") if audit["scan"][k]
        },
    )
    with (dest / "run.json").open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-files", type=Path, nargs=2, required=True, metavar=("R1", "R2")
    )
    parser.add_argument("--output-folder", type=Path, required=True)

    args = parser.parse_args()
    print(
        json.dumps(
            run(
                [p.resolve() for p in args.input_files],
                args.output_folder.resolve(),
            ),
            sort_keys=True,
            allow_nan=False,
        )
    )
