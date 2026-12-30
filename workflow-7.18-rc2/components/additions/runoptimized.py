#!/usr/bin/env python3
"""Run the requested frozen Rapid policy with native interval evidence."""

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


from runquick import VERSION as SECOND
from runcontext import (
    VERSION as THIRD,
    validate,
    first,
    revise,
    linkscores,
    detail,
    verify as parent,
)
from runrapid import require, plain, sha, export
from runfast import accept
from fastdetect17 import native
from wide19 import collect
from evidence20 import intervals

ENGINE = "native-interval-1"
NEEDED = "runoptimized.py evidence20 evidence20.cpp evidence20.py interval20.hpp vote20.hpp allele20.hpp engine.json".split()


def verify(root):
    pins = parent(root)
    require(set(NEEDED) <= pins.keys(), "Missing interval components")
    return pins


def compute(
    scanner,
    index,
    accelerator,
    paths,
    settings,
    model,
    gate,
    config,
    components,
    method,
    *,
    collector=collect,
):
    require(method in (1, 2, 3) and settings["linked_only"], "Unknown output policy")
    if method != 3:
        config = dict(
            owners=None,
            adjust=0,
            model="legacy",
            blend=0,
            cut=settings["rule"]["cutoff"],
        )
        components = dict(link=None, owner=None)
    executable = scanner
    start = perf_counter()
    context = validate(config, components)
    if context:
        v = collector(executable, index, paths, settings, model, gate)
    else:
        v = first(executable, paths, settings, model, gate)
    notes, raw, old, initial, kept, base, evidence_rows = v
    n = notes["pairs"]
    require(set(base) == set(initial), "Missing first-pass evidence")
    if method == 1:
        kept = initial
    st = perf_counter()
    selected, proposals, confidence, predicted = revise(
        raw, old, kept, evidence_rows, config, components
    )
    audit = detail(notes, base, evidence_rows, old, predicted, confidence, context)
    filtered = perf_counter()
    total, recruited, lines = native(executable, paths, selected)
    require(n == total, "Mismatched pass")
    placement = perf_counter()
    rows = intervals(accelerator, selected, lines, proposals, confidence)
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

    if method != 3:
        for record in evidence:
            record.pop("previous_interval")
    if method == 2:
        audit = dict(configuration=gate["config"], families=base)
    elif method == 3:
        audit = dict(configuration=config, **audit)
    else:
        audit = None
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


def run(paths, dest, method, *, collector=collect):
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
        policy["version"] == THIRD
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

    engine = json.loads((ROOT / "engine.json").read_bytes())
    require(
        engine == dict(version=ENGINE, digest=digest["evidence20"])
        and os.access(ROOT / "evidence20", os.X_OK),
        "Invalid evidence binary",
    )
    before = [sha(p) for p in paths]
    with tempfile.TemporaryDirectory() as name:
        inputs = plain(paths, Path(name))
        result, times, audit = compute(
            ROOT / "rapid18",
            ROOT / "seed19",
            ROOT / "evidence20",
            inputs,
            settings,
            model,
            gate,
            config,
            components,
            method,
            collector=collector,
        )
    require(
        digest == verify(ROOT) and before == [sha(p) for p in paths], "Changed input"
    )
    outputs = export(dest, result)
    if audit is not None:
        proof = dest / ("context.json" if method == 3 else "screen.json")
        with proof.open("x") as f:
            json.dump(audit, f, sort_keys=True, allow_nan=False)
        outputs[proof.name] = sha(proof)
    require(
        len(outputs) == (4 if method == 1 else 5)
        and all(sha(dest / k) == v for k, v in outputs.items()),
        "Different outputs",
    )
    warnings = (
        {k: audit["scan"][k] for k in ("uncovered", "saturated") if audit["scan"][k]}
        if method == 3
        else {}
    )
    doc = dict(
        version={1: settings["version"], 2: SECOND, 3: THIRD}[method],
        engine=ENGINE,
        policy=method,
        scanner="rapid18",
        pairs=result["pairs"],
        inputs=before,
        package=sha(ROOT / "SHA256SUMS"),
        outputs=outputs,
        times=times,
        warnings=warnings,
    )
    with (dest / "run.json").open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--policy",
        type=int,
        choices=[1, 2, 3],
        required=True,
        help="Frozen Rapid policy",
    )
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
                args.policy,
            ),
            sort_keys=True,
            allow_nan=False,
        )
    )
