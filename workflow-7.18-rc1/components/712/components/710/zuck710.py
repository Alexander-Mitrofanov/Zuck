"""Zuck 7.10 research candidate. Refine the previous standalone inventory."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from stream91 import sha, subset
from reconstruct91 import inspect, make_input, context

MODEL = "c86ad3db9e065951bfeff4fe53b3df77791ea78dbb032e1334f61cfc7b2abc2f"
COUNCIL = "82984801f6ae182a5529806777ace5a440024861521b6b0f339472a9c3a7df04"
VERSION = "7.10-research"
MODULES = "zuck710.py reconstruct91.py polish91.py stream91.py".split()


def check(ok, why):
    if not ok:
        raise ValueError(why)


def resolve(data, evidence, mode="combined"):
    """Never chain edits. Defer a spacer with both a length and a base proposal."""
    check(
        mode in {"combined", "boundaries", "substitutions", "separate"}, "Unknown rule"
    )
    by, owners = context(data)
    r0 = set(data["primary"]["repeat"])
    s0 = set(data["primary"]["spacer"])
    trims = evidence["trims"] if mode != "substitutions" else {}
    # A singleton repeat can be a rare allele. Retain the sequence unless a
    # dominant, stable sibling also explains its surviving spacer links.
    variants = {}
    if mode != "substitutions":
        for v in evidence["repeat_evidence"]:
            if not v["primary"]:
                continue
            r, t = v["word"], v["other"]
            if (
                v["n"] <= 1
                and v["dominant"] >= 12
                and v["diverse"] >= 6
                and len(by[t]) >= 6
                and by[r]
                and by[r] <= by[t]
                and r not in trims
                and t not in trims
                and data["strength"][t] > data["strength"][r]
                and r not in trims.values()
            ):
                variants.setdefault(r, set()).add(t)
    remap = {
        **trims,
        **{r: next(iter(ts)) for r, ts in variants.items() if len(ts) == 1},
    }
    check(
        remap.keys() <= r0 and set(remap.values()) <= r0 - remap.keys(), "Repeat chain"
    )
    ext = evidence["extensions"] if mode != "substitutions" else {}
    edits = {
        s: v["proposal"]
        for s, v in evidence["edits"].items()
        if v["accept"]
        and mode != "boundaries"
        and (mode != "separate" or not v["merge"])
    }
    changes = {}
    counts = Counter(ext.values()) + Counter(edits.values())
    frozen = set(edits.values())
    for s, t in sorted({**edits, **ext}.items()):
        if s in edits and s in ext or s in frozen or counts[t] > 1:
            continue
        changes[s] = t
    check(
        changes.keys() <= s0 and not changes.keys() & set(changes.values()),
        "Spacer chain",
    )
    emitted = (s0 - changes.keys()) | set(changes.values())
    links = sorted(
        {(remap.get(r, r), changes.get(s, s)) for s in s0 for r in owners[s]}
    )
    check({s for _, s in links} == emitted, "Unassigned spacer")
    return dict(
        repeat=sorted(r0 - remap.keys()),
        spacer=sorted(emitted),
        repeat_map=remap,
        spacer_map=changes,
        links=[
            dict(repeat=r, spacer=s, repeat_primary=int(r in r0 - remap.keys()))
            for r, s in links
        ],
    )


def load_data(result, review, mates):
    previous = result / "zuck79.json"
    cuts = result / "boundaries.tsv"
    prior = json.loads(previous.read_bytes())
    ml = json.loads((review / "council.json").read_bytes())
    check(
        ml["model"] == MODEL
        and ml["code"] == COUNCIL
        and ml["xml"] is None
        and ml["thresholds"]
        == dict(repeat=dict(primary=0.21), spacer=dict(primary=0.17)),
        "Expected standalone model",
    )
    check(
        prior["version"] == "7.9-research"
        and not prior["limit"]
        and prior["policy"]["approved"],
        "Ineligible 7.9 result",
    )
    for p in (previous, cuts):
        check(
            [v for k, v in ml["inputs"].items() if Path(k).name == p.name] == [sha(p)],
            "Mixed input directories",
        )
    check(
        [sha(p) for p in mates] == [m["sha256"] for m in prior["inputs"]],
        "Different mates",
    )

    def table(p):
        with p.open(newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    for name in (
        "scores.tsv",
        "primary/links.tsv",
        "primary/repeats.fasta",
        "primary/spacers.fasta",
    ):
        check(sha(review / name) == ml["outputs"][name], "Changed model output")
    scores = table(review / "scores.tsv")
    sets = {}
    for k in ("repeat", "spacer"):
        selected = {
            v["sequence"] for v in scores if v["target"] == k and int(v["primary"])
        }
        words = (review / "primary" / (k + "s.fasta")).read_text().splitlines()[1::2]
        check(sorted(selected) == sorted(words), "Inventory mismatch")
        sets[k] = selected
    rows = table(cuts)
    for z in rows:
        for key in z.keys() - {"repeat", "proposed"}:
            z[key] = int(z[key])
    return make_input(sets, table(review / "primary/links.tsv"), rows, scores), prior


def run(result, review, mates, exe, output):
    data, prior = load_data(result, review, mates)
    check(not output.exists() or not any(output.iterdir()), "Choose an empty directory")
    words = set(data["strength"]) | {s for r, s in data["links"]}
    reads = subset(exe, mates, words, prior["pairs"])
    evidence = inspect(data, reads)
    chosen = resolve(data, evidence)
    check((data, prior) == load_data(result, review, mates), "Changed input")
    output.mkdir(parents=True, exist_ok=True)
    for k in ("repeat", "spacer"):
        for prefix, seqs in (("", chosen[k]), ("review_", sorted(chosen[k + "_map"]))):
            with (output / (prefix + k + "s.fasta")).open("x") as f:
                for i, s in enumerate(seqs, 1):
                    print(f">z710_{prefix}{k}_{i}", s, sep="\n", file=f)
    with (output / "links.tsv").open("x", newline="") as f:
        out = csv.DictWriter(
            f,
            fieldnames=["repeat", "spacer", "repeat_primary"],
            delimiter="\t",
            lineterminator="\n",
        )
        out.writeheader()
        out.writerows(chosen["links"])
    with (output / "decisions.json").open("x") as f:
        json.dump(
            dict(chosen=chosen, evidence=evidence), f, sort_keys=True, allow_nan=False
        )
    receipt = dict(
        version=VERSION,
        inputs=prior["inputs"],
        baseline=sha(review / "council.json"),
        recruit=sha(exe),
        recruited=len(reads),
        sources={k: sha(Path(__file__).parent / k) for k in MODULES},
        outputs={p.name: sha(p) for p in output.iterdir()},
    )
    with (output / "zuck710.json").open("x") as f:
        json.dump(receipt, f, sort_keys=True, allow_nan=False)
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("result79", "standalone", "recruit79", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--input-files", type=Path, nargs=2, required=True)
    opts = p.parse_args()
    print(
        json.dumps(
            run(
                opts.result79,
                opts.standalone,
                opts.input_files,
                opts.recruit79,
                opts.output,
            ),
            sort_keys=True,
        )
    )
