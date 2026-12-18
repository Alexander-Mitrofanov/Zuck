#!/usr/bin/env python3
"""Separate weak repeat calls with no surviving spacer into a review file."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import math
import evidence80 as ev

CUTOFF = 0.65
LIMIT = 512
VERSION = "7.9-repeat-screen-1"
PACKAGE = {
    "README.md": "522bf2328a0334707e9c4ac119cbdc0b2c44a5febd899f211e54b66f5decd72b",
    "assembly79.py": "b2bf0063727dfe777acce84d9f14d6cb5bd00918a54ca8e339176cb2764862c6",
    "policy.json": "12c3c08e30086a72c66cdd9fe8cd9d2d72d12fb12d186803d51393ef6b7e291a",
    "policy79.py": "f18fddf6da6adff3df9c5f5800393567d546d090fa182a5b050c483e1643aaf8",
    "recruit79": "a6bf4a14e9a552293fdc37b10fe0aa2c32c9d3a58e592210fd2f1ba0f77786f5",
    "zuck79.py": "1aca0e496ad0b0d549155864a1f1595f59b6179e60c330eac8f6699f4f980f3e",
}
EVIDENCE_SHA = "ffd91cfc74051bd5473a9c5b0d21f5fa3d0f1cf64992955d229f1da4f944b707"
NATIVE = Path("v76/v75/v74/v73/v72/v71/native70/read_first_entries.tsv")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def reason(z):
    if z["added_owner"]:
        return "recovery_owner"
    if z["surviving"]:
        return "linked_spacer"
    if not z["raw"] or not z["members"] or not z["has_cut"]:
        return "incomplete"
    if z["high"]:
        return "prior_high"
    if z["competitor"]:
        return "similar_repeat"
    if z["stable"] == 2:
        return "stable_ends"
    if not math.isfinite(z["risk"]) or not CUTOFF <= z["risk"] <= 1:
        return "risk_guard"
    return "unlinked_review"


def screen(raw, linked, scores, members, pred, limited=False):
    base = set(linked["repeat"])
    if limited or len(base) > LIMIT:
        return base, [
            dict(
                sequence=r,
                decision="retain",
                reason="upstream_limit" if limited else "screen_limit",
            )
            for r in sorted(base)
        ]
    features, owners = ev.family_data(raw, linked, scores, members, pred)
    seen = {z["repeat"] for z in pred["cuts"]}
    retained = set()
    rows = []
    for r, z in features.items():
        z = dict(z, has_cut=int(r in seen))
        why = reason(z)
        take = why != "unlinked_review"
        if take:
            retained.add(r)
        rows.append(dict(**z, decision="retain" if take else "review", reason=why))
    require(all(rs <= retained for rs in owners.values()), "Spacer owner loss")
    return retained, rows


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fasta(p):
    lines = p.read_text().splitlines()
    data = {}
    for h, s in zip(lines[::2], lines[1::2], strict=True):
        require(
            h.startswith(">")
            and s
            and not s.strip("ACGTN")
            and ev.canon(s) == s
            and s not in data,
            "Bad type inventory",
        )
        data[s] = h
    return data


def run(d77, d78, d79, out):
    require(not out.exists() or not any(out.iterdir()), "Use an empty output folder")
    require(sha(Path(ev.__file__)) == EVIDENCE_SHA, "Unexpected evidence module")
    files = {}

    def track(p, want=None):
        h = sha(p)
        require(want is None or h == want, "Changed file " + str(p))
        files[p] = h
        return p

    def load(p, want=None):
        return json.loads(track(p, want).read_text())

    current = load(d79 / "zuck79.json")
    require(
        current["version"] == "7.9-research"
        and current["package"] == PACKAGE
        and current["policy"]["approved"]
        and current["policy"]["rule"]["min_anchor"] == 19,
        "Expected the approved 7.9 package",
    )
    prior = load(d78 / "zuck78.json", current["baseline_sha256"])
    require(
        prior["version"] == "7.8-research-r2"
        and prior["default"] == "linked"
        and prior["inputs"] == current["inputs"]
        and prior["limit"] == current["limit"],
        "Mixed upstream results",
    )
    info = load(d77 / "zuck77.json", prior["baseline_sha256"])
    for sub, name in (("v76", "zuck76.json"), ("v76/v75", "zuck75.json")):
        info = load(d77 / sub / name, info["baseline_sha256"])
    members = table(track(d77 / "v76/v75/members.tsv", info["outputs"]["members.tsv"]))
    require(
        all(z["family_confidence"] in ("high", "possible", "review") for z in members),
        "Unknown member confidence",
    )
    raw = table(track(d77 / NATIVE, prior["native_sha256"]))
    scores = {
        k: table(track(d78 / (k + "s.tsv"), prior["outputs"][k + "s.tsv"]))
        for k in ("repeat", "spacer")
    }
    linked = {
        k: [z["sequence"] for z in items if z["exported"] == "1"]
        for k, items in scores.items()
    }
    for name in (
        "spacers.fasta",
        "repeats.fasta",
        "additions.fasta",
        "boundaries.tsv",
        "candidates.tsv",
    ):
        track(d79 / name, current["outputs"][name])
    repeat_headers = fasta(d79 / "repeats.fasta")
    spacers = fasta(d79 / "spacers.fasta")
    additions = fasta(d79 / "additions.fasta")
    require(
        set(repeat_headers) == set(linked["repeat"])
        and set(spacers) == set(linked["spacer"]) | set(additions),
        "Inventory drift",
    )
    cuts = table(d79 / "boundaries.tsv")
    for z in cuts:
        for k in z.keys() - {"repeat", "proposed"}:
            z[k] = int(z[k])
    pred = dict(cuts=cuts, rows=table(d79 / "candidates.tsv"), chosen=sorted(spacers))
    require(
        set(additions)
        == {r["sequence"] for r in pred["rows"] if r["decision"] == "add"},
        "Detached additions",
    )
    kept, rows = screen(raw, linked, scores, members, pred, current["limit"])
    require(all(sha(p) == h for p, h in files.items()), "Inputs changed")
    out.mkdir(exist_ok=True, parents=True)
    review = repeat_headers.keys() - kept
    outputs = {}
    for name, words in (
        ("screened_repeats.fasta", kept),
        ("review_repeats.fasta", review),
    ):
        file = out / name
        with file.open("x") as f:
            for s in sorted(words):
                f.write(f"{repeat_headers[s]}\n{s}\n")
        outputs[name] = sha(file)
    name = "decisions.tsv"
    with (out / name).open("x", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]) if rows else ["sequence", "decision", "reason"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    outputs[name] = sha(out / name)
    receipt = dict(
        version=VERSION,
        cutoff=CUTOFF,
        files={str(p.resolve()): h for p, h in files.items()},
        outputs=outputs,
        code=sha(Path(__file__)),
        module=EVIDENCE_SHA,
        retained=len(kept),
        reviewed=len(review),
        spacers=len(spacers),
        limited=bool(current["limit"] or len(repeat_headers) > LIMIT),
    )
    with (out / "screen.json").open("x") as f:
        json.dump(receipt, f, sort_keys=True, indent=2, allow_nan=False)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("result77", "result78", "result79", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    p = parser.parse_args()
    try:
        r = run(p.result77, p.result78, p.result79, p.output)
    except (OSError, ValueError, TypeError, KeyError, IndexError) as e:
        parser.error(str(e))
    print(r["retained"], "retained,", r["reviewed"], "for review")


if __name__ == "__main__":
    main()
