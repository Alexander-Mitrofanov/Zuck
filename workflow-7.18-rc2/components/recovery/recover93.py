"""Restore selected extras alongside Context on small paired libraries. Python standard library."""

import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

RAPID = "Rapid recovery"
JOINT = "Joint recovery"
MODES = (RAPID, JOINT)
PARENT = "Context"
VERSION = "context-recovery-1"
TRANS = str.maketrans("ACGT", "TGCA")


def need(test, message):
    if not test:
        raise ValueError(message)


def words(links):
    return {s for r, s in links}


def to_links(chosen):
    items = {(v["repeat"], v["spacer"]) for v in chosen["links"]}
    need(
        words(items) == set(chosen["spacer"]), "Spacer set disagrees with associations"
    )
    return items


def shorter(s):
    """All substrings that remove one to four terminal letters in total."""
    for d in range(1, min(5, len(s))):
        for i in range(d + 1):
            t = s[i : len(s) - d + i]
            yield min(t, t.translate(TRANS)[::-1])


def features(prior, context, other, candidates, rows):
    """Key each missing word only by evidence from the designated callers."""
    refs = words(context)
    repeats = {r for r, s in context}
    rapid = words(prior)
    extra = (rapid | words(other)) - refs
    if not extra:
        return {}
    contained = {u for s in refs for u in shorter(s)}
    near = {s for r, s, p, n in rows if 0.425 <= p < 0.475}
    owners = defaultdict(set)
    sources = defaultdict(set)
    for symbol, items in [("R", prior), ("Z", other)]:
        for r, s in items:
            if s in extra:
                owners[s].add(r)
                sources[s].add(symbol)
    scores = {}
    for v in candidates:
        s = v["word"]
        if s in extra and s in rapid:
            scores[s] = max(scores.get(s, (-1, False)), (v["score"], v["intact"] > 0))
    result = {}
    for s in sorted(extra):
        group = "".join(sorted(sources[s]))
        seen = int(not owners[s].isdisjoint(repeats))
        close = int(s in contained or any(u in refs for u in shorter(s)))
        band, direct = 0, 0
        if s in rapid:
            best, intact = scores[s]
            need(0.425 <= best <= 1, "Parent score")
            band = 1 + int(best >= 0.475) + int(best >= 0.75)
            direct = int(intact)
        key = f"{group}/{seen}/{int(s in near)}/{close}/{band}/{direct}"
        result[s] = (key, sorted(owners[s]))
    return result


def allow(cell):
    hit, n = cell
    need(
        type(hit) is int and type(n) is int and 0 <= hit <= n, "Invalid training counts"
    )
    return n >= 12 and 5 * (hit + 1) >= 2 * (n + 2)


def resolve(model, prior, context, other, candidates, rows):
    need(
        model["version"] == VERSION and set(model["tables"]) == set(MODES),
        "Invalid model",
    )
    result = {}
    evidence = {}
    for mode in MODES:
        extra = features(
            prior, context, other if mode == JOINT else set(), candidates, rows
        )
        bank = model["tables"][mode]
        kept = set(context)
        checks = {}
        for s, (key, owners) in extra.items():
            pair = bank.get(key, [0, 0])
            use = allow(pair)
            if use:
                kept.update((r, s) for r in owners)
            checks[s] = [key, *pair, use, owners]
        result[mode] = kept
        evidence[mode] = checks
    return result, evidence


def verified(path, expected):
    b = path.read_bytes()
    need(sha256(b).hexdigest() == expected, "Digest mismatch for " + str(path))
    return json.loads(gzip.decompress(b) if path.suffix == ".gz" else b)


def files(add, seven):
    doc = json.loads((add / "run.json").read_bytes())
    proof = json.loads((seven / "zuck717.json").read_bytes())
    need(
        doc["inputs"] == [r["sha256"] for r in proof["inputs"]]
        and len(set(doc["inputs"])) == 2,
        "Different ordered mate digests",
    )
    p = verified(add / "rapid3" / "decisions.json", doc["original"]["decisions.json"])
    q = verified(add / "decisions.json", doc["outputs"]["decisions.json"])
    t = verified(seven / "decisions.json", proof["outputs"]["decisions.json"])
    a = q["alternative"]
    prior = to_links(p["chosen"])
    context = to_links(a["chosen"])
    need(
        q["pairs"] == p["pairs"] == doc["pairs"]
        and prior == set(map(tuple, q["comparison"]["prior"]))
        and context == set(map(tuple, q["comparison"]["replacement"])),
        "Unverified placement",
    )
    rows = [
        [v["owner"], v["word"], v["score"], v["intact"]]
        for v in a["candidates"]
        if v["score"] >= 0.425
    ]
    return doc["inputs"], (prior, context, to_links(t["chosen"]), p["candidates"], rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("additions", "seven", "table", "output"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    args = parser.parse_args()
    model = verified(args.table, args.sha256)
    ids, arguments = files(args.additions, args.seven)
    answers, events = resolve(model, *arguments)
    args.output.mkdir(exist_ok=False)
    for mode, filename in [
        (RAPID, "rapid.tsv"),
        (JOINT, "joint.tsv"),
        (PARENT, "context.tsv"),
    ]:
        with (args.output / filename).open("x", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["repeat", "spacer"])
            writer.writerows(sorted(answers.get(mode, arguments[1])))
    with (args.output / "audit.json").open("x") as f:
        json.dump(
            dict(inputs=ids, version=VERSION, table=args.sha256, decisions=events),
            f,
            sort_keys=True,
            allow_nan=False,
        )


if __name__ == "__main__":
    main()
