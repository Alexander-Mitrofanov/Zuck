"""Recover the pre-assembly spacer inventory from a sealed 7.11 result."""

import argparse
import json
from pathlib import Path
from stream11 import sha


def recover(decisions):
    """Undo just those accepted consensuses without a full-length observation."""
    ev = decisions["evidence"]
    primary = set(decisions["chosen"]["spacer"])
    for row in ev["decisions"]:
        if row["accepted"] and row["reason"] == "assemble":
            proposal = row["proposal"]
            original = set(row["family"])
            if proposal not in primary or original & primary or len(original) < 2:
                raise ValueError("Invalid assembly ledger")
            primary.remove(proposal)
            primary.update(original)
    return sorted(primary)


def run(root, output):
    receipt = json.loads((root / "zuck711.json").read_bytes())
    ledger = root / "decisions.json"
    if receipt["version"] != "7.11-research" or receipt["outputs"][
        "decisions.json"
    ] != sha(ledger):
        raise ValueError("Unexpected 7.11 result")
    seqs = recover(json.loads(ledger.read_bytes()))
    with output.open("x") as f:
        for i, s in enumerate(seqs, 1):
            print(f">preassembly_spacer_{i}", s, sep="\n", file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("result711", type=Path)
    p.add_argument("output_fasta", type=Path)
    args = p.parse_args()
    run(args.result711, args.output_fasta)
