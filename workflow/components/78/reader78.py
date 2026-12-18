"""Inputs shared by the independent scorer and the cohort benchmark."""

import csv
import subprocess
from pathlib import Path
import features78

NATIVE = "v76/v75/v74/v73/v72/v71/native70/read_first_entries.tsv"


def table(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def scan(executable, work, words, mates, assembly=(), expected=None):
    if len(mates) not in (1, 2):
        raise ValueError("Provide one plain FASTQ or a mate pair")
    targets = work / "queries.txt"
    output = work / "measurements.tsv"
    targets.write_text("".join(w + "\n" for w in sorted(words)))
    with output.open("xb") as f:
        r = subprocess.run(
            [
                executable,
                targets,
                mates[0],
                mates[1] if len(mates) == 2 else "-",
                *assembly,
            ],
            stdout=f,
            stderr=subprocess.PIPE,
            stdin=subprocess.DEVNULL,
        )
    if r.returncode:
        raise ValueError("Read audit failed " + r.stderr.decode(errors="replace")[:200])
    if expected is not None and int(r.stderr) != expected:
        raise ValueError("Scan pair count differs")
    values = {}
    present = set()
    for z in table(output):
        w = z["word"]
        if int(z["present"]):
            present.add(w)
        values[w] = {k: float(z[k]) for k in ("fragments", "offsets", "qmean", "qmin")}
    if set(values) != set(words):
        raise ValueError("Missing scanner evidence")
    return values, present


def inventories(folder):
    raw = table(folder / NATIVE)
    base = folder / "v76/v75"
    reps = {features78.canon(z["family_repeat"]) for z in table(base / "arrays.tsv")}

    def fasta(path):
        lines = path.read_text().splitlines()
        words = {features78.canon(w) for w in lines[1::2]}
        if len(words) * 2 != len(lines) or not all(
            h.startswith(">") for h in lines[::2]
        ):
            raise ValueError("Invalid FASTA")
        return words

    full = fasta(folder / "spacers.fasta")
    linked = fasta(folder / "linked.fasta")
    if not linked <= full:
        raise ValueError("Invalid 7.7 subset")
    return (
        raw,
        dict(repeat=sorted(reps), spacer=sorted(full)),
        dict(repeat=sorted(reps), spacer=sorted(linked)),
    )
