#!/usr/bin/env python3
"""Rank one Zuck entries table for human review, retaining every native type.

The two frozen models estimate disagreement with a computational annotation
panel and absence of an exact sequence in simulated sources. Neither score is
a calibrated probability of a biologically false array. Both are exploratory
outside the original 1x and 3x simulations. All decisions are advisory.
"""

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path


MODEL_PATH = Path(__file__).resolve().with_name("model.json")
MODEL_SHA256 = "dd4af47162c6593f4d998371b5a8f5e15d0a2dbd85e85077d40bd54bec870771"
REGIMES = ("low", "intermediate", "high", "mixed", "uncertain")
_INPUT = {
    "origin",
    "family_repeat",
    "spacer",
    "canonical_spacer",
    "templates",
    "full_pairs",
}
_FEATURES = (
    "shared15",
    "sparse15",
    "family15",
    "shared_fraction",
    "sparse",
    "templates",
    "full_pairs",
    "missing",
    "length",
    "gc",
    "triplet_fraction",
    "repeat_length",
    "family_size",
    "length_deviation",
)
OUTPUT_FIELDS = (
    "off_panel_score",
    "absent_score",
    "ml_scope",
    "ml_review",
    "weaker_neighbor",
    "family_count",
    "family_terminal15",
    "family_internal15",
    "boundary_review",
    *_FEATURES,
)
_BASES = "ACGTN"
_COMPLEMENT = str.maketrans(_BASES, "TGCAN")
_K = 15


def _rc(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


def _canonical(sequence):
    return min(sequence, _rc(sequence))


def _words(sequence):
    for i in range(len(sequence) - _K + 1):
        yield _canonical(sequence[i : i + _K])


def _load_models(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != MODEL_SHA256:
        raise ValueError("Unexpected Zuck 7.1 model checksum")
    models = json.loads(raw)
    if any(model["names"] != sorted(_FEATURES) for model in models.values()):
        raise ValueError("The frozen model and review feature schema differ")
    return models


def predict(model, x):
    """Apply the training partition's centering and scaling without refitting."""
    terms = zip(
        model["names"],
        model["centers"],
        model["scales"],
        model["coefficients"],
        strict=True,
    )
    z = model["intercept"] + math.fsum(b * ((x[k] - m) / s) for k, m, s, b in terms)
    q = math.exp(-abs(z))
    return 1.0 / (1.0 + q) if z >= 0 else q / (1.0 + q)


def _one_parent(repeat, seq, parents):
    """Query single substitutions in repeat orientation without pairwise scans."""
    peers = set()
    for i, current in enumerate(seq):
        for base in _BASES:
            if base != current:
                parent = parents.get((repeat, seq[:i] + base + seq[i + 1 :]))
                if parent:
                    peers.add(parent)
                    if len(peers) > 1:
                        return False
    return len(peers) == 1


def _records(entries):
    families, members = defaultdict(set), defaultdict(set)
    sparse, support, parents, singles = set(), {}, {}, {}
    copies = Counter()
    for row in entries:
        if not _INPUT.issubset(row) or any(row[k] is None for k in _INPUT):
            raise ValueError("Incomplete native entry")
        key, rep, seq = row["canonical_spacer"], row["family_repeat"], row["spacer"]
        if (
            not rep
            or not seq
            or set(rep + seq).difference(_BASES)
            or _canonical(seq) != key
        ):
            raise ValueError("Invalid repeat or strand-canonical spacer")
        family = _canonical(rep)
        families[key].add(family)
        members[family].add(key)
        copies[key] += 1
        if row["origin"] == "sparse_junction":
            sparse.add(key)
        if row["templates"] == row["full_pairs"] == "":
            continue
        count, full = int(row["templates"]), int(row["full_pairs"])
        if not 0 <= full <= count:
            raise ValueError("Inconsistent template counts")
        # A graph entry has missing support. Repeated entries may share reads.
        support[key] = max(support.get(key, (0, 0)), (count, full))
        oriented = seq if rep == family else _rc(seq)
        if count >= 2:
            parents[family, oriented] = key
        elif count == 1:
            singles[key] = family, oriented

    # One vote per distinct word per canonical type. Keep a single family
    # index at a time, rebuilding short words from the source strings.
    all_counts, sparse_counts = Counter(), Counter()
    for s in families:
        words = set(_words(s))
        all_counts.update(words)
        if s in sparse:
            sparse_counts.update(words)
    terminal, internal, medians = set(), set(), {}
    for family, types in members.items():
        medians[family] = statistics.median(map(len, types))
        if len(types) < 2:
            continue
        local = Counter(w for s in types for w in set(_words(s)))
        for s in types:
            for i, word in enumerate(_words(s)):
                if local[word] > 1:
                    # Position refers to the focal type. The other type can
                    # contain this word anywhere, on either strand.
                    if i == 0 or i + _K == len(s):
                        terminal.add(s)
                    else:
                        internal.add(s)

    for s in sorted(families):
        repeats = families[s]
        words = set(_words(s))
        shared = [w for w in words if all_counts[w] > 1]
        count, full = support.get(s, (0, 0))
        length = len(s)
        x = dict(
            shared15=int(bool(shared)),
            sparse15=int(s in sparse and any(sparse_counts[w] > 1 for w in shared)),
            family15=int(s in terminal or s in internal),
            shared_fraction=len(shared) / max(1, len(words)),
            sparse=int(s in sparse),
            templates=count,
            full_pairs=full,
            missing=int(s not in support),
            length=length,
            gc=(s.count("C") + s.count("G")) / length,
            triplet_fraction=len({s[i : i + 3] for i in range(length - 2)})
            / max(1, length - 2),
            repeat_length=min(map(len, repeats)),
            family_size=max(len(members[r]) for r in repeats),
            length_deviation=min(abs(length - medians[r]) for r in repeats),
        )
        weak = copies[s] == 1 and s in singles and _one_parent(*singles[s], parents)
        if len(repeats) > 1:
            boundary = "multiple_families"
        elif s in terminal:
            boundary = "terminal_and_internal" if s in internal else "terminal_only"
        elif s in internal:
            boundary = "internal_only"
        else:
            boundary = "no_shared_family_word"
        yield (
            s,
            x,
            dict(
                weaker_neighbor=int(weak),
                family_count=len(repeats),
                family_terminal15=int(s in terminal),
                family_internal15=int(s in internal),
                boundary_review=boundary,
            ),
        )


def _review(regime, x, diagnostics, off_panel, absent):
    # Retain numerical scores even on abstention for transfer evaluation.
    if regime != "low":
        return "abstain_coverage"
    if diagnostics["family_count"] > 1:
        return "abstain_multiple_families"
    if x["missing"]:
        return "abstain_missing_counts"
    if off_panel >= 0.5 and absent >= 0.5:
        return "review_both"
    if off_panel >= 0.5:
        return "review_annotation"
    if absent >= 0.5:
        return "review_sequence"
    return "unresolved"


def evaluate(entries, regime, *, model_path=MODEL_PATH):
    """Score one library. All clustering and word counts are library-local."""
    if regime not in REGIMES:
        raise ValueError(f"Unknown coverage regime {regime!r}")
    models = _load_models(model_path)
    scope = "low_depth_exploratory" if regime == "low" else "out_of_domain"
    result = {}
    for s, x, diagnostics in _records(entries):
        off_panel = predict(models["off_panel"], x)
        absent = predict(models["absent"], x)
        result[s] = dict(
            off_panel_score=off_panel,
            absent_score=absent,
            ml_scope=scope,
            ml_review=_review(regime, x, diagnostics, off_panel, absent),
            **diagnostics,
            **x,
        )
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entries", type=Path, help="One native read_first_entries.tsv")
    parser.add_argument(
        "--regime",
        choices=REGIMES,
        default="uncertain",
        help="Use the inferred regime in coverage_routing.json",
    )
    parser.add_argument(
        "--model", type=Path, default=MODEL_PATH, help="Frozen 7.1 model.json"
    )
    args = parser.parse_args(argv)
    try:
        with args.entries.open(encoding="utf-8", newline="") as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            if not _INPUT.issubset(rows.fieldnames or ()):
                raise ValueError("Expected read_first_entries.tsv columns")
            scored = evaluate(rows, args.regime, model_path=args.model)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    out = csv.DictWriter(
        sys.stdout,
        ("canonical_spacer", *OUTPUT_FIELDS),
        delimiter="\t",
        lineterminator="\n",
    )
    out.writeheader()
    for key, row in scored.items():
        out.writerow(dict(canonical_spacer=key, **row))


if __name__ == "__main__":
    main()
