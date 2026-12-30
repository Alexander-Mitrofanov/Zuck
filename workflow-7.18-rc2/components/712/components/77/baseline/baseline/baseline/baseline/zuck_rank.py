"""Rank retained 7.2 calls for review using a frozen ridge logistic model.

The target combines absence from simulated source contigs with competition in
one computational annotation panel. Scores order a review queue. They cannot
establish that a sequence is erroneous or that an array is biologically false.
"""

import math


VERSION = "zuck-7.3-queue-v1"
TARGET = "source_absent AND competition"
_REASONS = (
    "replicated",
    "intact_unit",
    "weak_parent",
    "insufficient_family_evidence",
    "additional_allele_witness",
    "missing_junction",
)
_FLAGS = ("missing", "sparse", "weaker_neighbor", "family15")
_RATES = ("off_panel_score", "absent_score", "shared_fraction")
_SUPPORT = ("templates", "full_pairs", "family_size")
_PEERS = ("intact_hits", "junction_fragments", "parent_fragments", "other_parents")
_HITS = ("q30_hits", "q30_peer_hits")
NAMES = sorted(
    [
        *_FLAGS,
        *_RATES,
        *("log_" + k for k in (*_SUPPORT, *_PEERS, *_HITS)),
        *("reason_" + k for k in _REASONS),
        "singleton",
        "fragment_scan",
        "quality_pair",
        "quality_difference",
        "ambiguous_neighbor",
    ]
)


def _count(v):
    n = int(v)
    if n < 0:
        raise ValueError("Negative support")
    return n


def features(review, decision):
    """Explicit allowlist shared by fitting and inference. Keys join rows only."""
    x = {k: int(review[k]) for k in _FLAGS}
    if any(v not in (0, 1) for v in x.values()):
        raise ValueError("Invalid evidence flag")
    for k in _RATES:
        x[k] = float(review[k])
        if not 0 <= x[k] <= 1:
            raise ValueError(f"Invalid {k}")
    for k in _SUPPORT:
        x["log_" + k] = math.log1p(_count(review[k]))
    x["singleton"] = int(int(review["templates"]) == 1)
    for k in _PEERS:
        x["log_" + k] = math.log1p(_count(decision[k] or 0))
    x["fragment_scan"] = int(decision["intact_hits"] != "")
    for k in _REASONS:
        x["reason_" + k] = int(decision["error_reason"] == k)
    x["ambiguous_neighbor"] = int(review["q30_reason"] == "ambiguous_neighbor")
    for k in _HITS:
        x["log_" + k] = math.log1p(_count(review[k] or 0))
    # Both qualities must be observed. A measured tie differs from no scan.
    q, p = review["q30_max"], review["q30_peer_max"]
    measured = q != "" and p != ""
    x["quality_pair"] = int(measured)
    x["quality_difference"] = _count(p) - _count(q) if measured else 0
    return x


def _terms(model):
    if (
        model["version"] != VERSION
        or model["target"] != TARGET
        or model["names"] != NAMES
        or not math.isfinite(model["intercept"])
    ):
        raise ValueError("Unexpected queue model")
    terms = list(
        zip(
            NAMES, model["centers"], model["scales"], model["coefficients"], strict=True
        )
    )
    for _, m, s, b in terms:
        if not all(map(math.isfinite, (m, s, b))) or s <= 0:
            raise ValueError("Invalid queue model transform")
    return terms


def evaluate(native, review, decisions, model):
    """Return scores for exactly the requested 7.2 calls, preserving all inputs."""
    terms = _terms(model)
    result = {}
    for key in sorted(native):
        if (
            key not in review
            or key not in decisions
            or int(decisions[key]["retained"]) != 1
        ):
            raise ValueError("Expected complete evidence for a retained 7.2 call")
        x = features(review[key], decisions[key])
        z = model["intercept"] + math.fsum(b * ((x[k] - m) / s) for k, m, s, b in terms)
        if not math.isfinite(z):
            raise ValueError("Nonfinite review score")
        q = math.exp(-abs(z))
        result[key] = 1.0 / (1.0 + q) if z >= 0 else q / (1.0 + q)
    return result
