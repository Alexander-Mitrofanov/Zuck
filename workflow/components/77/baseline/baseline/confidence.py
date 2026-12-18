"""Two levels of confidence from the observations of one library only."""

import csv
from collections import Counter, defaultdict
import math
from pathlib import Path
import array_features

_RC = str.maketrans("ACGTN", "TGCAN")


def canonical(sequence):
    return min(sequence, sequence.translate(_RC)[::-1])


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def keyed(path):
    result = {}
    for row in rows(path):
        s = row["canonical_spacer"]
        if s in result:
            raise ValueError(f"Duplicate observation in {path}")
        result[s] = row
    return result


def groups(entries, native):
    out = defaultdict(set)
    for row in entries:
        s = row["canonical_spacer"]
        if s in native:
            out[canonical(row["family_repeat"])].add(s)
    if {s for members in out.values() for s in members} != set(native):
        raise ValueError("Incomplete repeat evidence")
    return dict(sorted(out.items()))


def number(row, key):
    v = row[key]
    n = float(v) if v != "" else -1.0
    if not math.isfinite(n):
        raise ValueError("Nonfinite evidence " + key)
    return n


def member(q, d, n, a, native):
    measured = q["q30_max"] != "" and q["q30_peer_max"] != ""
    peer = q["q30_neighbor"]
    x = {
        "rank": number(a, "rank"),
        "peer_retained": int(peer in native),
        "agreement": int(peer in native and n["noise_parent"] == peer),
        "qgap": int(q["q30_peer_max"]) - int(q["q30_max"]) if measured else 0,
        "measured": int(measured),
        "balance": (1 + max(0, number(q, "q30_hits")))
        / (1 + max(0, number(q, "q30_peer_hits"))),
    }
    for row, fields in (
        (
            q,
            "off_panel_score absent_score shared15 family15 shared_fraction sparse templates full_pairs missing length gc triplet_fraction repeat_length family_size length_deviation weaker_neighbor family_count family_terminal15 family_internal15 q30_hits q30_peer_hits q30_max q30_peer_max",
        ),
        (
            d,
            "intact_hits junction_fragments parent_fragments parent_offsets allele_hits other_parents",
        ),
        (
            n,
            "noise_edits noise_other_parents noise_parent_junctions noise_parent_offsets noise_site_fragments noise_site_offsets noise_child_witnesses",
        ),
    ):
        x.update({k: number(row, k) for k in fields.split()})
    for name in (
        "replicated",
        "weak_parent",
        "insufficient_family_evidence",
        "missing_junction",
        "intact_unit",
        "additional_allele_witness",
        "no_nearby_type",
    ):
        x["is_" + name] = int(d["error_reason"] == name)
    return x


def extract(folder, legacy=False):
    """In 7.3 development candidates the prior evidence lives one level up."""
    folder = Path(folder)
    old = folder if legacy else folder / "v73"
    audit = keyed(old / "audit.tsv")
    previous = keyed(old / "v72/decisions.tsv")
    noise = keyed(folder / "noise.tsv")
    review = keyed(old / "v72/v71/review.tsv")
    entries = rows(old / "v72/v71/native70/read_first_entries.tsv")
    native = set(audit)
    if set(noise) != native or native != {
        s for s, r in previous.items() if int(r["retained"])
    }:
        raise ValueError("Different baseline inventories")
    families = array_features.features(entries, native)
    members = groups(entries, native)
    if families.keys() != members.keys():
        raise ValueError("Inconsistent family map")
    individual = {
        s: member(review[s], previous[s], noise[s], audit[s], native)
        for s in sorted(native)
    }
    # Family context can reveal a pool of competing observations even when
    # the focal type lacks a measured single-edit neighbor.
    for family, seqs in members.items():
        row = families[family]
        seqs = sorted(seqs)
        count = len(seqs)
        for key in (
            "peer_retained",
            "rank",
            "shared15",
            "off_panel_score",
            "is_replicated",
            "agreement",
        ):
            row["group_" + key] = math.fsum(individual[s][key] for s in seqs) / count
        votes = Counter(
            review[s]["q30_neighbor"]
            for s in seqs
            if review[s]["q30_neighbor"] in native
        )
        for s in seqs:
            x = individual[s]
            x["incoming"] = max(x.get("incoming", 0), votes[s])
            x["other_children"] = max(
                x.get("other_children", 0), max(0, votes[review[s]["q30_neighbor"]] - 1)
            )
            x["largest_core"] = max(
                x.get("largest_core", 0), count - sum(votes.values())
            )
    return dict(families=families, members=members, individual=individual)


def predict(model, x):
    if model["fields"] != sorted(x):
        raise ValueError("Model schema mismatch")
    y = model["base"]
    for tree in model["trees"]:
        node = tree
        while isinstance(node, list):
            key, threshold, a, b = node
            node = a if x[key] <= threshold else b
        y += node
    if not math.isfinite(y):
        raise ValueError("Nonfinite score")
    return min(1.0, max(0.0, y))


def score(data, models):
    array = {}
    members = data["members"]
    best = defaultdict(float)
    for r, x in data["families"].items():
        support = predict(models["support"], x)
        purity = predict(models["purity"], x)
        array[r] = dict(support=support, purity=purity)
        for s in members[r]:
            best[s] = max(best[s], purity)
    calls = {}
    for s, x in data["individual"].items():
        own = predict(models["individual"], x)
        peer = best[s]
        calls[s] = dict(
            individual=own,
            purity=peer,
            minimum=min(peer, own),
            geometric=math.sqrt(peer * own),
            blended=own * (0.35 + 0.65 * peer),
            rank=x["rank"],
        )
    return array, calls


def band(value, cut):
    if value >= cut["high"]:
        return "high"
    if value >= cut["possible"]:
        return "possible"
    return "review"


def classify(data, model):
    if model["format"] != "zuck-7.5-hist-v1":
        raise ValueError("Unsupported confidence model")
    family, calls = score(data, model["models"])
    policy = model["policy"]
    for row in family.values():
        row["confidence"] = band(row["support"], policy["array"])
    for row in calls.values():
        row["score"] = row[policy["method"]]
        row["confidence"] = band(row["score"], policy["spacer"])
    return family, calls
