"""Prediction-only evidence for all 7.9 repeats and spacers in one library."""

from collections import Counter, defaultdict
from statistics import median
import math
from context82 import canon, rc, normalize
from bridge import near, check
from evidence80 import family_data, complexity
from rank84 import vectors
from alternative86 import alternatives
from structure86 import structure

VERSION = "zuck-council-1"
TARGETS = ("repeat", "spacer")
TIERS = ("preserve", "balanced", "precision")


def composition(s):
    f = Counter(s)
    n = len(s)
    return dict(
        gc=(f["G"] + f["C"]) / n,
        major_base=max(f.values()) / n,
        mono_entropy=-math.fsum((v / n) * math.log2(v / n) for v in f.values()),
        terminal_at=max(sum(c in "AT" for c in end) for end in (s[:5], s[-5:])),
        run3=int(any(x * 3 in s for x in "ACGT")),
        self_identity=sum(a == b for a, b in zip(s, rc(s))) / n,
    )


def number(z, k, default=-1):
    if z.get(k) in ("", None):
        return default
    value = float(z[k])
    check(math.isfinite(value), "Nonfinite field " + k)
    return value


def summarize(rows, field):
    v = [number(z, field) for z in rows]
    valid = [p for p in v if p >= 0]
    return (min(valid), median(valid)) if valid else (-1, -1)


def family_features(raw, members, scores, linked, pred, groups):
    """Treat preliminary and surviving spacer sets separately, keeping all owners."""
    repeats = set(linked["repeat"])
    chosen = set(pred["chosen"])
    check(len(repeats) <= 512 and len(chosen) <= 100000, "Inventory limit")
    check(all(canon(s) == s for s in repeats | chosen), "Noncanonical inventory")
    details, owners = family_data(raw, linked, scores, members, pred)
    links = sorted((r, s, r) for s, rs in owners.items() for r in rs)
    check(all(v for v in owners.values()), "Spacer lacks an original owner")
    check({s for r, s, p in links} == chosen, "Incomplete ownership table")
    features = dict(
        vectors(repeats, links, list(details.values()), pred["cuts"], groups)
    )
    ss = {z["sequence"]: z for z in scores["spacer"]}
    check(len(scores["spacer"]) == len(ss), "Duplicate spacer scores")
    index = defaultdict(set)
    preliminary = defaultdict(set)
    high = defaultdict(set)
    rawby = defaultdict(list)
    for z in raw:
        r, s = canon(z["family_repeat"]), canon(z["spacer"])
        preliminary[r].add(s)
        rawby[s].append(z)
    for z in members:
        r, s = canon(z["family_repeat"]), canon(z["canonical_spacer"])
        preliminary[r].add(s)
        if z["spacer_confidence"] == "high":
            high[r].add(s)
    for r, s, p in links:
        index[r].add(s)
    others = defaultdict(set)
    cr = defaultdict(set)
    for r, words in normalize(groups):
        cr[r].update(words)
        for s in words:
            others[s].add(r)
    cuts = {z["repeat"]: z for z in pred["cuts"]}
    check(len(pred["cuts"]) == len(cuts), "Duplicate boundary")
    for r, x in features.items():
        w = preliminary[r]
        n = max(1, len(w))
        check(n <= 10000, "Family too large")
        st = structure(r, w)
        rows = [ss.get(s, {}) for s in sorted(w)]
        prior_low, prior_med = summarize(rows, "disagreement_risk")
        err_low, err_med = summarize(rows, "error_risk")
        left = number(cuts.get(r, {}), "left_contexts", 0)
        right = number(cuts.get(r, {}), "right_contexts", 0)
        aligned = number(cuts.get(r, {}), "aligned", 0)
        compatible = [q for q in cr if near(r, q)]
        shared = max((len(w & cr[q]) for q in compatible), default=0)
        x.update(
            **st,
            **composition(r),
            pre_min_risk=prior_low,
            pre_median_risk=prior_med,
            pre_min_error=err_low,
            pre_median_error=err_med,
            pre_low_risk=sum(0 <= number(z, "disagreement_risk") < 0.5 for z in rows)
            / n,
            pre_strong=len(high[r]) / n,
            survival=len(w & chosen) / n,
            pre_with_peer=sum(bool(others[s]) for s in w) / n,
            pre_peer_fraction=shared / n,
            pre_peer_count=shared,
            nearby_groups=len(compatible),
            peer_only=len(cr.get(r, set()) - w),
            context_balance=min(left, right) / max(1, left, right),
            aligned_per_type=aligned / n,
            depth_proxy=aligned / (n * len(r)),
            size_ratio=st["st_length_center"] / len(r),
        )
    alt = alternatives(chosen, links, pred["rows"], scores["spacer"])
    alt_by = defaultdict(list)
    for z in alt:
        alt_by[z["sequence"]].append(z)
    spacer = {}
    for s in sorted(chosen):
        score = ss.get(s, {})
        rs = owners[s]
        best = min(rs, key=lambda r: (features[r]["risk"], -len(index[r]), r))
        # Owner context is measured upstream. No trained council score is recycled.
        parent = features[best]
        tx = rawby[s]
        matches = others[s]
        aligned = any(near(r, q) for r in rs for q in matches)
        x = dict(
            length=len(s),
            triplets=complexity(s),
            **composition(s),
            owners=len(rs),
            high_spacer=int(any(s in high[r] for r in rs)),
            added=int(s not in linked["spacer"]),
            risk=number(score, "disagreement_risk"),
            error_risk=number(score, "error_risk"),
            in_crass=int(bool(matches)),
            joint=int(bool(rs & matches)),
            nearby=int(aligned),
            raw_rows=len(tx),
            graph=int(any(z.get("origin") == "graph" for z in tx)),
            max_templates=max((number(z, "templates", 0) for z in tx), default=0),
            full_pairs=max((number(z, "full_pairs", 0) for z in tx), default=0),
            alternatives=len(alt_by[s]),
            alternative_fragments=max((z["fragments"] for z in alt_by[s]), default=0),
            delta=abs(len(s) - parent["st_length_center"]),
            same_size=sum(len(t) == len(s) for t in index[best]) / len(index[best]),
        )
        x.update(
            {
                "owner_" + k: parent[k]
                for k in (
                    "risk high length st_types st_components st_length_coherence st_length_cv st_unit_excess "
                    "st_shared_interior7 st_repeat_overlap5 st_stem st_spacer_triplets st_frame_fraction "
                    "survival pre_low_risk pre_median_risk pre_median_error pre_peer_fraction "
                    "stable contexts divergence depth_proxy spacers strong crass agreement stronger"
                ).split()
            }
        )
        spacer[s] = x
    return dict(repeat=features, spacer=spacer), links, alt


def features(x, members, pred, groups):
    check(not x["limited"], "Upstream limit reached")
    return family_features(x["raw"], members, x["scores"], x["linked"], pred, groups)


def tiers(scores, thresholds):
    strict, broad = scores
    check(
        all(math.isfinite(v) and 0 <= v <= 1 for v in [*scores, *thresholds.values()])
        and set(thresholds) == set(TIERS)
        and thresholds["balanced"] <= thresholds["precision"],
        "Invalid scores",
    )
    return {
        k: int((max(strict, broad) if k == "preserve" else strict) >= thresholds[k])
        for k in TIERS
    }


def predict(forest, model, matrices):
    check(model["version"] == VERSION, "Model version")
    records = []
    for target in TARGETS:
        bind = model["models"][target]
        for s, x in sorted(matrices[target].items()):
            a, b = (forest.predict(bind[k], x) for k in ("strict", "broad"))
            records.append(
                dict(
                    target=target,
                    sequence=s,
                    strict=a,
                    broad=b,
                    **tiers((a, b), bind["thresholds"]),
                )
            )
    return records


def partition(rows, tier, target):
    return {r["sequence"] for r in rows if r["target"] == target and r[tier]}
