"""Audit surviving 7.6 competitors without replacing a sequence or chaining links."""

import linked_reads
import competition76 as core
import witness76 as witness

FIELDS = (
    "canonical_spacer",
    "decision",
    "reason",
    "previous_reason",
    "protected",
    "neighbors",
    "parent",
    "support",
    "distance",
    "child",
    "parent_votes",
    "parent_offsets",
    "child_peak",
    "parent_peak",
    "score_gap",
    "conflicts",
)


def load(base):
    strict, context, templates, scores = core.load(base / "v75")
    records = core.tab(base / "competition.tsv")
    prior = {r["canonical_spacer"]: r for r in records}
    if set(prior) != strict or len(records) != len(prior):
        raise ValueError("Invalid 7.6 ledger")
    keep = {s for s, r in prior.items() if r["decision"] == "retain"}
    parents = {r["parent"] for r in records if r["decision"] == "withhold"}
    if not parents <= keep:
        raise ValueError("Lost previous representative")
    lines = (base / "competition.fasta").read_text().splitlines()
    if (
        set(lines[1::2]) != keep
        or len(lines) != 2 * len(keep)
        or not all(z.startswith(">") for z in lines[::2])
    ):
        raise ValueError("Invalid 7.6 inventory")
    return keep, context, templates, scores, prior, parents


def links(strict, context, templates, scores, prior, parents, paths, limited=False):
    data = {
        s: dict(
            previous_reason=prior[s]["reason"],
            protected=int(s in parents),
            single=int(templates[s] == [1]),
            links=[],
        )
        for s in sorted(strict)
    }
    try:
        if limited:
            raise witness.Limit("prior_limit")
        # Keep the 7.6 orientation rule. Eligible family size is recomputed on survivors.
        groups, edges, _ = core.graph(strict, context, {s: {} for s in strict})
        pairs = {}
        for s in sorted(edges):
            if s in parents:
                continue
            for p, (a, b) in sorted(edges[s].items()):
                diff = sum(i != j for i, j in zip(s, p))
                alt = sum(i != j for i, j in zip(s, core.rev(p)))
                if min(diff, alt) != len(a) or diff == alt or groups[s] != groups[p]:
                    continue
                pairs[s, p] = (a, b)
        joint = linked_reads.scan(paths, list(pairs)) if pairs else {}
        sites = {x for a, b in pairs.values() for x in (*a, *b)}
        local = witness.scan(paths, sites) if sites else {}
    except witness.Limit as e:
        return data, str(e)
    for (s, p), (a, b) in pairs.items():
        votes = joint[s, p]
        own = [local[x]["fragments"] for x in a]
        peer = [local[x]["fragments"] for x in b]
        offsets = [local[x]["offsets"] for x in b]
        data[s]["links"].append(
            dict(
                parent=p,
                distance=len(a),
                child=votes["child"],
                parent_votes=votes["parent"],
                parent_offsets=votes["parent_offsets"],
                conflicts=votes["conflicts"],
                child_peak=max(own),
                parent_peak=max(peer),
                site_consistent=int(
                    min(peer) >= 1 and max(own) == 1 and max(offsets) >= 2
                ),
                old_parent=int(p in parents),
                score_gap=float(scores[p]["individual"])
                - float(scores[s]["individual"]),
            )
        )
    return data, ""


def evidence(edge, entry, policy):
    if edge["conflicts"]:
        return ""
    a, b = edge["child"], edge["parent_votes"]
    if not a or not b:
        return ""
    if a == 1 and b >= policy["votes"] and edge["parent_offsets"] >= 2:
        if policy["single"] and not entry["single"]:
            return ""
        if policy["sites"] and edge["child_peak"] > 1:
            return ""
        return "linked"
    if (
        a == 2
        and policy["multiple"]
        and b >= 6
        and edge["parent_offsets"] >= 3
        and edge["score_gap"] >= 0
    ):
        return "minority"
    if a == b == 1 and entry["single"] and edge["child_peak"] == 1:
        if (
            policy["ties"] in ("site", "both")
            and edge["site_consistent"]
            and edge["score_gap"] >= 0
        ):
            return "partial"
        if (
            policy["ties"] in ("protected", "both")
            and edge["old_parent"]
            and edge["score_gap"] >= 0.15
        ):
            return "prior_parent"
    return ""


def decide(data, policy, limit=""):
    out = {}
    for s, entry in data.items():
        row = out[s] = dict.fromkeys(FIELDS, "")
        row.update(
            canonical_spacer=s,
            decision="retain",
            previous_reason=entry["previous_reason"],
            protected=entry["protected"],
            neighbors=len(entry["links"]),
        )
        if limit or not policy:
            row["reason"] = limit or "no_eligible_policy"
            continue
        if entry["protected"]:
            row["reason"] = "previous_representative"
            continue
        if not entry["links"]:
            row["reason"] = "no_direct_pair"
            continue
        votes = [(edge, evidence(edge, entry, policy)) for edge in entry["links"]]
        eligible = [(edge, t) for edge, t in votes if t]
        if len(eligible) != 1:
            row["reason"] = (
                "several_alternatives" if eligible else "insufficient_evidence"
            )
            continue
        edge, kind = eligible[0]
        if any(
            e["conflicts"]
            or (
                e["parent_votes"] >= edge["parent_votes"]
                and e["parent"] != edge["parent"]
            )
            for e, _ in votes
        ):
            row["reason"] = "ambiguous_evidence"
            continue
        row.update({k: v for k, v in edge.items() if k in FIELDS})
        row.update(support=kind, reason="linked_alternative", decision="withhold")
    nominated = {r["parent"] for r in out.values() if r["decision"] == "withhold"}
    for p in nominated:
        if out[p]["decision"] == "withhold":
            out[p].update(
                decision="retain", reason="representative", parent="", support=""
            )
    return out


def removed(audit):
    drop = {s for s, r in audit.items() if r["decision"] == "withhold"}
    if any(
        audit[s]["protected"]
        or audit[s]["parent"] not in audit
        or audit[s]["parent"] in drop
        for s in drop
    ):
        raise ValueError("Unprotected representative")
    return drop
