"""Direct competition between equal-length variants of the same repeat family."""

from collections import defaultdict
import csv
from pathlib import Path
import witness76 as witness

RC = str.maketrans("ACGTN", "TGCAN")
MAX_BASES = 4_000_000
MAX_PAIRS = 2_000_000
MAX_EDGES = 30_000
MAX_WORDS = 20_000
RAW = "v74/v73/v72/v71/native70/read_first_entries.tsv"
FIELDS = (
    "canonical_spacer",
    "decision",
    "reason",
    "family_size",
    "templates",
    "individual",
    "neighbors",
    "parent",
    "distance",
    "hits",
    "fragments",
    "child_site_max",
    "parent_fragments",
    "parent_offsets",
    "parent_site_min",
    "parent_site_offsets",
    "other_centers",
)


def rev(s):
    return s.translate(RC)[::-1]


def canon(s):
    return min(s, rev(s))


def tab(p):
    with p.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load(base):
    base = Path(base)
    rows = tab(base / "spacers.tsv")
    scores = {r["canonical_spacer"]: r for r in rows}
    strict = {s for s, r in scores.items() if int(r["strict"])}
    if len(scores) != len(rows) or any(r["strict"] not in ("0", "1") for r in rows):
        raise ValueError("Invalid 7.5 evidence")
    context = defaultdict(set)
    templates = defaultdict(list)
    for r in tab(base / RAW):
        s = r["canonical_spacer"]
        if s not in strict:
            continue
        rep, t = r["family_repeat"], r["spacer"]
        if canon(t) != s:
            raise ValueError("Incorrect canonical member")
        family = canon(rep)
        context[s].add((family, t if family == rep else rev(t)))
        templates[s].append(int(r["templates"]) if r["templates"] else None)
    if set(context) != strict:
        raise ValueError("Missing discovery entries")
    return strict, context, templates, scores


def probe(t, i):
    a = min(len(t) - 17, max(0, i - 8))
    return canon(t[a : a + 17])


def graph(strict, context, rows):
    """Four disjoint seeds cover up to three substitutions. No shifted alignments."""
    if (
        sum(len(s) for s in strict) > MAX_BASES
        or sum(map(len, context.values())) > 100_000
    ):
        raise witness.Limit("catalog_limit")
    groups = defaultdict(dict)
    for s in sorted(strict):
        ctx = context[s]
        if len(ctx) != 1:
            continue
        rep, t = next(iter(ctx))
        if (
            not (19 <= len(t) <= 128 and 8 <= len(rep) <= 128)
            or set(t + rep) - set("ACGT")
            or t == rev(t)
            or rep == rev(rep)
        ):
            continue
        groups[rep][s] = t
    edges = defaultdict(dict)
    owners = {}
    work = count = 0
    words = set()
    for family, units in groups.items():
        buckets = defaultdict(list)
        for s, t in units.items():
            rows[s].update(
                family_size=len(units),
                reason="small_family" if len(units) < 4 else "isolated",
            )
            if len(units) < 4:
                continue
            owners[s] = family
            seen = set()
            for i in range(4):
                key = (len(t), i, t[i * len(t) // 4 : (i + 1) * len(t) // 4])
                work += len(buckets[key])
                if work > MAX_PAIRS:
                    raise witness.Limit("pair_limit")
                seen.update(buckets[key])
                buckets[key].append(s)
            for p in sorted(seen):
                peer = units[p]
                diff = [i for i, (x, y) in enumerate(zip(t, peer)) if x != y]
                if not 1 <= len(diff) <= min(3, len(t) // 10):
                    continue
                a = tuple(probe(t, i) for i in diff)
                b = tuple(probe(peer, i) for i in diff)
                if set(a) & set(b):
                    continue
                edges[s][p] = (a, b)
                edges[p][s] = (b, a)
                words.update((s, p, *a, *b))
                count += 1
                if count > MAX_EDGES or len(words) > MAX_WORDS:
                    raise witness.Limit("word_limit")
    return owners, edges, words


def assess(strict, context, templates, scores, paths, limits=False):
    """A missing measurement is never evidence against a variant."""
    rows = {}
    for s in sorted(strict):
        rows[s] = {k: "" for k in FIELDS}
        rows[s].update(
            canonical_spacer=s,
            decision="retain",
            reason="uncertain_context",
            individual=scores[s]["individual"],
            templates=",".join("?" if v is None else str(v) for v in templates[s]),
        )
    try:
        if limits:
            raise witness.Limit("prior_limit")
        owner, edges, words = graph(strict, context, rows)
        obs = witness.scan(paths, words) if words else {}
    except witness.Limit as e:
        for r in rows.values():
            r["reason"] = str(e)
        return rows, str(e)
    centers = defaultdict(set)
    for s, adj in edges.items():
        r = rows[s]
        r.update(neighbors=len(adj), hits=obs[s]["hits"], fragments=obs[s]["fragments"])
        if templates[s] != [1]:
            r["reason"] = "protected_template"
            continue
        if obs[s]["hits"] != 1:
            r["reason"] = "non_singleton"
            continue
        candidates = []
        for p, (child, parent) in adj.items():
            if obs[p]["fragments"] < 1:
                continue
            n = min(obs[w]["fragments"] for w in parent)
            offsets = min(obs[w]["offsets"] for w in parent)
            if n < 2 or offsets < 2:
                continue
            candidates.append(
                dict(
                    parent=p,
                    distance=len(child),
                    child_site_max=max(obs[w]["fragments"] for w in child),
                    parent_fragments=obs[p]["fragments"],
                    parent_offsets=obs[p]["offsets"],
                    parent_site_min=n,
                    parent_site_offsets=offsets,
                )
            )
        if len(candidates) != 1:
            r["reason"] = "multiple_parents" if candidates else "weak_parent"
            continue
        r.update(candidates[0])
        if r["child_site_max"] != 1:
            r["reason"] = "additional_witness"
            continue
        r["reason"] = "candidate"
        centers[owner[s]].add(r["parent"])
    for s, r in rows.items():
        if r["reason"] == "candidate":
            r["other_centers"] = len(centers[owner[s]] - {r["parent"]})
    return rows, ""


def choose(rows, policy):
    """Fix the parent set before applying any exclusions. Never follow a chain."""
    parents = {r["parent"] for r in rows.values() if r["reason"] == "candidate"}
    out = {}
    for s, original in rows.items():
        r = out[s] = dict(original)
        if r["reason"] != "candidate":
            continue
        if s in parents:
            r["reason"] = "protected_parent"
        elif (
            r["family_size"] < policy["family"] or r["other_centers"] < policy["others"]
        ):
            r["reason"] = "limited_family_evidence"
        elif (
            r["parent_site_min"] < policy["site"]
            or min(r["parent_fragments"], r["parent_offsets"]) < policy["full"]
        ):
            r["reason"] = "limited_parent_evidence"
        elif float(r["individual"]) >= policy["ceiling"]:
            r["reason"] = "protected_score"
        else:
            r.update(decision="withhold", reason="supported_competitor")
    return out


def removed(audit):
    drop = {s for s, r in audit.items() if r["decision"] == "withhold"}
    retained = set(audit) - drop
    if any(audit[s]["parent"] not in retained for s in drop):
        raise ValueError("Missing direct representative")
    return drop
