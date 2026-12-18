"""Audit one-substitution alternatives in 7.9 assembly proposals.

These are suggestions only. Exact read support for an alternative does not
rule out a genuine, less abundant original allele. No output edits are made.
"""

from collections import Counter, defaultdict
import math


_RC = str.maketrans("ACGT", "TGCA")
_COUNTS = "stable changed direct fragments offsets min_depth anchor edits qmin conflicts".split()


def _risk(z, name):
    value = z.get(name)
    if value in ("", None):
        return -1.0
    risk = float(value)
    if not 0 <= risk <= 1:
        raise ValueError(f"Invalid {name}")
    return risk


def _count(z, name):
    value = z.get(name)
    if value in ("", None):
        return -1
    number = float(value)
    if not math.isfinite(number) or not number.is_integer():
        raise ValueError(f"Invalid {name}")
    return int(number)


def _neighbors(word, reported):
    """Generate single edits on either strand. Never treat N as a mismatch."""
    for strand in {word, word.translate(_RC)[::-1]}:
        for i, current in enumerate(strand):
            for base in "ACGT":
                if base != current:
                    query = strand[:i] + base + strand[i + 1 :]
                    if query in reported:
                        yield query


def _evidence(z):
    # near_prior means the existing 7.9 family, length and risk gates passed.
    # Recheck the read evidence below because 7.9 stops at the conflict.
    data = {k: _count(z, k) for k in _COUNTS}
    reason = z.get("reason") or ""
    strong = (
        reason == "near_prior"
        and data["conflicts"] == 1
        and data["stable"] == 2
        and data["changed"] == 0
        and data["direct"] >= 1
        and data["fragments"] >= 2
        and data["offsets"] >= 2
        and data["min_depth"] >= 2
        and data["anchor"] >= 19
        and 0 <= data["edits"] <= 1
        and data["qmin"] >= 25
        and 0.5 <= float(z.get("diversity") or 0) <= 1
    )
    return dict(supported=int(strong), **data, reason=reason)


def alternatives(chosen, links, candidates, scores):
    """One row per reported spacer, nonexported alternative and original owner.

    Expect the release's canonical type inventories and final 7.9 candidate
    ledger. Missing risk scores have value -1 and never trigger a suggestion.
    """
    owners = defaultdict(set)
    reported = defaultdict(set)
    for repeat, s, _ in links:
        if s in chosen:
            owners[s].add(repeat)
            reported[repeat].add(s)

    risks = {}
    for z in scores:
        s = z["sequence"]
        if s in chosen:
            if s in risks:
                raise ValueError("Duplicate 7.8 spacer score")
            risks[s] = (_risk(z, "error_risk"), _risk(z, "disagreement_risk"))

    by_pair = defaultdict(list)
    sources = defaultdict(set)
    for z in candidates:
        q, r = z["sequence"], z["repeat"]
        if q in chosen or not q or q.strip("ACGT"):
            continue
        sources[q].add(r)
        if r in reported:
            by_pair[r, q].append(z)

    matches = {}
    for (r, q), proposals in by_pair.items():
        near = set(_neighbors(q, reported[r]))
        if not near:
            continue
        # A word may be reconstructed on both strands. Require all row-level
        # evidence in one proposal, with deterministic tie breaking.
        best = max(map(_evidence, proposals), key=lambda d: tuple(d.values()))
        for s in near:
            matches[s, q, r] = best

    forward = Counter(s for s, q, r in matches)
    backward = Counter(q for s, q, r in matches)
    output = []
    for s, q, r in sorted(matches):
        evidence = matches[s, q, r]
        error, disagreement = risks.get(s, (-1.0, -1.0))
        unique = len(owners[s]) == len(sources[q]) == forward[s] == backward[q] == 1
        # Protect original calls with low absence risk (7.8 rescue threshold)
        # or low disagreement risk. Scores are used only for prioritization.
        suggest = (
            unique and evidence["supported"] and error >= 0.1 and disagreement >= 0.5
        )
        output.append(
            dict(
                sequence=s,
                proposal=q,
                repeat=r,
                suggest=int(suggest),
                error_risk=error,
                disagreement_risk=disagreement,
                owners=len(owners[s]),
                proposal_owners=len(sources[q]),
                alternatives=forward[s],
                originals=backward[q],
                **evidence,
            )
        )
    return output
