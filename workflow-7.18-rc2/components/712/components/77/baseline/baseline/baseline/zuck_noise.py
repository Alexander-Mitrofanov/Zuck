"""Audit isolated substitution calls with one bounded pass over the reads.

The clip and mate flags are distinct conservative hypotheses. The full flag
is a deliberately aggressive ablation. Never use it to identify known errors.
"""

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "baseline" / "baseline"))
import zuck_fragments as frag  # noqa: E402
from baseline.zuck_quality import _BudgetExceeded  # noqa: E402
from zuck_stream import scan  # noqa: E402


FIELDS = (
    "clip_flag",
    "mate_flag",
    "full_flag",
    "reason",
    "noise_parent",
    "noise_edits",
    "noise_sites",
    "noise_other_parents",
    "noise_parent_junctions",
    "noise_parent_offsets",
    "noise_site_fragments",
    "noise_site_offsets",
    "noise_child_witnesses",
    "noise_overlap",
    "noise_mate_status",
)
_MAX_BASES = 4_000_000_000
_MAX_WORDS = 20_000
_MAX_CATALOG_BASES = 4_000_000
_MAX_CHECKS = 16_000_000
_MAX_EVIDENCE = 500_000
_MAX_OVERLAP_READ = 512
_RC = bytes.maketrans(b"ACGT", b"TGCA")


def _blank(reason):
    return dict.fromkeys(FIELDS, "") | dict(
        clip_flag=0,
        mate_flag=0,
        full_flag=0,
        reason=reason,
    )


@dataclass(frozen=True)
class _Plan:
    parent: str
    edits: tuple
    child_words: frozenset
    partial_words: frozenset
    parent_words: frozenset
    complete: bool
    noisy: bool


def _probe(t, i):
    return frag.canonical(frag._word(t, i))


def _plans(entries, native, previous, rows):
    # Retain the 7.2 candidate graph, including ambiguous family exclusions.
    units, edges, protected = frag._neighbors(entries, set(previous), defaultdict(dict))
    confirmed = defaultdict(set)
    for s, r in previous.items():
        if int(r["error_flag"]) and r["parent_spacer"] in native:
            confirmed[units[s][0]].add(r["parent_spacer"])
    plans = {}
    for s, row in rows.items():
        prior = previous[s]
        reason = prior["error_reason"]
        if (
            s in protected
            or s not in edges
            or reason
            not in (
                "weak_parent",
                "intact_unit",
                "insufficient_family_evidence",
            )
        ):
            continue
        if (
            int(prior["intact_hits"] or 0) != 1
            or int(prior["junction_fragments"] or 0) != 1
        ):
            continue
        peers = [
            p
            for p in edges[s]
            if p in native and int(previous[p]["junction_fragments"] or 0) >= 2
        ]
        if len(peers) != 1:
            row["reason"] = "ambiguous_parent" if peers else "no_supported_parent"
            continue
        p = peers[0]
        rep, child = units[s]
        parent = units[p][1]
        edits = edges[s][p]
        other = len(confirmed[rep] - {p})
        row.update(
            noise_parent=p,
            noise_edits=len(edits),
            noise_sites=",".join(str(i + 1) for i in edits),
            noise_other_parents=other,
        )
        if other < 2 and int(previous[p]["junction_fragments"]) < 4:
            row["reason"] = "insufficient_noise"
            continue
        child_words = {_probe(child, i) for i in edits}
        parent_words = {_probe(parent, i) for i in edits}
        # A clipped read may show only one of two changed bases with the
        # parent's background at the other. Such support also protects.
        partial_words = set()
        for i in edits:
            partial = parent[:i] + child[i] + parent[i + 1 :]
            partial_words.add(_probe(partial, i))
        if (child_words | partial_words) & parent_words or len(parent_words) != len(
            edits
        ):
            row["reason"] = "ambiguous_probe"
            continue
        plans[s] = _Plan(
            p,
            edits,
            frozenset(child_words),
            frozenset(partial_words - child_words),
            frozenset(parent_words),
            reason == "intact_unit",
            other >= 2,
        )

    # A partial parent witness must discriminate the position in this catalog.
    if not plans:
        return units, plans
    wanted = {w for plan in plans.values() for w in plan.parent_words}
    if len(wanted) > _MAX_WORDS or sum(map(len, native)) > _MAX_CATALOG_BASES:
        raise _BudgetExceeded("catalog_limit")
    placements = defaultdict(int)
    for s in native:
        for i in range(len(s) - 18):
            probe = frag.canonical(s[i : i + 19])
            if probe in wanted:
                placements[probe] += 1
    for s, plan in list(plans.items()):
        if any(placements[w] != 1 for w in plan.parent_words):
            rows[s]["reason"] = "ambiguous_probe"
            del plans[s]
    return units, plans


def _mate(pair, index, start, reverse, plan, parent):
    """A unique suffix-prefix overlap must contradict all child substitutions."""
    if len(pair) != 2:
        return "", "single_end"
    seq, qual = pair[index]
    mate, qmate = pair[1 - index]
    if max(len(seq), len(mate)) > _MAX_OVERLAP_READ:
        return "", "long_read"
    mate, qmate = mate.translate(_RC)[::-1], qmate[::-1]
    if reverse:
        sites = {start + len(parent) - 1 - i for i in plan.edits}
        parent = frag.rc(parent)
    else:
        sites = {start + i for i in plan.edits}
    parent = parent.encode()
    choices = []
    for n in range(32, min(len(seq), len(mate)) + 1):
        pos = len(seq) - n
        diffs = set()
        for j in range(n):
            if seq[pos + j] != mate[j]:
                diffs.add(pos + j)
                if len(diffs) > 2:
                    break
        if len(diffs) <= 2:
            choices.append((pos, diffs))
            if len(choices) > 1:
                return "", "ambiguous_overlap"
    if not choices:
        return "", "no_overlap"
    pos, diffs = choices[0]
    n = len(seq) - pos
    if (
        min(sites) - pos < 8
        or max(sites) + 8 >= len(seq)
        or seq[pos:].translate(None, b"ACGT")
        or mate[:n].translate(None, b"ACGT")
    ):
        return n, "uncallable_site"
    if diffs != sites or any(mate[i - pos] != parent[i - start] for i in sites):
        return n, "no_contradiction"
    if any(not (33 <= qual[i] <= 53 and 63 <= qmate[i - pos] <= 126) for i in sites):
        return n, "weak_quality_contrast"
    return n, "parent_confirmed"


def _scan(units, plans):
    probes = {}
    for p in plans.values():
        for i in p.edits:
            word = frag._word(units[p.parent][1], i)
            probes[frag.canonical(word)] = word.encode()
    parents = {p.parent for p in plans.values()}
    needed = (
        set(probes)
        | parents
        | set(plans)
        | {w for p in plans.values() for w in p.child_words | p.partial_words}
    )
    if len(needed) > _MAX_WORDS:
        raise _BudgetExceeded("word_limit")
    # One sampled 12-mer per possible intact occurrence, even at read ends.
    by_seed = defaultdict(list)
    for s in sorted(needed):
        for strand in sorted({s, frag.rc(s)}):
            w = strand.encode()
            for off in range(8):
                by_seed[w[off : off + 12]].append((w, off, s))
    site = defaultdict(dict)
    junction = defaultdict(dict)
    focal = {}
    counts = defaultdict(int)
    bases = checks = evidence = 0
    while (pair := (yield)) is not None:
        fingerprint = None
        for index, (seq, _) in enumerate(pair):
            bases += len(seq)
            if bases > _MAX_BASES:
                raise _BudgetExceeded("read_limit")
            for pos in range(7, len(seq) - 11, 8):
                matches = by_seed.get(seq[pos : pos + 12])
                if not matches:
                    continue
                checks += len(matches)
                if checks > _MAX_CHECKS:
                    raise _BudgetExceeded("verification_limit")
                for word, offset, s in matches:
                    start = pos - offset
                    if not seq.startswith(word, start):
                        continue
                    counts[s] += 1
                    if s not in probes and s not in parents and s not in plans:
                        continue
                    if fingerprint is None:
                        fingerprint = frag._fingerprint(pair)
                    end = start + len(word)
                    if s in probes:
                        offset_in_read = len(seq) - end if word != probes[s] else start
                        rec = site[s]
                        evidence += fingerprint not in rec
                        rec[fingerprint] = min(
                            rec.get(fingerprint, offset_in_read), offset_in_read
                        )
                    if s in parents or s in plans:
                        repeat, spacer = units[s]
                        opposite = word != spacer.encode()
                        repeat = (frag.rc(repeat) if opposite else repeat).encode()
                        anchored = (
                            start >= 8 and seq.startswith(repeat[-8:], start - 8)
                        ) or seq.startswith(repeat[:8], end)
                        if anchored and s in parents:
                            offset_in_read = len(seq) - end if opposite else start
                            rec = junction[s]
                            evidence += fingerprint not in rec
                            rec[fingerprint] = min(
                                rec.get(fingerprint, offset_in_read), offset_in_read
                            )
                        if anchored and s in plans and counts[s] == 1:
                            plan = plans[s]
                            n, status = _mate(
                                pair,
                                index,
                                start,
                                opposite,
                                plan,
                                units[plan.parent][1],
                            )
                            focal[s] = (fingerprint, n, status)
                    if evidence > _MAX_EVIDENCE:
                        raise _BudgetExceeded("evidence_limit")
    return counts, focal, junction, site


def _independent(records, fingerprint):
    offsets = [value for key, value in records.items() if key != fingerprint]
    return len(offsets), len(set(offsets))


def _classify(row, plan, s, counts, focal, junction, site):
    if counts[s] != 1 or s not in focal:
        return "inconsistent_observation"
    fingerprint, n, status = focal[s]
    row.update(noise_overlap=n, noise_mate_status=status)
    witnesses = max(counts[w] for w in plan.child_words)
    if plan.partial_words:
        # A partial background is absent from the known intact child.
        witnesses = max(witnesses, 1 + max(counts[w] for w in plan.partial_words))
    row["noise_child_witnesses"] = witnesses
    if witnesses != 1:
        return "additional_child_witness"
    support = [_independent(site[w], fingerprint) for w in plan.parent_words]
    nf = min(a for a, _ in support)
    no = min(b for _, b in support)
    junctions, starts = _independent(junction[plan.parent], fingerprint)
    row.update(
        noise_parent_junctions=junctions,
        noise_parent_offsets=starts,
        noise_site_fragments=nf,
        noise_site_offsets=no,
    )
    if junctions < 2 or starts < 2 or nf < 4 or no < 3:
        return "weak_independent_parent"
    strong = junctions >= 4 and starts >= 3
    if status == "parent_confirmed" and strong:
        row["mate_flag"] = 1
    if plan.noisy:
        if not plan.complete:
            row["clip_flag"] = 1
        elif strong:
            row["full_flag"] = 1
    if row["mate_flag"]:
        return "contradicted_by_mate"
    if row["clip_flag"]:
        return "partial_parent_evidence"
    if row["full_flag"]:
        return "full_ablation_only"
    return "protected_complete" if plan.complete else "insufficient_noise"


def consumer(entries, native, paths, previous):
    """Return one decision per 7.2 primary spacer. All screens are reversible.

    A parent needs at least four distinct fragment fingerprints at three
    offsets at every edited site, excluding the child's read pair. The two
    noise screens require 7.2 exclusions at two other distinct parents.
    Site positions are one-based in canonical repeat orientation.
    """
    if len(paths) not in (1, 2):
        raise ValueError("Expected one FASTQ or a mate pair")
    native = set(native)
    if {s for s, r in previous.items() if int(r["retained"])} != native:
        raise ValueError("7.2 inventory and decisions disagree")
    rows = {s: _blank("ineligible") for s in sorted(native)}
    try:
        units, plans = _plans(entries, native, previous, rows)
        if plans:
            signals = yield from _scan(units, plans)
            # Bound repeated work when many children share a high-depth parent.
            _, _, junction, site = signals
            work = sum(
                len(junction[p.parent]) + sum(len(site[w]) for w in p.parent_words)
                for p in plans.values()
            )
            if work > _MAX_CHECKS:
                raise _BudgetExceeded("support_limit")
            for s, plan in plans.items():
                rows[s]["reason"] = _classify(rows[s], plan, s, *signals)
    except _BudgetExceeded as exc:
        return {s: _blank(str(exc)) for s in sorted(native)}
    return rows


def evaluate(entries, native, paths, previous):
    return scan(paths, {"noise": consumer(entries, native, paths, previous)})["noise"]
