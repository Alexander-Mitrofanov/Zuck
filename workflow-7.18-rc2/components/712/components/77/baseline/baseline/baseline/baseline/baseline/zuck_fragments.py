"""Conservative, family-local support audit of substitution alternatives.

Measure all read evidence without using simulated labels, nominal coverage,
accessions or inferred depth. A single observed fragment can be a rare allele.
All suggested exclusions remain in the inclusive FASTA.
"""

from collections import defaultdict
from dataclasses import dataclass, field
import hashlib

from baseline.zuck_quality import _reads, _BudgetExceeded

FIELDS = (
    "error_flag",
    "error_reason",
    "parent_spacer",
    "edit_sites",
    "intact_hits",
    "junction_fragments",
    "parent_fragments",
    "parent_offsets",
    "allele_hits",
    "other_parents",
)
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_SIGNATURE = 19
_HOOK = 8
_MAX_BASES = 4_000_000_000
_MAX_WORK = 2_000_000


def rc(s):
    return s.translate(_COMPLEMENT)[::-1]


def canonical(s):
    return min(s, rc(s))


def _empty(reason):
    row = dict.fromkeys(FIELDS, "")
    row.update(error_flag=0, error_reason=reason)
    return row


def _neighbors(entries, native, result):
    """Match in repeat orientation. A three-part seed covers up to two substitutions."""
    contexts = defaultdict(set)
    protected = set()
    for r in entries:
        s = r["canonical_spacer"]
        if s not in native:
            continue
        rep, sp = r["family_repeat"], r["spacer"]
        if canonical(sp) != s:
            raise ValueError("Noncanonical entry")
        family = canonical(rep)
        contexts[s].add((family, sp if rep == family else rc(sp)))
        if int(r["templates"] or 0) > 1:
            protected.add(s)
    if set(contexts) != native:
        raise ValueError("Missing discovery entries")
    if sum(map(len, contexts.values())) > 100_000:
        raise _BudgetExceeded("entry_limit")
    units = {}
    ambiguous = set()
    for s, variants in sorted(contexts.items()):
        r, t = next(iter(variants))
        if (
            len(variants) != 1
            or not 19 <= len(t) <= 128
            or not 8 <= len(r) <= 128
            or set(r + t) - set("ACGT")
            or t == rc(t)
            or r == rc(r)
        ):
            result[s]["error_reason"] = "uncertain_context"
            ambiguous.update(x for x, _ in variants)
        else:
            units[s] = (r, t)
    buckets = defaultdict(list)
    edges = defaultdict(dict)
    work = 0
    for s, (r, t) in units.items():
        if r in ambiguous:
            result[s]["error_reason"] = "ambiguous_family"
            continue
        peers = set()
        for i in range(3):
            key = (r, len(t), i, t[i * len(t) // 3 : (i + 1) * len(t) // 3])
            work += len(buckets[key])
            if work > _MAX_WORK:
                raise _BudgetExceeded("neighbor_limit")
            peers.update(buckets[key])
            buckets[key].append(s)
        for p in sorted(peers):
            positions = tuple(
                i for i, (a, b) in enumerate(zip(t, units[p][1])) if a != b
            )
            if 1 <= len(positions) <= 2:
                edges[s][p] = edges[p][s] = positions
    return units, edges, protected


def _word(t, i):
    start = min(len(t) - _SIGNATURE, max(0, i - _SIGNATURE // 2))
    return t[start : start + _SIGNATURE]


@dataclass
class Support:
    hits: int = 0
    complete: bool = False
    fragments: dict = field(default_factory=dict)

    @property
    def offsets(self):
        return set(self.fragments.values())

    def strong(self):
        return len(self.fragments) >= 4 and len(self.offsets) >= 3


def _fingerprint(pair):
    """Collapse reordered mates and strand aliases, regardless of quality."""
    complement = bytes.maketrans(b"ACGT", b"TGCA")
    words = sorted(min(v, v.translate(complement)[::-1]) for v, _ in pair)
    return hashlib.blake2b(b"\0".join(words), digest_size=16).digest()


def _scan(paths, units, edges):
    """Count intact occurrences and short allele witnesses on both strands.

    A 19-mer or longer target has exactly one of its first eight 12-mer
    seeds on our stride-eight grid. Always verify the full target.
    """
    needed = set()
    full = defaultdict(list)
    support = {s: Support() for s in edges}
    for s, peers in edges.items():
        r, t = units[s]
        needed.add(canonical(t))
        for positions in peers.values():
            needed.update(canonical(_word(t, i)) for i in positions)
        for reverse in (False, True):
            rep = rc(r) if reverse else r
            w = rc(t) if reverse else t
            full[w.encode()].append((s, rep.encode(), reverse))
        if len(needed) > 20_000:
            raise _BudgetExceeded("target_limit")
    counts = dict.fromkeys(needed, 0)
    index = defaultdict(list)
    for code in sorted(needed):
        for strand in sorted({code, rc(code)}):
            w = strand.encode()
            for offset in range(8):
                index[w[offset : offset + 12]].append((w, offset, code))
    bases = checks = 0
    for pair in zip(*(_reads(path) for path in paths), strict=True):
        fingerprint = None
        for seq, _ in pair:
            bases += len(seq)
            if bases > _MAX_BASES:
                raise _BudgetExceeded("read_limit")
            for pos in range(7, len(seq) - 11, 8):
                hits = index.get(seq[pos : pos + 12])
                if not hits:
                    continue
                checks += len(hits)
                if checks > 8 * _MAX_WORK:
                    raise _BudgetExceeded("verification_limit")
                for word, offset, code in hits:
                    start = pos - offset
                    if not seq.startswith(word, start):
                        continue
                    counts[code] += 1
                    end = start + len(word)
                    for s, repeat, rev in full.get(word, ()):
                        hit = support[s]
                        hit.hits += 1
                        if (
                            start >= len(repeat)
                            and seq.startswith(repeat, start - len(repeat))
                            and seq.startswith(repeat, end)
                        ):
                            hit.complete = True
                        if (
                            start >= _HOOK
                            and seq.startswith(repeat[-_HOOK:], start - _HOOK)
                        ) or seq.startswith(repeat[:_HOOK], end):
                            if fingerprint is None:
                                fingerprint = _fingerprint(pair)
                            # Count only one representative offset per distinct fragment.
                            if len(hit.fragments) < 64 or fingerprint in hit.fragments:
                                position = len(seq) - end if rev else start
                                hit.fragments[fingerprint] = min(
                                    position, hit.fragments.get(fingerprint, position)
                                )
    return support, counts


def evaluate(entries, native, paths):
    """Propose exclusions only with independent evidence from other family members."""
    if len(paths) not in (1, 2):
        raise ValueError("Expected one FASTQ or a mate pair")
    result = {s: _empty("no_nearby_type") for s in sorted(native)}
    try:
        units, edges, protected = _neighbors(entries, native, result)
        if not edges:
            return result
        observed, words = _scan(paths, units, edges)
    except _BudgetExceeded as exc:
        return {s: _empty(str(exc)) for s in sorted(native)}
    candidates = {}
    parents = defaultdict(set)
    for s, peers in edges.items():
        row = result[s]
        hit = observed[s]
        row.update(intact_hits=hit.hits, junction_fragments=len(hit.fragments))
        if s in protected or hit.hits > 1:
            row["error_reason"] = "replicated"
            continue
        if hit.complete:
            row["error_reason"] = "intact_unit"
            continue
        if hit.hits != 1 or not hit.fragments:
            row["error_reason"] = "missing_junction"
            continue
        strong = [p for p in peers if observed[p].strong()]
        if len(strong) != 1:
            row["error_reason"] = "conflicting_parents" if strong else "weak_parent"
            continue
        p = strong[0]
        rep, t = units[s]
        positions = peers[p]
        witness = max(words[canonical(_word(t, i))] for i in positions)
        row.update(
            parent_spacer=p,
            edit_sites=",".join(str(i + 1) for i in positions),
            parent_fragments=len(observed[p].fragments),
            parent_offsets=len(observed[p].offsets),
            allele_hits=witness,
        )
        if witness != 1:
            row["error_reason"] = "additional_allele_witness"
            continue
        candidates[s] = (rep, p)
        parents[rep].add(p)
    for s, (rep, p) in candidates.items():
        other = len(parents[rep]) - 1
        flag = int(other >= 2)
        result[s].update(
            error_flag=flag,
            other_parents=other,
            error_reason="isolated_substitution_in_noisy_family"
            if flag
            else "insufficient_family_evidence",
        )
    return result
