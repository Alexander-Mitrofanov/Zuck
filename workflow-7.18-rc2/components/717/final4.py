"""Frozen R4 rule from the R3 development audit."""

from policy4 import prepare, decide
from rules12 import apply


def finish(base, joint, evidence, retained):
    result = decide(base, joint, evidence, retained, "original", "guard")
    moves = dict(result["chosen"]["spacer_map"])
    for s, row in result["decisions"].items():
        if not row["accepted"]:
            continue
        v = evidence[s]
        # An intact competing word supported by only two fingerprints is
        # particularly dangerous in a mixed family, even at low depth.
        if v["full"] and v["spanning"] == 2 and (v["mixed"] or v["mixture_count"] >= 3):
            row.update(accepted=0, reason="rival")
            del moves[s]
        elif v["duplex"]:
            row.update(reason="overlap")
    result.update(
        policy="overlap-r4", chosen=apply(base, moves), restoration_review=retained
    )
    return result


def correct(base, reads):
    return finish(base, *prepare(base, reads))
