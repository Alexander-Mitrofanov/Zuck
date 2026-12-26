"""Chosen supplemental research policy. Uses the two frozen 7.15 scoring forests."""

from propose16 import propose, finalize


def refine(previous, raw, scores, obs):
    edits = propose(
        previous, raw, scores, obs, threshold=0.20, cut=0.93, gaps="enriched"
    )
    return finalize(previous, edits)
