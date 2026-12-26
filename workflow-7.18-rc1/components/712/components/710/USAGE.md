# Running the Zuck 7.10 research candidate

This is a postprocessor of the frozen Zuck 7.9 standalone ML workflow for paired short reads. It takes the original paired FASTQs in the same order, a completed 7.9 result, the standalone review directory and the original `recruit79` executable. It requires Python 3.11 or later with the standard library. The underlying binary is from the Linux x86-64 research package. No reference genome or CRASS result is used by this command.

## Inputs and invocation

1. Produce the 7.9 and standalone result directories as in the [previous command guide](../zuck_council_20261216/USAGE.md). Use the standalone option and retain both outputs. A limited upstream run cannot be refined.
2. Keep `zuck710.py`, `reconstruct91.py`, `polish91.py` and `stream91.py` in the same directory. Check the package with `sha256sum -c SHA256SUMS` from its extracted directory.
3. Run this command in the private research environment. The example uses shell variables for the existing result directories, the directory containing the released 7.9 programs and the paired reads. Supply a fresh path for `OUT710`.

```bash
python3 -B zuck710.py \
  --result79 "$RESULT79" \
  --standalone "$STANDALONE" \
  --input-files "$R1" "$R2" \
  --recruit79 "$PACKAGE79/recruit79" \
  --output "$OUT710"
```

The program checks the earlier caller version, classifier code and model digests, standalone thresholds, manifest links, original FASTQ digests and order, selected sequences, original 7.9 boundaries, and the recruitment binary. Four-line FASTQ is required. Gzip input is expanded temporarily. Allow temporary storage for both files when using compression. Keep unmodified source results and reads for provenance.

## What changes

The repeat rule uses the per-family cuts from 7.9. It starts with the primary standalone calls. A one-base extension can be folded into an existing shorter primary repeat if both families have stable ends, the shorter cut stays fixed, and the shorter family has enough independent spacer types. A weak one-substitution variant can also be grouped if a dominant family covers all its surviving spacers. The program keeps original labels in the decision record. When only a repeat changes, its original spacers remain available.

For a proposed shortening, the spacer rule tests both orientations against actual read junctions before reassigning the base. The alternate spacer must have a unique encoding. Separately, the [single-substitution module](polish91.py) checks whole-spacer and local site support, repeat junctions, pair fingerprints, offsets and competing observations. It corrects a singleton with at least two independently positioned full alternatives. Merging with an existing same-owner call requires at least three. A disputed site with evidence for the original on multiple fragments is protected. Corrections are applied simultaneously. If an extension and substitution target the same spacer, both are deferred.

Only the original library contributes read evidence. The 13-base seed recruitment step and finite coverage can miss a genuine competing allele. Pair fingerprints are proxies for distinct fragments. A biological minor variant can resemble an error. Retain the previous inventory when reviewing such cases.

## Files

| File | Meaning |
| --- | --- |
| `repeats.fasta`, `spacers.fasta` | Primary strand-canonical sequence types used in scoring |
| `review_repeats.fasta`, `review_spacers.fasta` | Original types changed by the candidate, including the source of a merge |
| `links.tsv` | Final owner links for primary spacers. A zero repeat flag marks a review-only owner |
| `decisions.json` | Changes, alternatives and supporting counts, including rejected proposals |
| `zuck710.json` | Previous receipt, input digests, module hashes and output digests |

Scores use unique sequence types once per library. Links do not imply an ordered genomic array. Output FASTA headers are regenerated. The maps in the decision record refer to the sequence strings. The upstream review files still contain the original ML exclusions.

For the module regression suite in the private research workspace, run `python3 -B -m unittest test_polish91 test_reconstruct91`. The study verification also runs tests of paired statistics.
