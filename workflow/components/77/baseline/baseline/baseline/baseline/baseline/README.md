# Zuck 7.2 research edition

The verified Linux x86-64 ZIP contains a standalone Python 3.11+ launcher, both evidence modules and the complete unmodified 7.1 research distribution in `baseline/`. The source checkout omits packaged binaries and the trained 7.1 models. From the extracted directory run

```bash
sha256sum -c SHA256SUMS
python3 -B zuck72.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result
```

Supply one or two ordered Phred+33 FASTQs, plain or gzip, and an empty or new folder. The launcher accepts no labels, organism names, depth settings or error-mode flags. The two new screens operate on the primary 7.1 spacer inventory. The original ML scores remain available as advisory evidence in `v71/review.tsv`. No retraining or CRASS dependency is involved.

## Which output to use

* `spacers.fasta` is the primary 7.2 research inventory. `inclusive.fasta` recovers the full primary 7.1 inventory. Use the latter to retain **every 7.1 call** for sensitive or rare-allele work. No sequence-only screen can guarantee that a one-read difference is erroneous.
* `period_only.fasta` and `error_only.fasta` apply the two rules separately. `decisions.tsv` contains one row per 7.1 spacer with retention, reasons, distinguishing positions and support. Empty fields denote unmeasured evidence. A reported best shift can fail the test. Use the flags for the actual decisions.
* `v71/` preserves 7.1 including native discovery files and the independent reviewer. Native graphs and arrays continue to describe the original discovery. The new decisions affect the distinct spacer FASTAs only.
* `zuck72.json` marks success and records input, code and output digests, routing and inventory sizes. Reject incomplete runs.

## Evidence and limits

**Small repeat families.** Canonicalize a repeat and its spacer together. Only families of one or two raw types with all members retained, one unambiguous repeat context per member and consistent orientation qualify. Each member must support the same shorter displacement along the cyclic repeat plus spacer. Test shifts from 3 to half the shortest unit. Require 60% identity for exact divisors of unit length or 70% otherwise, at least 25 percentage points over the composition baseline, at least 50% identity for comparisons starting in each part, and 55% over at least 16 directed cross-boundary comparisons. A half-length shift measures each unordered pair twice. This is evidence for a periodic alternative and cannot establish the biological origin of a sequence.

**Substitution alternatives.** Within an exact repeat family, compare spacers in repeat orientation at one or two substitutions. A candidate must appear intact exactly once on either strand with at least eight matching repeat bases on one side. Preserve a complete repeat–spacer–repeat unit, multiple templates, an additional intact hit or a second exact 19-base witness centered as near as possible to any differing site. Require exactly one nearby parent with at least four distinct fragment sequence fingerprints spanning a junction and three distinct read offsets. Two other distinct parents in this family must also have qualifying isolated alternatives. Counts of supporting fingerprints and offsets saturate at 64. Positions are one-based on the oriented spacer. Overlapping mates count as one supporting fragment, while either mate can provide protective evidence. Ambiguous contexts and scan limits trigger abstention.

Even a credible family-wide error pattern cannot disambiguate a genuine private allele seen in a single clipped fragment. Periodic spacers can also be biological. Inspect the inclusive inventory and supporting reads before using individual decisions. The code targets simulated short-read research. It has no production approval. See `baseline/core/LICENSE.txt` and `baseline/core/UPSTREAM.md` for upstream terms.
