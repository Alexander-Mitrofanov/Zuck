# Zuck 7.5 research edition

In the extracted Linux x86-64 package, use Python 3.11 or later. No additional fitting libraries are needed at inference.

```bash
sha256sum -c SHA256SUMS
python3 -B zuck75.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result
```

Supply one or two synchronized Phred+33 FASTQs, plain or gzip, and an empty or new folder. See the [embedded 7.4 guide](baseline/README.md) for read requirements. Use outputs only after a successful exit and a complete `zuck75.json`. Check the recorded scan limits. An oversized family catalogue or malformed evidence fails the additional scoring step. The previous caller's outputs remain in `v74/`.

## Interpreting a result

* Open `arrays.tsv` for one row per distinct strand-canonical repeat family. Support estimates agreement with an annotated locus. Purity estimates the fraction of this family's spacer types expected to match. A family pools reads and can combine several loci. Its distinct spacer count does not establish copy number or order.
* Open `spacers.tsv` for individual scores sorted from highest to lowest, including the previous reviewer score under `rank`. The two levels can disagree. A strong array can contain an erroneous spacer and a weak family can contain a useful fragment. The prior rank increases with concern. The new scores increase with support. A support count of −1 means unmeasured.
* Join the two via `members.tsv` on family_repeat and canonical_spacer. This preserves shared membership. Use `confidence=high` in the family table for the higher-confidence family view. Use the strict column for its more restrictive subset.
* `high.fasta` prioritizes high-confidence spacers, `supported.fasta` includes possible spacers as well, and `strict.fasta` uses the most selective development cutoff. `spacers.fasta` is the complete, unchanged 7.4 primary inventory and retains review calls. The previous 7.4 precision view is in `v74/precision.fasta`. Subset FASTA identifiers are ranks within the full confidence list. Compare by sequence.
* The three cutoffs are selected separately by target and recorded in `zuck75.json`. A score at a cutoff enters the higher tier. Different tiers can coincide. Review indicates insufficient model support and does not establish that the call is false.

Scores describe agreement with computational annotations in simulated metagenomes. They are not calibrated probabilities of biological truth. Use the full inventory when recall or genuine rare variants matter. Filtering can lose reference matches, particularly in sparse libraries. Neither nominal coverage, reference annotations, CRASS nor a source organism is needed at runtime.

The model is refitted from Zuck evidence using histogram gradient boosting. The original CRISPRidentify classifier was a separate study comparator. No original CRISPRidentify weights or private training records are needed in this distribution. The embedded 7.4 package retains the previous caller and upstream license files.
