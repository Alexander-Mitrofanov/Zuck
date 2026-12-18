# Running the Zuck 7.12 research module

Use a completed [Zuck 7.11 result](../zuck711_20261217/USAGE.md) and its original mate files. This is a separate Python 3.11+ postprocessor. The underlying 7.9 recruitment executable remains a separate Linux x86-64 dependency. The existing standalone classifier, thresholds and earlier caller versions remain frozen.

## Command

Use the extracted package in the private research environment under its CPU, memory and concurrency limits. Keep the 7.11 results intact. Choose a new empty directory for each run.

```bash
sha256sum -c SHA256SUMS
python3 -B -m unittest test_rules12
python3 -B zuck712.py \
  --result711 "$OUT711" \
  --input-files "$R1" "$R2" \
  --recruit79 "$PACKAGE79/recruit79" \
  --policy joint \
  --output "$OUT712"
```

The program requires the original mate bytes and order. The recruiter accepts four-line FASTQ with plain or gzip input. Compressed inputs require temporary space to expand both mates. The program checks the version, source digests, recruiter hash and the six output files in the prior 7.11 receipt. Keep the receipt and its input files available. Hashes establish consistency with those files and are not digital signatures.

## Four choices from the same evidence

The default is `joint`. All settings preserve the 7.11 repeat inventory. They differ in which spacer corrections they accept.

| Policy | Additional eligible corrections |
| --- | --- |
| `replicated` | Require two full, repeat-anchored replacement observations with distinct paired fingerprints and distinct starts. |
| `phase` | Also allow one full anchored replacement plus an independent anchored observation spanning all changed sites and agreeing everywhere it overlaps. |
| `observed` | Also allow a fully observed replacement when different proposals converge or the destination already exists. Require at least three votes for the winner at every disputed site. |
| `joint` | Allow the convergent rule without a complete replacement observation. Also permit a single unobserved proposal with three votes at disputed sites, two repeat-anchored spanning witnesses at distinct starts and at least two votes for the proposed base at every position. |

For a conservative review, rerun with `--policy replicated` and a separate output directory. With `observed`, every replacement string occurs in a complete read window. This guarantee applies to the changes made by 7.12. An input may already contain reconstructed sequences from 7.11.

All policies use the same underlying competition and collision checks. A reproducible minority base, conflicting votes within a paired fingerprint, conflicting repeat orientations or a tied position blocks the edit. The original spacer must have exactly one full supporting paired fingerprint with a repeat junction. At most two bases may change. The change needs support from multiple fragments spanning all disputed sites at two or more starts. A full fingerprint consists of the two strand-canonical mate sequences in sorted order. It is a proxy for an independent original fragment. Quality values are recorded for analysis and do not break ties.

## Optional exploratory boundary review

Run the following command separately on an existing 7.12 result. To examine the conservative combination, first produce that result with `--policy replicated`. Use a new directory for the review.

```bash
python3 -B review12.py "$OUT712" "$BOUNDARY_REVIEW"
```

This retrospective tool writes `proposals.tsv`, `hypothesis_spacers.fasta`, `links.tsv` and `review.json`. It never rewrites the primary result. Review the proposed owner changes and retained links separately. The boundary algorithm was designed after observing this test panel and needs independent confirmation.

## Results and review

- `spacers.fasta` and `repeats.fasta` contain the primary canonical sequence types.
- `review_spacers.fasta` contains displaced 7.11 calls. `review_repeats.fasta` is empty.
- `links.tsv` connects the primary spacers to repeat families. An owner may be a nonprimary repeat.
- `decisions.json` contains the evidence, decisions and mappings for this step. The `minimum_policy` field, when present, records the least permissive policy that admits the change. A deferred proposal remains outside the accepted map. The original-to-replacement map is in `chosen.spacer_map`.
- `zuck712.json` records the source, previous receipt, mate and output digests, recruiter, paired-read count after recruitment and policy.

Keep all previous outputs to reconstruct earlier decisions and original links. True rare alleles can be misclassified if only one fingerprint supports them. The regression fixtures include such a counterexample. An unobserved consensus can combine evidence across different true templates. Review files are important for low-abundance variants.
