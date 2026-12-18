# Zuck 7.7 research edition

Use the extracted Linux x86-64 distribution and Python 3.11 or later. Run from the directory containing `SHA256SUMS`. No model fitting is required.

```bash
sha256sum -c SHA256SUMS
python3 -B zuck77.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result
```

Provide one Phred+33 FASTQ or a synchronized pair in mate order. Plain and gzip files are supported. Choose a new or empty output directory. Require a successful exit and a complete `zuck77.json`.

## Choosing an output

* `spacers.fasta` preserves the full primary inventory. Use it when investigating rare variants.
* `linked.fasta` contains a subset of `v76/competition.fasta`. Each withheld type points directly to a retained alternative. Sequences, headers and order are preserved. Consult the release verdict before selecting this view.
* `v76/` contains the complete 7.6 output, including `competition.tsv`, the earlier strict view at `v76/v75/strict.fasta` and the original arrays.
* `zuck77.json` records input, code and output hashes, the frozen policy and counts before and after the screen. A nonempty `limit` means the screen withheld nothing. For `prior_limit`, inspect `v76/zuck76.json` and its `limits` field.

## Reading the evidence

`linkage.tsv` has one row per 7.6 competition type. Start with `decision`, `reason` and `parent`. The `protected` flag identifies representatives used in 7.6. A type needed as a representative in either version remains in the output. Blank fields denote measurements or assignments that were unnecessary or unavailable.

Only direct, equal-length neighbors in unambiguously oriented repeat families with at least four eligible members are considered. For a linked vote, one read must cover all differing positions, match the entire disputed pattern and align over at least 17 spacer bases. One substitution elsewhere in the overlap is allowed. Separate partial observations from two mates cannot form a vote.

The `child` and `parent_votes` columns count distinct fragment sequences supporting each pattern. `parent_offsets` counts distinct normalized start positions. The two peak fields show the maximum fragment support for an exact 17-base window at a disputed site on each side. `score_gap` is the alternative's earlier individual model score minus the candidate's score. See `policy.json` for the active thresholds and permitted support categories. A blank parent on a retained row means no exclusion was applied.

Distinct sequences and offsets are proxies for independent molecular observations. A genuine rare type may resemble a sequencing error. Evaluation on simulated mixtures against computational annotations cannot establish recall in another sample. The embedded 7.6 distribution, its instructions and applicable software terms remain under `baseline/`.
