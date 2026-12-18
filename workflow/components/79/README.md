# Zuck 7.9 research

Zuck 7.9 searches the original paired reads for additional spacer types associated with families found by Zuck 7.7 and scored by the corrected 7.8 r2 classifier. It preserves every 7.8 default type. The repeat cuts guide discovery. The repeat FASTA retains the 7.8 consensus inventory. The output describes canonical sequence types and cannot establish their physical order, locus or host.

## Run the private Linux package

Use Linux x86-64, Python 3.11 or newer and the complete 7.7 and 7.8 r2 research distributions. The 7.9 ZIP contains the postprocessor, its C++ recruitment binary, the frozen policy and a checksum manifest. It runs offline. Obtain and check the archive digest from the study record before extraction. Start in the extracted 7.9 directory. If you have the original discovery and classification results, skip the first two Python commands. Adjust the two upstream package paths to match the extracted folders.

```bash
sha256sum -c SHA256SUMS
python3 -B ../zuck-7.7-research-linux-x86_64/zuck77.py \
    --input-files R1.fastq.gz R2.fastq.gz --output-folder result77
python3 -B ../zuck-7.8-r2-research-linux-x86_64/classify78.py \
    --zuck-results result77 --input-files R1.fastq.gz R2.fastq.gz \
    --output-folder result78
python3 -B zuck79.py --zuck-results result77 --classified result78 \
    --input-files R1.fastq.gz R2.fastq.gz --output-folder result79
```

Supply the same read files in the original order, byte for byte, including gzip wrappers. Use plain or gzip, four-line LF FASTQ, Phred+33 and synchronized identifiers. The first identifier token is compared after removing optional mate suffixes. Allow temporary space for decompression. Keep the upstream folders intact. Use a new or empty destination. Check for exit status zero and a complete `zuck79.json`. Receipts protect against accidental changes. They require trusted inputs and distributions.

## Choose a file

| Output | Interpretation |
| --- | --- |
| `spacers.fasta` | Default inventory. Includes the selected additions only when `policy.approved` is true in the receipt and there is no upstream limit. |
| `repeats.fasta` | Previous canonical repeat inventory. |
| `research_spacers.fasta` | Baseline plus selected additions, independently of the release decision. |
| `additions.fasta` | Selected types absent from both native discovery and the previous default. |
| `candidates.tsv` | One row per oriented proposal and repeat family with evidence, `decision` and the first applicable `reason`. Several rows can correspond to one exported type. |
| `boundaries.tsv` | Proposed repeat in the orientation of the native repeat. Positive shifts extend that end. Negative shifts trim it. Each end has a stability flag and context count. |
| `zuck79.json` | Source digests, policy, counts, output digests and limits. |

Review rows include weak and competing hypotheses. They are unsuitable for automatic use. A limited upstream search preserves the baseline and skips inference. A failed file check or an exceeded internal work bound aborts the command. Do not interpret partial outputs. Recruitment is limited to 250,000 retained pairs and 64 million retained sequence bases. The Python pass has separate caps on seed hits, family size, comparisons and proposed types. A limit is a reason to investigate that sample.

## Why a type can be added

Recruit pairs with an exact 13-base repeat seed on either strand. Compare terminal conservation to the adjacent variable sequence, collapsing identical outer contexts. Require at least six context votes per stable edge. Test shifts of up to two bases on each side. Search for a 23–50 base spacer with two observed junctions on one read or a unique proper overlap of at least 13 internal bases between different fragments. No intervening bases are guessed. A fragment can contribute at most one depth count at a given position.

The selected repeat must be in the linked inventory. Both ends must be stable. Require six linked spacer types, two of the candidate length and at most one base of deviation from the median. Both 7.8 disagreement scores, for the repeat and the median scored family member, must be at most 0.5. These ranks reflect previous annotation agreement. They do not measure the probability of biological truth. Reject very similar old types and competing eligible new types. Require at least half the triplets to be distinct, a best-observed Phred quality of at least 25 at every position, two fragments and two offsets. The best supporting junction pair must span at least 19 repeat bases at each end with at most one combined mismatch.

* **Replicated** calls have at least two exact fragment observations at every spacer position. Each observation can cover only part of the type.
* **Anchored join** permits a position at depth one only for an overlap-only proposal with exact repeat anchors. Require at least 1,000 aligned repeat bases in observations spanning at least 19 bases, with at most 0.5% disagreement. Repeat variation can also raise this rate.

The original ten-base threshold failed its first comparison. The rule in the packaged `policy.json` raises that threshold to 19. This choice used the historical cohort and the first four new communities. A second four-community comparison determines whether the package adds calls by default. The constant `RULE` in the source records the first, exploratory setting. The CLI always reads the packaged decision. Distinct fragment records and offsets do not establish independent molecules. Errors or alternative sequences shared across copies can still survive. Neither CRASS nor reference annotations nor true read origins enter prediction. This research package has no connection to the deployed service.
