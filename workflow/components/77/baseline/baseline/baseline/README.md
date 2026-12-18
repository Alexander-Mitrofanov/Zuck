# Zuck 7.4 research edition

Run in the verified Linux x86-64 release directory with Python 3.11 or later.

```bash
sha256sum -c SHA256SUMS
python3 -B zuck74.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result
```

Supply one or two ordered Phred+33 FASTQs, plain or gzip, and an empty or new folder. Use synchronized four-line records with the same read name, optional /1 and /2 suffixes or consistent CASAVA mate tags. Inconsistent pairs or read limits can cause the affected screen to abstain. Check the completion receipt `zuck74.json` and its limit fields. The distribution contains the unmodified 7.3 package in `baseline/`. No labels, external caller, depth setting or organism identifier is required.

* `spacers.fasta` is the primary canonical inventory. Only the rules listed in `policy.json` under `primary` affect it. A package marked `candidate` is for the comparison only.
* `v73/spacers.fasta` restores the previous baseline. `inclusive.fasta` contains every original and every adopted primary correction. Use the inclusive output when loss of a rare allele matters. New edits affect the spacer inventories only. The original arrays remain under `v73/`.
* `audit.tsv` links each original observation to its primary action and replacement, and preserves its 7.3 score and review position. The score belongs to the original observation. A replacement for suppression names a retained parent. A replacement for correction names a new sequence. The nested 7.3 audit contains the previous model evidence. `changes.json` records per-rule proposals before parent and sibling protection. Refer to the audit and final FASTAs for the combined decision.
* If `precision` is enabled, `precision.fasta` is a separate, more selective view. Its `precision_change` column in the audit shows changes from 7.3. It can remove a genuine rare allele even when supported by a complete unit. The primary view protects complete original units.

The package records sequence and read evidence in TSVs for the enabled modules. Polishing requires consensus from three distinct fragment sequences at three offsets, support across the proposed spacer, a single original observation and no second discriminating 19-base witness for it. It vetoes conflicts and collisions. Agreement screens require a single supported alternative with independent site and junction observations, and additional quality, sequence and ML checks. The reserve rule retains an extra nearby observation where available. Sequence fingerprints cannot prove that observations came from independent molecules.

The caller uses only the reads and prior discovery evidence. The research comparison tests additional mechanisms disabled in the release. See the accompanying evaluation and release notes for the exact policy and limitations. Upstream terms are in `baseline/baseline/baseline/core/LICENSE.txt` and `baseline/baseline/baseline/core/UPSTREAM.md`.
