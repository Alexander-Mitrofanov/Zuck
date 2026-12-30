# Zuck 7.3 research edition

The verified private release ZIP includes the unchanged Linux x86-64 7.2 distribution in `baseline/`. The source checkout omits binaries, fitted models and the generated policy. Use Python 3.11 or later. Run inside the extracted release directory.

```bash
sha256sum -c SHA256SUMS
python3 -B zuck73.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result
```

Supply one FASTQ or two synchronized Phred+33 files, plain or gzip, and an empty or new output directory. In paired mode use four-line FASTQ records, corresponding read names, and consistent /1 and /2 or CASAVA tags when present. New observation modules abstain if they cannot verify pairing. Inspect `limits` in the run summary. No source genomes, labels, coverage flags, external models or other callers are needed to run the package.

## Choosing an inventory

* Use `spacers.fasta` for the primary canonical spacer inventory. Use `inclusive.fasta` to retain every primary 7.2 observation alongside any new primary sequences. `v72/spacers.fasta` gives the prior inventory alone. For every original 7.1 call use `v72/inclusive.fasta`.
* When enabled, `precision.fasta` applies a more selective rule to the primary inventory. Use this file only if you accept the possibility of losing genuine rare observations. One complete repeat–spacer–repeat unit can contain a sequencing error. Conversely, depth imbalance can reflect a low-abundance allele.
* The baseline directory in the output, `v72/`, retains earlier evidence and arrays. All downstream decisions apply to the inventory of distinct spacer sequences. They do not reconstruct array order or revise native graph files.
* `audit.tsv` orders the 7.2 calls for review, marks primary retention and tags the first tenth (rounded up). A higher score means earlier review. The previous absence score remains visible. If the optional new ranker qualified, its `rank` value estimates review priority for source-absent competitors. Neither score controls admission. New additions have separate evidence and no inherited score.
* `changes.json` lists removals, additions and protected parents by rule. An empty evidence field denotes an unmeasured value. Consult the flags for actual proposals. The applicable rules are listed in `policy.json` and repeated in `zuck73.json`. A package with `candidate` set to true is a study build only. Only a completed `zuck73.json` signifies success. It binds input hashes, baseline receipt, implementation, policy, output hashes, counts and scan limits.

## Evidence modules

The release includes only the components needed by the selected policy. The candidate archive also records unsuccessful alternatives for reproducibility.

* Noise evidence compares an isolated observation to a unique supported neighbor. The clipped rule needs partial observations at each altered site on at least four distinct parent fragment sequences at three offsets and evidence of isolated errors at two other parents in the family. An additional child witness vetoes removal. The mate rule requires a unique, high-quality discordant overlap. The optional precision rule needs a one-edit neighbor independently supported in two scans, six or more intact parent observations, at least four distinct junction fragments at three offsets and independent site support. See `noise.tsv` and `context.tsv` if enabled.
* Read-end recovery joins opposing exact repeat anchors from distinct fragment sequences using at least 15 overlapping spacer bases. It applies to low and mixed routing. It can recover a sequence from two partial ends or one spanning observation with limited distal repeat support. See `rescue.tsv` if enabled.
* Polishing tests a one-base correction of a singleton without a near neighbor. Require agreement from three distinct fragment sequences (five in strict mode), three offsets, evidence spanning the corrected spacer, no repeated 19-base witness for the original allele and no competing catalog type. See `polish.tsv` if enabled.

The new modules use one additional synchronous read pass when needed. Identical read pairs collapse to the same fingerprint. Different sequences cannot prove molecular independence. The results describe short-read simulations. They provide no universal guarantee of recall or biological validity. See `baseline/baseline/core/LICENSE.txt` and `baseline/baseline/core/UPSTREAM.md` for upstream terms. No deployment is included.
