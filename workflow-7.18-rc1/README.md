# Zuck 7.18-rc1

Offline release candidate for Linux x86-64 and Python 3.11 or later. Zuck reports distinct CRISPR repeat sequences, spacer sequences and their associations in paired FASTQ files.

Use **`--policy short125`** to try the new recovery method on small libraries with uniform 100–150 base reads. Omitting `--policy` preserves the 7.12 workflow. The [release notes](RELEASE.md) describe the comparisons, missing rare spacers and limits on large inputs.

## Extract and verify

Start in the directory containing the ZIP and its matching checksum file. Check the digest against a trusted copy. The ZIP includes the models and native programs. The editing checkout omits these files.

```bash
sha256sum -c zuck-7.18-rc1-linux-x86_64.zip.sha256
unzip zuck-7.18-rc1-linux-x86_64.zip
cd zuck-7.18-rc1-linux-x86_64
python3 -IB zuck.py --version
python3 -IB zuck.py --verify
```

Use an extractor that preserves Linux executable permissions and a filesystem that permits program execution. Keep the `components` directory intact. The launcher checks the package manifest before processing. A compatible standard Linux native runtime is required. There is no network, CRASS or pip dependency at run time.

## Run the new method

Replace the example paths with your synchronized mates and a new output directory.

```bash
python3 -IB zuck.py --policy short125 \
  --input-files R1.fastq.gz R2.fastq.gz --output-folder result
python3 -IB zuck.py --verify-result result
```

For the recovery policies, supply two distinct nonempty files with the same records in the same order. Use four-line FASTQ with LF line endings, A/C/G/T/N bases and matching Phred+33 quality lengths. Each record must have at least one known base. All ends in both files must have a single common length from 100 through 150 bases. Mate identifiers must match after an optional `/1` or `/2` suffix. Mate labels, if supplied, must agree with the order. The launcher accepts plain or gzip input and records both original and decoded SHA-256 digests.

Provide scratch space for both decoded files and working copies. Keep the final directory separate from the software components. Recovery runs can be expensive and retain intermediate outputs. The performance study used small simulated libraries. This candidate has no automatic fallback for unsupported records, exhausted memory or upstream limits.

| Policy | When to use it | Output |
| --- | --- | --- |
| `short125` | Use Joint recovery through 125 bases and Rapid recovery from 126 bases. | `result/7.18/` |
| `recovery-joint` | Also run the 7.17 parent for longer reads to review calls that the faster branch might lose. | `result/7.18/` |
| `joint`, the default | Reproduce the 7.12 joint correction workflow. | `result/7.12/` |
| `replicated`, `phase` or `observed` | Run a previous 7.12 correction policy. | `result/7.12/` |

The classic policies also accept `--result711` to reuse a compatible 7.11 baseline. The previous `joint` policy is distinct from `recovery-joint`. Classic commands keep the original version in their receipts and the previous output layout.

## Read the results

Check the exit status and the **top-level** `result/run.json` before using any files. Failed or interrupted jobs may have partial results and logs. Preserve the directory and use a fresh path for a retry.

| File under `result/7.18/` | Contents |
| --- | --- |
| `spacers.fasta` | One entry per distinct selected spacer. |
| `repeats.fasta` | One entry per distinct repeat in the selected associations. |
| `links.tsv` | Repeat and spacer sequences for each selected association. A spacer can have several repeat partners. |
| `review_spacers.fasta` | Extra spacer candidates that the recovery rule rejected. They are excluded from the selected output. |
| `decisions.json` | For each extra candidate, its evidence group, training hits, training total, decision and proposed repeat partners. |
| `run.json` | The inner selector record with checked component digests, selected method, times and output hashes. |
| `additions/` and optional `seven/` | The parent calls and intermediate evidence used by this branch. |

The completion record at `result/run.json` includes final counts and checksums, scan warnings and the selected policy. `--verify-result` checks the final recovery files, agreement between the selected links and FASTA files, and package identity. It does not validate biological accuracy or recheck all intermediate files. The review file cannot include candidates from a parent that was skipped.

A zero-call result can be valid. Sequence associations alone do not establish array order, genomic location, abundance or host identity. See [upstream attribution](UPSTREAM.md), the [core license](LICENSE.txt), [component digests](components.json) and [packaged file information](BUILD.json).
