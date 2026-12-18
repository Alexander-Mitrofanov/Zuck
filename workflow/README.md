# Zuck 7.12 for Linux

**Linux x86-64 · paired short reads · Python 3.11+ · offline**

This distribution finds CRISPR repeat and spacer sequence types in paired FASTQ files. It bundles the native discovery engine, trained models, recruitment programs and all downstream Zuck steps. A single launcher runs the frozen workflow. Choose the default `joint` policy for overall spacer accuracy, or `replicated` to require more evidence for each replacement.

Read [the release notes](RELEASE.md) for features, benchmark results and the rare-variant warning. The research archive has no CRASS, genomic annotation service, Python package installation or network dependency at runtime. Use a compatible Linux system with standard native runtime libraries and space for the intermediate results and temporary decompression of both mates.

## Extract and verify

Download the Linux ZIP and the matching `.zip.sha256` file from the [Zuck 7.12 release](https://github.com/Alexander-Mitrofanov/Zuck/releases/tag/v7.12). GitHub’s automatic source archives omit compiled executables. Run these commands in the directory containing both downloads.

```bash
sha256sum -c zuck-7.12-research-linux-x86_64.zip.sha256
unzip zuck-7.12-research-linux-x86_64.zip
cd zuck-7.12-research-linux-x86_64
python3 -B zuck.py --verify
python3 -B zuck.py --version
```

If your extractor strips Unix permissions, restore the execute bits on the four native programs before verification.

```bash
chmod +x components/77/baseline/baseline/baseline/baseline/baseline/baseline/core/{Zuck,zuck-kmer-spectrum} \
  components/78/scan78 components/79/recruit79
```

Keep the component directories intact. Their internal manifests are used by the frozen programs. SHA-256 digests check integrity and require a trusted source for the expected values.

## Start with paired FASTQs

Set `R1` and `R2` to the two mate files, in their original order. Use synchronized four-line LF FASTQ with Phred+33 qualities, plain or gzip. Supply a new directory for the results.

```bash
python3 -B zuck.py --input-files "$R1" "$R2" --output-folder result
```

The launcher runs each stage in a separate process. It keeps intermediate results, logs and receipts. Check the exit status, then look for `result/run.json`. An interrupted run or a failed integrity or upstream limit check can leave partial files. Use a new directory when retrying.

## Inspect the results

| File in the output directory | Contents |
| --- | --- |
| `7.12/spacers.fasta` | Final canonical spacer types. Each sequence appears once. |
| `7.12/repeats.fasta` | Canonical repeats retained from 7.11. |
| `7.12/links.tsv` | Associations with repeat families. An owner with `repeat_primary=0` is outside the primary repeat set. |
| `7.12/review_spacers.fasta` | Original 7.11 spacer sequences displaced in this step. |
| `7.12/review_repeats.fasta` | Empty by design because this step preserves the repeats. |
| `7.12/decisions.json` | Evidence, rejection reasons, minimum eligible policy where available and `chosen.spacer_map`. |
| `7.12/zuck712.json` | Policy and checksums for the baseline, inputs, software and six exports. |
| `run.json` | Completion record, final counts and per-stage receipt hashes. |
| `standalone/scores.tsv` | Earlier ML scores for upstream candidates. Available on a full run. Scores describe annotation agreement and are not calibrated probabilities of final biological correctness. |
| `7.11/` and earlier folders | The full run retains the original calls, earlier corrections and review files for auditing. |

A zero-call result can be valid. Sequence types and links do not establish genomic order, copy number, a unique physical array or a host. Keep upstream results for traceability. The final review FASTA only covers changes in the last step.

## Reuse a completed 7.11 result

For a second analysis of the preceding run, use the same original mate files and a new destination. The replay verifies the 7.11 version, software fingerprints, output checksums and FASTQ byte digests. A different gzip wrapper changes the digest even for identical decoded reads.

```bash
python3 -B zuck.py --result711 result/7.11 --input-files "$R1" "$R2" \
  --policy replicated --output-folder conservative
```

An existing compatible research 7.11 directory works in place of `result/7.11`. Reusing it runs only the final step. Keep that external directory. The launcher leaves its files unchanged.

## Distribution contents

`components.json` records the seven source package digests. The directory names 77, 78 and 79 refer to the upstream native discovery chain, corrected 7.8 r2 classifier and 7.9 recovery stage. The ml directory supplies the standalone model. Directories 710, 711 and 712 contain the later refinements. The historical component guides refer to their original test environment. The full public ZIP contains all seven components and needs no access to that environment. The top-level launcher selects the workflow evaluated for this release. The native engine's [license](LICENSE.txt) and [upstream attribution](UPSTREAM.md) are included.

For an optional local check of the final module in an extracted distribution, run `python3 -B -m unittest discover` from `components/712/`. The standalone launcher is `zuck.py` at the archive root.
