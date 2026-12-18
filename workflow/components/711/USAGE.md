# Running the Zuck 7.11 research candidate

This Python 3.11+ postprocessor takes a completed, frozen Zuck 7.10 result directory and the original paired reads. It inherits the previous standalone ML workflow. It adds a deterministic per-library reconciliation step and uses no training data at inference time. The research archive contains the 7.11 scripts, tests and checksums. The released Linux x86-64 recruitment executable and the previous workflow remain separate dependencies.

## Run

Produce `OUT710` following the [7.10 guide](../zuck_diverse_20261217/USAGE.md). Preserve its original result files. Use the same input paths or identical file contents, in the same mate order. Use standard four-line FASTQ, plain or gzip, and allow temporary space for decompression. Choose a fresh directory for `OUT711`.

From the extracted 7.11 package on the private research server, within the authorized resource limits, run the following commands.

```bash
sha256sum -c SHA256SUMS
python3 -B -m unittest test_competition11
python3 -B zuck711.py \
  --result710 "$OUT710" \
  --input-files "$R1" "$R2" \
  --recruit79 "$PACKAGE79/recruit79" \
  --output "$OUT711"
```

The program verifies the version, upstream module hashes, recruitment executable, FASTQ digests and 7.10 output digests. It verifies the upstream files again after inference. Keep both receipts and original inputs. They bind the analyses to the archived software, though checksums are not signatures.

## Interpreting the files

- `spacers.fasta` is the primary canonical spacer inventory. `review_spacers.fasta` preserves original types that were consolidated or corrected. The two files together need not reproduce the original inventory because 7.11 may recover a new consensus.
- `repeats.fasta` preserves the primary repeat sequence types. `review_repeats.fasta` is empty. The repeat inventory can include repeats whose links changed.
- `links.tsv` links the postprocessed spacers to repeats. The `repeat_primary` field identifies which repeat sequences are primary. A nonprimary repeat can still own a spacer.
- `decisions.json` contains the final inventory, the original-to-final `spacer_map`, proposed changes, accepted boundary transfers, counts, cluster decisions and the two stages of the mapping. Each review sequence maps directly to its final destination. Use the original 7.10 result to restore all earlier links.
- `zuck711.json` binds source versions, inputs, recruited pair count, output checksums and the previous receipt. Hashes of the candidate commands and comparisons are also recorded by the research collector.

## Decision logic

First look for a short repeat nested in a longer primary one with 3 to 12 omitted bases. Both repeat junctions must explain the appropriate spacer overhangs in one consistent orientation. Require at least eight distinct trimmed sequences, at least 90% family agreement on a unique length, unique source ownership, a single proposed longer owner per source after filtering, at least eight existing spacer links on that owner and at least three distinct exact spacer coincidences pooled by destination. Do not follow chains of boundary moves. The repeat sequence inventory is unchanged.

Next, group 20–64 base spacers with the same single repeat owner and length. Every pair in a group must be within five substitutions in a consistent orientation with no competing reverse alignment. Skip groups larger than 12 and owner-length buckets above 1,024 types. A distance threshold creates candidates only.

Recruit paired reads using the frozen 13-mer index on the original 7.10 spacer inventory. Within recruited pairs, use 9-base seeds and at least 17 aligned bases. Allow up to one mismatch per ten aligned bases, capped at three. Count distinct strand- and mate-order-independent paired sequence fingerprints at each position. This is a proxy for independent molecules. Partial reads can vote. A conflict within one fingerprint, equality of competing votes, repeated minority bases or competing repeat orientations block a change. Every displaced alternative must be observed in full on exactly one fingerprint with a repeat junction and differ at no more than two sites. The quality summaries are descriptive.

An accepted call may keep a supported primary member (`retain`), recover a fully observed sequence outside the group (`restore`) or reconstruct a consensus not observed in full (`assemble`). The last case requires at least three anchored fingerprints, two supporting fingerprints at every base and disjoint error positions. Preserve all original calls for a rejected group. The module checks for collisions and records its reason for each decision.

## Optional recovery for sensitivity analysis

The post hoc review command below restores every displaced original for groups with an accepted `assemble` decision and omits the corresponding unobserved consensus. It retains the fully observed `retain` and `restore` decisions and any earlier boundary transfers. It produces a separate FASTA of spacer types without changing the 7.11 results or reconstructing links. The frozen comparison uses the original primary calls.

```bash
python3 -B recover11.py "$OUT711" "$PREASSEMBLY_FASTA"
```

Choose a new FASTA path. This review was motivated by a loss in the union check. Its performance needs independent confirmation.

## Limits

A genuine low-abundance allele supported by only one fragment can look exactly like a substitution error. The regression suite demonstrates this failure mode. Keep the primary and review files together for rare-variant analyses. A reconstructed sequence can be a mosaic. Recruitment and substitution-only alignments can miss indels and other conflicts. The benchmark quantifies retention on simulated short-read libraries under two annotation policies. It cannot certify universal recall or per-call biological correctness.
