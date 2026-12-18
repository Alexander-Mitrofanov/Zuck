# Zuck 7.8 research · corrected edition

Use the **r2** distribution and `classify78.py`. This is a downstream ML module for native Zuck discoveries. It requires the complete output of Zuck 7.7 research and the same two FASTQ files in the original order. The classifier package contains fitted models for repeat and spacer disagreement and an additional model of high-certainty spacer errors. No reference genomes, array annotation tools, CRASS predictions or network access are needed for inference.

## Run

On Linux x86-64 with Python 3.11 or later, start in the extracted r2 classifier directory. Skip the first Python command if discovery has already finished.

```bash
sha256sum -c SHA256SUMS
python3 -B ../zuck-7.7-research-linux-x86_64/zuck77.py \
    --input-files R1.fastq.gz R2.fastq.gz --output-folder result77
python3 -B classify78.py --zuck-results result77 \
    --input-files R1.fastq.gz R2.fastq.gz --output-folder result78
```

Use unwrapped four-line Phred+33 records with LF endings. The scanner compares the first token of each read ID, checks optional /1 and /2 suffixes and ignores trailing mate tags. Support covers plain or gzip files, with temporary space for decompression. Supply the original files byte-for-byte, including any gzip wrapper. Keep the nested result directories intact. Use a new or empty destination and check for a successful exit and complete `zuck78.json`.

## Choosing results

The default `repeats.fasta` and `spacers.fasta` preserve the 7.7 canonical family and linked spacer inventories. The registered primary model failed the improvement criteria. Use `repeats.tsv` and `spacers.tsv` to rank candidates and review the other operating points. Each row describes a strand-canonical sequence type. These separate views do not reconstruct a locus.

| Output prefix | Meaning | Repeat cutoff | Spacer cutoff |
| --- | --- | ---: | ---: |
| `f1_` | Highest exact F1 on validation | 0.65 | 0.80 |
| `budget_` | Most validation TPs within the lower validation FP count of 7.7 and CRASS | 0.85 | 0.75 |
| `retention_` | Preserved validation identities under four scoring definitions | 0.95 | 0.90 |
| `family_` | Exploratory family screen, no change selected in the original split | — | — |

The first three views keep discoveries with disagreement below the cutoff. The names describe the **validation criterion**. Each policy can lose true calls in a new library. Limited upstream scans preserve the baseline in every view. Risk scores are ranks, not calibrated biological probabilities.

* `disagreement_risk` is trained against exact agreement between high-confidence CRISPRidentify and CRISPRCasFinder annotations. It can rank genuine single-tool discoveries as likely disagreements.
* `error_risk` is trained on high-certainty spacer matches and likely errors absent from the source genomes. Repeats have a blank error score because that training definition found no negative examples. `minimum_owner_risk` gives the lowest disagreement risk among a spacer's candidate repeat families.
* Binary columns show inclusion in the default export and each diagnostic FASTA. The receipt gives the cutoffs, file hashes, counts and fallback status. The CLI reconciles upstream manifests, inventory counts and exported family membership. The previous release did not sign every native support measurement. Use trusted upstream evidence.

## What the comparison supports

On 12 test libraries the F1 view cut repeat false positives from 75 to 14 and lost six previously matched repeat types. The retention view cut them to 64 and kept all matched references on both panels. Spacer FP fell from 628 to 580 in the budget view, with 12 lost matches and one gained. The retention view recovered two additional exact spacers but increased FP to 716 and lost one tolerant union match. Use the paired outputs for review. These synthetic results cannot guarantee recall on independent samples.

The corrected edition encodes every selected non-agreed type as a negative for agreement training. The earlier sensitivity run incorrectly treated some of those as matches. Refitting the separate high-certainty models reproduced their original parameters, scores and decisions. The included `zuck78.py` supports the primary comparison internally. Use `classify78.py` for corrected scores, including the trained repeat model.
