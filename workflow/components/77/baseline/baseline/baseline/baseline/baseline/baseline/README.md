# Zuck 7.1 research edition

This Linux x86-64 package runs the unmodified standalone Zuck 7.0 adaptive caller, then evaluates its proposed spacers using read qualities, repeat families and two independent frozen logistic models. Python 3.11+ and the standard library are sufficient. Use the extracted package, which contains the verified 7.0 distribution in `core/` and the model beside the launcher. The source checkout omits these generated and packaged dependencies. Run from the extracted directory.

```bash
sha256sum -c SHA256SUMS
python3 zuck71.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result --local-rescue
python3 zuck_review.py result/native70/read_first_entries.tsv --regime low > scores.tsv
```

Use one or two Phred+33 FASTQs, plain or gzip, and an empty or new output directory. In the independent review example replace `low` with the inferred regime in `native70/coverage_routing.json`. Omitting the regime requests scores with abstention. Use the 7.1 launcher for the new pipeline. The executable inside `core/` reports 7.0. No CRASS or reference annotation is used by 7.1.

## Outputs

* `native70/` preserves the full original results and inventory. The 7.1 stage changes the distinct spacer FASTAs only. Native locus and graph files continue to describe the raw inventory.
* `spacers.fasta` is the primary inventory. Withhold a single-entry, one-template type only when there is exactly one same-family, equal-length competitor differing at one position, both appear intact, and the maximum Phred quality at that site is below 30 for the candidate and at least 30 for its peer. Search both orientations. Ambiguous cases, missing evidence and scan limits trigger abstention. Intact read hits are separate from template counts. The procedure can still lose genuine minor alleles.
* `review.tsv` keeps every original canonical type, one-based distinguishing positions in canonical orientation, quality evidence, family diagnostics, both model scores and the inventory decisions. Family word sharing uses distinct types and strand-canonical 15-mers. Terminal means a shared word touches an end of the focal sequence. Neither sharing nor a model score proves a boundary error.
* `strict_spacers.fasta` explores excluding additional sparse-junction calls sharing a 15-mer with another sparse-junction type. `ml_spacers.fasta` explores additional exclusions in predicted low coverage with observed support and a unique family. It requires either annotation disagreement score ≥0.5 with sparse sharing, or absence score ≥0.5 with one orientation-consistent, better-supported neighbor. Neither policy changes the primary FASTA.
* `--local-rescue` triggers a second sparse pass only on predicted mixed libraries. `local_spacers.fasta` augments the primary inventory with novel sparse proposals from one family supported by 2–12 templates and at least two contexts, with no shared 15-mer or Q30 flag. The second pass and its decisions are retained in `local_raw/` and `local_review.tsv` when run. Otherwise the local inventory equals the primary one.
* `zuck71.json` records completion, SHA-256 digests, routing and inventory sizes. An incomplete run should be discarded from analysis.

The independent reviewer uses 14 library-local features and two models frozen in the earlier precision study. The targets are lack of a compatible high-confidence annotation and absence of an exact source sequence. The training data were earlier simulated 1× and 3× communities. Scores outside predicted low coverage are for transfer evaluation only. The model also abstains on missing support and multiple families. No score is a calibrated probability of biological error. All secondary inventories are research comparisons. Confirm uncertain calls independently before drawing biological conclusions.

The bundled upstream license and attribution are in `core/LICENSE.txt` and `core/UPSTREAM.md`.
