# Using the council review command

This is an experimental postprocessor for completed research calls. It requires Python 3.11 or later and the small command archive documented in `ARTIFACTS.md`. It has no third-party Python requirements. The archive includes both trained models and the earlier pinned reader modules. It does not contain the upstream callers.

## Inputs

Use a complete Zuck 7.7 result directory, its 7.8 research r2 classification and the associated 7.9 research output with the approved 19-base policy. Keep all nested directories and original manifests intact. Choose one mode per invocation. Use `--standalone` for the follow-up with only the Zuck result directories. For the original three views, supply trusted CRASS 1.0.1 XML generated from **the same library in the same read order**. The baseline uses CRASS with `-r`. XML alone cannot prove input identity.

Check the private archive against the published SHA-256 digest. From the extracted command directory run the following, adjusting the input paths and choosing a fresh output directory for each mode.

```bash
sha256sum -c SHA256SUMS
python3 -B council.py \
    --result77 result77 --result78 result78 --result79 result79 \
    --standalone --output independent
```

The final family protection step uses that standalone result as its only data input. Run this from the extracted command package with the bundled model in place.

```bash
python3 -B family88.py --input independent --output protected
```

The optional comparison with the first study uses a separate output directory.

```bash
python3 -B council.py \
    --result77 result77 --result78 result78 --result79 result79 \
    --crass-xml crass-out/crass.crispr --output reviewed
```

When running directly from the research checkout, add `--model /path/to/standalone.json` or `--model /path/to/model.json` for the corresponding mode. Only the pinned digest is accepted. Require a zero exit status and the output directory’s `council.json` before using any output. This receipt lists the evidence digests, code and model digests, decision thresholds, primary counts, review-only ownership counts and output checksums. The program fails on mixed upstream runs, invalid evidence, missing owners or upstream limits. It accepts up to 512 repeat types, 100,000 exported spacer types and 10,000 preliminary spacer types per family. Keep the original calls if any check fails.

## Outputs

Each output view has `repeats.fasta`, `review_repeats.fasta`, `spacers.fasta`, `review_spacers.fasta` and `links.tsv`. The two files for each target together recover every input type and original header. Order may change. The primary subsets are conditional on Zuck having discovered the type. The command cannot recover a missing call.

| Directory | Selection | Intended use |
| --- | --- | --- |
| `primary/` | Standalone strict score ≥ 0.21 for repeats and ≥ 0.17 for spacers | Single output of `--standalone` on the second panel |
| `preserve/` | Larger of strict and broad support, with a threshold set just below the weakest protected out-of-fold bin | Review where previously supported identities matter. Verify against the full inventory. |
| `balanced/` | Strict score at the threshold selected for low disagreement with high retention | Primary experimental comparison with CRASS |
| `precision/` | Stricter threshold optimized for classification F1 on discovered calls | Shorter list for manual inspection with greater recall risk |

Read `links.tsv` using the canonical sequence as the key. Each original owner–spacer pair has separate `repeat_primary` and `spacer_primary` indicators. A spacer can be primary while all its repeat owners occur in the review file. Include those owners from the review inventory when examining the corresponding array. The command never silently reassigns ownership.

`scores.tsv` has one record per target and original sequence. Larger `strict` scores indicate stronger predicted exact agreement with both annotation tools. Standalone uses only the `strict` score and a `primary` flag. In XML mode, larger `broad` scores indicate greater predicted use in at least one original reference assignment. The scores are ranking statistics. They are not calibrated probabilities of biological truth. The three binary fields in the XML mode record its decisions. Always report which view you used.

`alternatives.tsv` lists same-family, same-length alternatives one substitution away from an emitted spacer. The `supported` field requires the earlier near-prior conflict, stable unchanged boundaries, a direct observation, multiple fragments and offsets, replicated depth, adequate quality, diversity and anchor evidence. `suggest` also requires the specified risk floors, one owner and a unique pairing in both directions. A missing risk is shown as −1. A suggestion calls for inspection. No FASTA contains an automatic replacement.

Keep the primary and review files together. Threshold selection used simulated libraries. Previously matched calls can be in review, including many from the same array. Unfiltered Zuck remains the reference inventory for recall-sensitive work.

## Family protection

Use the files directly under `protected/` once the command succeeds and `family.json` is present. The same FASTA and link conventions apply. In this directory `scores.tsv` contains both the previous `standalone` flag and the updated `primary` flag. The command verifies the standalone receipt, file digests, model, inventory, threshold decisions and ownership. It adds previously withheld types back to the primary files. All original standalone primary types remain primary.

* In each original family of n distinct spacers, only the lowest-scoring floor(n/10) may stay in review. A tied group crossing this limit is restored. A shared spacer is restored if any owner requires it.
* A previously withheld repeat becomes primary if it owns retained spacers from at least two components after grouping one-substitution neighbors on either strand.
* Retaining 90% of a family's calls cannot guarantee 90% of its true matches. The rule can return incorrect predictions to the primary files. The original standalone directory keeps the earlier decisions.

## Package checks

Run the regression tests inside the extracted command directory when using an authorized test environment.

```bash
python3 -B -m unittest discover -s . -p 'test_*8[68].py'
```

Archive and output checksums provide integrity checks. Retain the trusted external digest and original command records alongside any downstream analysis.
