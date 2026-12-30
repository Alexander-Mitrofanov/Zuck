# Running the experimental Zuck Rapid package

[Study guide](README.md) · [Speed investigation](FAST.md) · [Independent test](MIXED.md) · [7.17 usage](USAGE17.md)

This is the separate two-pass research caller. The release includes the native scanner, its source, Python code, two fitted forests and the selected operating rule. It starts with the paired FASTQ files and uses no annotation, other tool output or external repeat dictionary.

## Running a checked package

Use the private research server, Linux x86-64, Python 3.11 or later and the compatible system C++ runtime. Verify the SHA-256 of `run/zuck-rapid.zip` against [the artifact register](ARTIFACTS.md) before extraction. Extract into a fresh private directory and set `MODULE` to its absolute path. Set `R1` and `R2` to the ordered mates and `OUT` to a new directory outside the package. Run inside one bounded server research job with the shared lock and private scratch, at most four CPUs and 8 GiB including scratch.

```bash
set -euo pipefail
(cd "$MODULE" && sha256sum --check SHA256SUMS && chmod u+x rapid17)
python3 -IB "$MODULE/runfast.py" --input-files "$R1" "$R2" --output-folder "$OUT"
```

The package is self-contained. No Python dependencies outside the standard library are required. Run its offline checks in the verified extracted directory with `python3 -B -m unittest testrapid testswift`. The two executable entry points above are the only commands needed to call or test the package. The library file `runrapid.py` contains shared functions and an earlier development entry point. Use **`runfast.py`** for the released pair of models.

## Inputs and scale

* Supply two distinct, ordered four-line FASTQ files with matching nonempty read IDs and equal counts. The first header token identifies each pair. Explicit `/1` and `/2` suffixes are checked if present. Uppercase or lowercase A, C, G, T and N are accepted. Use printable Phred+33 qualities with one character per base. Reads must contain 1 to 1,024 bases.
* The Python wrapper accepts plain or gzip input by signature. Allow enough private scratch for both decompressed files. The two native scans visit the full uncompressed inputs. Input hashes refer to the original files.
* Evidence is read-local. Discovery requires two sufficiently long matching text segments on one mate. The candidate repeat range is 19–54 characters, and the intervening candidate range is 20–54. Some short mates and rare, interrupted or complex families cannot meet the discovery or support requirements.
* The scanner limits candidate work per end. It skips placements with over 96 hits and limits local discovery output. It fails on oversized candidate tables or over 600,000 distinct candidate pair fingerprints. The Python stages also limit overlaps, selected repeats and per-family observations. These bounds do not guarantee that any input fits in the research memory envelope. A job that fails or hits a resource limit is an incomplete run. Preserve its files and use a new destination when retrying.

## Outputs

Check for successful exit, `run.json`, its two input hashes and four output hashes. It includes internal stage times and the package manifest digest. Timings inside the receipt omit startup, some checks and export. Use independent timing for comparisons.

| File | Meaning |
| --- | --- |
| `spacers.fasta` | Distinct accepted spacer strings in canonical orientation |
| `repeats.fasta` | Repeat strings with at least one accepted association |
| `links.tsv` | Accepted repeat–spacer associations |
| `decisions.json` | Discovery and placement pair counts, repeats selected before the second pass, candidate scores, evidence summaries and acceptance flags |

The scores are ranking statistics learned from generated text. They are sensitive to coverage, read length and error model. They do not measure biological likelihood, abundance, array order, sequence origin or clinical significance. A high score cannot settle an ambiguous annotation. A missing call can result from discovery, placement or rejection. Rapid does not produce the cumulative retention inventory available in 7.17. Neither research version has been deployed.
