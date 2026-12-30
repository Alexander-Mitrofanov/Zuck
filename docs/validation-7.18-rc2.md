# Zuck 7.18-rc2 performance and compatibility

[Linux release](https://github.com/Alexander-Mitrofanov/Zuck/releases/tag/v7.18-rc2) · [User guide](../workflow-7.18-rc2/README.md) · [Execution details](../workflow-7.18-rc2/RELEASE.md) · [Build identities](../workflow-7.18-rc2/BUILD.json) · [Earlier accuracy study](validation-7.18-rc1.md)

**The optional recovery policies take less time and return the same scientific files as 7.18-rc1 on the tested inputs.** The default workflow is still 7.12. This release makes no claim of improved accuracy.

Two steps in a recovery job now reuse a search result after checking the ordered input, configuration and evidence. A trace of a controlled run counted one discovery call in rc2 and two in rc1. Each scoring step still runs separately. The shared result lasts only for that job. Of 260 packaged files, 249 are byte-identical to rc1, including all eight native programs, the trained models and the selection table.

## Matched timings

Each timed session ran rc1, serial rc2 and rc2 with `--overlap-stages` on each input using `--policy short125`. A second session reversed the command order within each file. The 768 commands cover 128 inputs observed twice on one Linux x86-64 host with a four-CPU allowance. Percentage saved equals 100 times one minus the ratio of summed candidate seconds to summed rc1 seconds on the same files. The combined estimates pool both sessions. Intervals use the 2.5th and 97.5th percentiles of 10,000 paired resamples of source groups, keeping related inputs, both orders and all commands together.

| Panel | Files | Serial, first | Serial, reversed | Serial, combined (95% interval) | Overlap requested, combined (95% interval) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary simulations | 48 | 11.67% | 11.63% | 11.65% (11.20–12.13%) | 19.45% (18.99–19.85%) |
| Historical positives | 64 | 3.12% | 2.94% | 3.03% (2.83–3.29%) | 6.92% (6.45–7.49%) |
| Reference negatives | 16 | 3.18% | 3.09% | 3.13% | 7.71% |

The reference negatives came from four source groups, so only descriptive results are shown. Serial rc2 finished sooner than rc1 in both sessions on 125 of 128 inputs. Its three losses in the reversed session were below 0.08 seconds each. Primary inputs used 100 and 150 bases. The historical panels used 110 and 150. Joint includes the unchanged 7.17 program, which took much of the time on the historical positives.

The two recovery schedules are alternatives. On Joint alone, requesting overlap reduced total time by another 11.43% on the primary panel and 4.68% on historical positives relative to serial rc2. The sampled primary peak across the process tree rose by 30.7 MiB and 35.2 MiB in the two sessions. With one CPU, all 24 primary Joint jobs took longer with overlap, by 0.85% in total, and the sampled peak increased by 46.7 MiB. Rapid has one parent command under either request. Use serial execution where resources are limited. Process-tree measurements are approximate and can count shared pages more than once.

## Output equivalence

The check used the ordered hashes of decoded mates to count **2,958 distinct supported inputs**. Some inputs occur in multiple tests or with two policies. Of 2,966 distinct input and policy combinations, 226 had valid empty results. Equivalent compressed and uncompressed views count as the same decoded input when both ordered contents agree.

| Panel | Cases | rc1 runs | rc2 runs |
| --- | ---: | ---: | ---: |
| Original saved results | 261 | 0 | 522 |
| Read lengths and explicit Joint checks | 59 | 59 | 12 |
| Extended simulations | 1,056 | 1,056 | 1,680 |
| Changes to input presentation | 1,664 | 1,664 | 1,989 |
| Both four-CPU timing sessions | 256 | 256 | 512 |
| One CPU | 48 | 48 | 96 |
| Gzip | 48 | 48 | 96 |
| Moderate mixtures | 112 | 112 | 168 |
| Total runs | | **3,243** | **5,075** |

Original cases used saved hashes, with fresh rc1 comparisons supplied by other panels. Every distinct supported input and policy had a matching rc1 reference run. All 25,375 final files and 105,456 intermediate files checked in the candidate comparisons agreed. The five scientific outputs are the spacer, repeat and review FASTA files, `links.tsv` and `decisions.json`. Timings, temporary paths, package identity and execution metadata were checked separately. Compare the same record order and mate assignments across versions.

All 51 integer read lengths from 100 through 150 were checked. The suite also covered 228 component tests, six classic commands, 23 earlier rejection cases, 16 search reuse checks, seven scheduling option checks and six failure scenarios including interruption. Both versions rejected all 48 additional unsupported mixed-length inputs. Verification of a completed run checks file integrity and consistency. It cannot establish biological correctness.

## Accuracy and time against earlier commands

A separate run compared four programs on the same 128 inputs. Times below come from that session. Exact spacer F1 is the harmonic mean of precision and recall using pooled counts. Each distinct sequence is counted once per file in either orientation. Primary simulations have known targets. Historical positives use agreement between references, which can omit genuine identities.

| Command | Primary F1 | Primary seconds | Historical F1 | Historical seconds | Reports on 16 reference negatives |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7.18-rc2 serial `short125` | 71.83% | 133.02 | 71.27% | 863.39 | 0 |
| 7.17 | 61.62% | 194.16 | 67.03% | 1,563.93 | 0 |
| 7.12 default | 41.45% | 154.37 | 65.70% | 1,456.24 | 0 |
| CRASS | 37.89% | 2.40 | 42.54% | 71.51 | 8 |

CRASS finished first on every file. Recovery had the highest measured primary F1, with 6,871 correct identities, 1,220 false reports and 4,169 misses. On historical positives the F1 difference from 7.17 was uncertain, with a paired interval of −0.10 to +10.98 percentage points. Of the 768 unmatched historical recovery reports, 506 occur in the wider reference union.

## Scope and limitations

The tests use related small simulations. The 2,958 inputs include reordered and otherwise related presentations, so the count overstates the number of independent sources. Reordering whole pairs changed two repeat assignments. Swapping mates in two cases lost two correct spacer identities and removed one false report in total. Both releases shared those differences. Recovery can miss rare targets and return shortened spacers at low coverage. The 7.17 component reached a software limit on a previous full-size simulation. These timings do not establish achievable speed, accuracy or memory requirements on natural metagenomes or full-size libraries.

The tested Linux ZIP has SHA-256 `eff943985d8e1b0f9006e71fb555d08a2e26e1cb57aee4e2a7fdb00ff85ac748`. GitHub’s automatic source archives omit native executables. Use the attached Linux ZIP to run the tested distribution.
