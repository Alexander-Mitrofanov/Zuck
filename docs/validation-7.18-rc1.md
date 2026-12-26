# Zuck 7.18-rc1 validation

[User guide](../workflow-7.18-rc1/README.md) · [Study included in the ZIP](../workflow-7.18-rc1/RELEASE.md) · [Stable 7.12 release](https://github.com/Alexander-Mitrofanov/Zuck/releases/tag/v7.12)

**Keep the 7.12 default for shallow libraries like the 1× examples below.** The `short125` policy gained 2.28 points of exact spacer F1 overall on the 7.12 benchmark and reduced run time on its 150-base inputs. The advantage depended on read length, coverage and the definition of a match.

The following two studies used different data and references. In both, a distinct spacer counts once per library in either orientation. F1 is twice the number of matches divided by the sum of the reference and reported counts. Percentages use unrounded totals. Both studies used simulated reads. Neither new policy has been validated for natural metagenomes or full-size mixtures.

## Original 7.12 benchmark

The published 7.12 ZIP and both new commands were run on the 50 libraries used in the [original benchmark](https://github.com/Alexander-Mitrofanov/Zuck/blob/v7.12/workflow/RELEASE.md). They contain 3,495,941 pairs of 150-base reads from ten simulated communities. One community provides five background controls and the other nine have 4,420 agreed spacer opportunities. The wider reference has 5,505 opportunities. All four methods returned zero spacers on the five background controls.

| Method | Exact matches | Unmatched | Missed | Exact F1 | Tolerant F1 | Wider reference, exact F1 | Community score |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7.18-rc1 `short125` | 3,445 | 1,030 | 975 | **77.46%** | 80.16% | 83.97% | **82.42%** |
| 7.18-rc1 `recovery-joint` | 3,454 | 1,062 | 966 | 77.31% | 80.21% | **84.04%** | 82.21% |
| 7.12 default | 3,287 | 1,037 | 1,133 | 75.18% | **80.44%** | 81.27% | 77.24% |
| CRASS 1.0.1 | 2,264 | 1,586 | 2,156 | 54.75% | 72.53% | 61.59% | 61.66% |

The 7.12 command reproduced the archived inventories on all 50 inputs. Results for CRASS 1.0.1 use archived calls. The main reference requires agreement between two annotation programs. The wider reference accepts either program. An unmatched call need not be a biological error. Tolerant matching allows a length ratio of at least 90% and identity of at least 90% across the shorter sequence, with one-to-one assignment.

The community score gives equal weight to exact and tolerant F1, to ordinary and added-error conditions, and to each of the nine positive communities. It first averages the available depths within each condition. `short125` improved that score on seven communities and lost on a03 and a09. Its average gain over 7.12 was **5.17 points** with a paired 95% resampling interval from +0.47 to +11.90 points. The a01 gain alone was 29.61 points. The communities had been used during earlier development. These estimates describe a retrospective comparison.

The analysis also resampled the nine positive communities 10,000 times for the pooled exact and tolerant comparisons, keeping the five inputs of each community together across versions. The five background controls contributed zero counts. The paired difference in pooled exact F1 was **+2.28 points** with a 95% percentile interval from +0.29 to +5.40. Omitting one community at a time gave gains between +1.70 and +3.82 points. The tolerant difference was −0.29 points, with an interval from −2.24 to +2.91. There is no clear winner under that more permissive rule. Figures use unrounded scores.

Two intermediate research methods had slightly higher pooled exact F1 on this panel. The 7.17 calls reached 77.66% and Rapid 3 reached 77.55%.

### Coverage and additional errors

Each line pools ten libraries including the background control. The error simulation added substitutions to 1% of bases at the matching depth.

| Condition | 7.12 F1 | `short125` F1 | `recovery-joint` F1 | CRASS F1 | Unmatched 7.12 → `short125` |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1× ordinary | **63.03%** | 58.91% | 59.05% | 40.93% | 107 → 201 |
| 3× ordinary | 79.19% | **79.24%** | 78.67% | 64.31% | 187 → 201 |
| 6× ordinary | 83.70% | **87.66%** | **87.66%** | 70.89% | 236 → 213 |
| 3× with added errors | 65.27% | **71.69%** | 71.63% | 42.88% | 272 → 206 |
| 6× with added errors | 81.08% | **85.43%** | 85.25% | 49.51% | 235 → 209 |

Relative to 7.12, `short125` added 272 matches, lost 114, avoided 272 unmatched calls and introduced 265. Of the 265 newly unmatched calls, 62 are in the wider reference. Of the 272 it removed, 24 are in that wider reference. Both methods missed 861 agreed spacers.

### Runtime on all 50 libraries

| Command | Wall time in seconds | Faster than public 7.12 |
| --- | ---: | ---: |
| 7.12 default | 1,000.66 | — |
| 7.18-rc1 `short125` | 184.71 | 50 of 50 |
| 7.18-rc1 `recovery-joint` | 1,194.19 | 0 of 50 |

The `short125` command used 81.54% less time than 7.12. All three commands ran serially on one server with a four-CPU quota and an 8 GiB limit. For each pair of commands, each ran first 25 times. Times include launching the program and writing results, with one run per command per input. Separate checks after execution are excluded.

## Low-coverage errors

A review of all ten 1× libraries and two higher-depth examples checked disagreements against the reads, source assemblies, annotations and intermediate calls. A shortened call here is a strict contiguous part of an annotated spacer in either orientation, shorter by one to twelve bases, with no exact match in the wider reference.

At 1× the length rule introduced **106 unmatched calls and removed 12**, for a net increase of 94. It gained 22 agreed calls and lost 25. Of the 106 additions, 105 occurred somewhere in the source assemblies and all 106 occurred intact in the reads. Only four were exact matches in the wider annotation set. **Ninety-nine were shortened calls.** The problem appears to be where a spacer starts or ends. Observing the full reported string does not confirm the boundaries.

All 106 additions appeared in the Rapid 3 parent. The Context step retained 105, and the final recovery step restored one. None of the 25 lost matches was in the candidate’s review list. Checking just the recovery decisions would miss the main problem.

| Example | 7.12 matches / unmatched | `short125` matches / unmatched | What changed |
| --- | ---: | ---: | --- |
| a03, 1× | 130 / 88 | 125 / 167 | Of the 83 new unmatched calls, 81 were shorter parts of annotated spacers. All 83 survived the Context step. |
| a07, 1× | 30 / 6 | 18 / 20 | All 18 new unmatched calls were shortened. Each of the 16 lost agreed spacers contained a shorter selected call. |
| a07, 6× | 22 / 37 | 57 / 11 | At higher coverage this same community gained 35 matches and lost none. Six of seven newly unmatched calls had support in one annotation track. |
| a03, 3× with added errors | 133 / 158 | 142 / 140 | The new command avoided 38 unmatched calls and added 20. Sixteen of those 20 appear in the wider reference. |

The two 1× examples account for 93 of the 94 net additional unmatched calls. Both new policies reported the same exact counts on those two inputs. Running the slower policy alone did not resolve the low-coverage problem.

## Accuracy with known simulated answers

This second comparison used 160 small positive libraries across 16 simulated source blocks. Each block contributed two depths at five read lengths. The reference consisted of 36,800 planted spacer identities, including 3,840 rare targets. The length rule selects Joint recovery through 125 bases and Rapid recovery from 126 bases.

| Method | Correct calls | False calls | Missed | Exact F1 | Rare targets found |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7.18-rc1 `short125` | 23,547 | 4,080 | 13,253 | **73.10%** | 1,358 |
| Always Joint recovery | 23,636 | 4,339 | 13,164 | 72.98% | 1,361 |
| 7.17 | 17,842 | 4,180 | 18,958 | 60.66% | 811 |
| 7.12 default | 11,512 | 5,024 | 25,288 | 43.17% | 450 |
| CRASS 1.0.1 | 10,243 | 4,492 | 26,557 | 39.75% | 409 |

The new length rule gained **29.93 percentage points** over 7.12 and **33.35** over CRASS. The original analysis resampled the 16 source blocks together across methods, preserving the shared inputs across depths and lengths. The 95% intervals were +26.26 to +33.71 and +30.78 to +36.30 points, respectively. The 0.12 point gap between the two new policies was uncertain.

The length rule recovered 63.99% of all 36,800 planted identities and 35.36% of the 3,840 rare ones. It made no calls on 16 nuisance-only controls. It recovered none of 768 deliberately removed targets on 32 additional controls but made 690 other false calls on those files. These controls are separate from the 160 positive libraries.

The five lengths and two depths of each source block share evidence. The simulations use the same generator as the recovery training data. All 208 positive and control runs reproduced the recorded results. The 7.12 download reproduced the earlier calls on those same inputs. The comparisons with 7.17 and CRASS use the recorded inventories. The next table shows how individual calls changed when switching to `short125`.

| Compared with | New correct calls | Correct calls lost | Errors avoided | New errors | Rare calls gained / lost | Libraries with higher F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7.12 | 12,259 | 224 | 3,810 | 2,866 | 936 / 28 | 160 of 160 |
| 7.17 | 6,064 | 359 | 2,384 | 2,284 | 598 / 51 | 157 of 160 |
| CRASS | 13,901 | 597 | 3,811 | 3,399 | 1,018 / 69 | 160 of 160 |

Both versions 7.12 and 7.18 missed 13,029 planted spacers and shared 1,214 false calls. The net reduction of 944 errors hides 2,866 new ones. The same source block contributes multiple libraries, so the 160 comparisons are correlated.

### Individual gains and losses against 7.12

* **Block 97611, depth 6, 150 bases.** The new command avoided 103 false calls and added 14. It recovered 106 correct spacers and lost one, a rare target.
* **Block 97601, depth 6, 100 bases.** It recovered 87 correct spacers and lost six. It added 41 false calls and avoided only five. A higher F1 can still mean more errors to review.
* **Block 97614, depth 2, 135 bases.** It recovered 54 correct spacers and lost 16, the largest number lost in one library. It added 38 false calls and avoided 21.

## Timing across read lengths

The first four source blocks supplied 40 inputs. Both packages ran once per input on identical mates, with each package going first 20 times and equal representation of plain and gzip files.

| Bases per read | Libraries | 7.12 default | 7.18-rc1 `short125` | Change in total time |
| ---: | ---: | ---: | ---: | ---: |
| 100 | 8 | 20.74 s | 34.24 s | 65.06% longer |
| 110 | 8 | 22.79 s | 37.70 s | 65.41% longer |
| 125 | 8 | 21.94 s | 38.16 s | 73.95% longer |
| 135 | 8 | 24.52 s | 11.99 s | 51.10% shorter |
| 150 | 8 | 28.58 s | 13.52 s | 52.69% shorter |
| **Combined** | **40** | **118.57 s** | **135.61 s** | **14.37% longer** |

The new command was faster in all 16 comparisons at 135 and 150 bases. The public 7.12 command was faster in all 24 comparisons at 100, 110 and 125 bases. This small timing sample has one pair of runs per input. The [earlier 34.07% saving](../workflow-7.18-rc1/RELEASE.md#speed-and-trade-offs) compares two research policies, each using a second search. Different workloads may give different times.

## Can the older calls identify the right boundary?

An exploratory check paired a spacer reported only by `short125` with a longer one reported only by 7.12 when the shorter sequence was a contiguous part of the longer sequence in either orientation. The difference had to be 1–12 bases and each member had to have exactly one partner. The check used only the calls to form pairs before consulting the answers.

| Test | Unique pairs | Longer call helped | Longer call hurt | Neither matched | Exact F1 before → after hypothetical replacement |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original 50, agreed reference | 33 | 32 | 0 | 1 | 77.46% → 78.18% |
| Original ten 1× libraries, included above | 17 | 16 | 0 | 1 | 58.91% → 60.99% |
| 160 positive libraries with known answers | 1,821 | 43 | 1,664 | 114 | 73.10% → 68.06% |

The rule flagged 17 disagreements in a07 at 1×, including 16 lost agreed calls. It flagged none in a03 at 1×, where the candidate had made 83 new unmatched calls. The result reversed on the known-answer simulations, where the shorter sequence was usually correct. An exact match to part of another sequence is not sufficient evidence for either boundary. The release includes no automatic replacement.

## Package verification

The Linux ZIP was assembled three times with identical bytes. All four additional C++ programs rebuilt byte for byte. The release passed 228 component tests, 23 rejection checks, six classic-command checks and 210 recovery replays. Routing and output verification passed at all 51 supported integer lengths using one simulated library. The measured accuracy results cover only the five lengths shown in the timing table.

The benchmark results apply to the ZIP with SHA-256 `9bf43186296ce2acc7b034efa0c107dfa9510d2f745faa565cd4ce3142f17e77`.
