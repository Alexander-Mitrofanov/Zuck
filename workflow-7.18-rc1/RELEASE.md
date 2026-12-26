# Zuck 7.18-rc1 release notes

This Linux release candidate adds two optional recovery policies to the [standalone command](README.md). Existing 7.12 commands keep their previous behavior. The recovery policies target small simulated libraries with uniform read lengths. Larger studies and natural metagenomes need separate validation.

## What changed

Rapid 3 missed many spacers before it could score them. A second search, Context, revisits repeat placement. The recovery step keeps all Context calls and tests selected additional spacers against evidence groups fitted on 944 earlier libraries. It can recover a real spacer, introduce an error or reject a genuine alternative.

* `short125` combines Context, Rapid 3 and 7.17 through 125 bases. Above 125 bases it skips 7.17 and uses the Rapid recovery table. This is a fixed choice based on the observed length of the entire library. No simulated depth is provided to the caller.
* `recovery-joint` uses all three sources at every supported length. This is useful for comparisons where missing a rare spacer is costly.
* The command preserves parent decisions and writes rejected recovery candidates separately. The original 7.12 policy names keep their meanings.

## Matched performance

The study used 160 positive simulated libraries with 36,800 planted spacer identities across 16 source blocks. Each block contributed two depths at five lengths, so views of one block share evidence. Each distinct spacer counts once per library in either orientation. Exact F1 is twice the correct count divided by the combined reported and planted counts. Rounding is applied after pooling.

| Method | Correct | False calls | Missed | Exact F1 | Rare hits of 3,840 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7.18 `short125` | 23,547 | 4,080 | 13,253 | **73.10%** | 1,358 |
| 7.18 `recovery-joint` | 23,636 | 4,339 | 13,164 | 72.98% | 1,361 |
| Context | 22,087 | 3,078 | 14,713 | 71.29% | 1,260 |
| Rapid 3 | 18,728 | 3,907 | 18,072 | 63.02% | 1,176 |
| 7.17 | 17,842 | 4,180 | 18,958 | 60.66% | 811 |
| 7.12 | 11,512 | 5,024 | 25,288 | 43.17% | 450 |
| Earlier 6.1 | 11,513 | 10,941 | 25,287 | 38.86% | 603 |
| 5.9b | 4,474 | 3,157 | 32,326 | 20.14% | 169 |
| CRASS 1.0.1 | 10,243 | 4,492 | 26,557 | 39.75% | 409 |

The new length rule gained 29.93 F1 points over 7.12 (paired 95% interval +26.26 to +33.71), 10.08 over Rapid 3 (+8.12 to +12.42) and 33.35 over CRASS (+30.78 to +36.30). It led each of those methods in all 16 blocks. Estimates use 10,000 paired resamples of the source blocks. On 16 separate nuisance-only files the rule reported no spacers. It did not call any of 768 deliberately removed alternatives on 32 additional controls, although those files had 690 other false calls.

## Speed and trade-offs

In the original timing study, the length rule took 128.97 seconds versus 195.62 seconds for always using Joint recovery on 40 positive inputs from four blocks. The 34.07% saving applies to those original commands and that machine. The release wrapper adds package verification, optional gzip decoding and final exports. At 135 and 150 bases the original rule saved about 74% on each tested length.

Across all 160 inputs the length rule removed 259 errors and lost 89 genuine calls, including three rare hits, relative to always using Joint recovery. The F1 difference of +0.12 points was uncertain (95% interval −0.01 to +0.24). The rule recovered 63.99% of all planted spacers and 35.36% of rare spacers. Only the five lengths 100, 110, 125, 135 and 150 were in this comparison. The cutoff is an engineering choice.

## Limits

* An earlier 128-library test of Joint recovery gave 73.65% against 71.69% for Context. On previously examined assembly-based simulations, Joint recovery scored 68.54% at 110 bases and 73.19% at 150. Rapid 3 reached 73.77% at 150. Those assembly scores measure agreement with annotations. The input designs and reference definitions differ.
* On ten separate full-size mixtures, 5.9b reached 80.74% exact agreement and CRASS 76.98%. Rapid 3 reached 41.79% after reporting many unmatched combinations of fragments. The 7.17 stage stopped at a software limit on the first full-size library. There is no full-size result for either 7.18 recovery policy. Do not extrapolate the small-library gains to this scale.
* The evidence is from simulations. The software comparison cannot establish performance on natural metagenomes. Replaying a benchmark in a packaged release checks reproducibility on the same inputs.
