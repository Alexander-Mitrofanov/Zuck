# Zuck 7.12 release notes

**Public research release · Linux x86-64 · default policy `joint`**

Zuck 7.12 adds a final check for likely sequence errors in individual spacers. The distribution packages the complete path from FASTQs through the standalone ML model to the 7.12 result. All prediction algorithms, thresholds and model weights match the benchmarked research components. This release adds a unified command, integrity checks, stage logs and a completion record.

[Installation, examples and output guide](README.md)

## New in 7.12

- **Checks spacers even when no alternative was reported.** Earlier reconciliation evaluated competing variants. The new pass revisits singly supported sequences with an identifiable repeat owner and considers complete and partial read evidence.
- **Corrects up to two substitutions per accepted spacer.** Read pairs are grouped by their sequence fingerprints so repeated copies of the same pair cannot vote independently. Accepted changes require evidence at distinct read positions. Conflicts, ties, recurrent minority support, incompatible repeat context and ownership collisions can block an edit.
- **Retains the 7.11 repeat inventory.** Corrections update the spacer links. The output preserves displaced spacer sequences, a mapping from original to accepted sequence and the evidence behind decisions.
- **Offers four policies from the same evidence.** The policy affects the final step only. It can be changed without repeating upstream discovery.
- **Runs from a single offline package.** The launcher includes all seven verified component packages. It checks the package, pairs and final exports and refuses to overwrite an existing destination.

## Choosing a policy

| Policy | Evidence allowed in addition to earlier rows |
| --- | --- |
| `replicated` | Requires two complete, repeat-anchored replacement observations with distinct paired fingerprints and distinct starts. Use for conservative review. |
| `phase` | Allows one complete anchored replacement plus independent anchored confirmation spanning the changed sites. |
| `observed` | Also permits a fully observed replacement when proposals converge or the destination already exists, subject to the vote thresholds. |
| **`joint`** | Also permits supported consensus changes without a complete replacement observation. This is the default and gave the best overall spacer score in the comparison. |

The full pipeline includes coverage-aware discovery, repeat-family evidence, quality and periodicity checks, linkage, paired-read recovery, the standalone ML screen, repeat-boundary refinement and competition checks. These are inherited capabilities. The new correction step is deterministic. The optional retrospective boundary review and the 7.13 experiment are outside the default pipeline.

## Evidence for choosing 7.12

The all-version study compared 32 historical or default Zuck configurations, 16 optional views and CRASS 1.0.1 with `-r`. It used 3,495,941 simulated read pairs across ten new communities from 20 archived genomes. Each community had ordinary 1×, 3× and 6× libraries and matched 3× and 6× libraries with 1% added substitutions. The ranking gave equal weight to nine positive communities, exact and tolerant spacer F1, and ordinary and added-error conditions. It averaged depths within each condition.

| Method | Weighted F1 | Exact FP | Exact recall | Exact F1 | Tolerant FP | Tolerant recall | Tolerant F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7.11 | 76.67% | 1,090 | 73.33% | 74.07% | 814 | 79.57% | 80.38% |
| 7.12 replicated | 76.82% | 1,077 | 73.62% | 74.37% | 814 | 79.57% | 80.38% |
| **7.12 joint** | **77.24%** | **1,037** | **74.37%** | **75.18%** | **807** | **79.57%** | **80.44%** |
| 7.13 | 76.67% | 1,090 | 73.33% | 74.07% | 814 | 79.57% | 80.38% |
| CRASS | 61.66% | 1,586 | 51.22% | 54.75% | 851 | 67.85% | 72.53% |

Only the first numeric column is community-weighted. Other columns pool calls across the 50 libraries against 4,420 agreed spacer instances. The primary panel uses exact shared spacers from unambiguous overlapping CRISPRidentify Bona-fide and CRISPRCasFinder evidence-level-4 arrays with identical canonical repeat consensus. Tolerant matching requires at least 90% length ratio and 90% ungapped identity across the shorter sequence, with one-to-one assignment on either strand.

Compared with 7.11, joint gained 46 exact spacer matches and 44 verified repeat–spacer links on this panel. Tolerant FP decreased by seven. The main gain was exact recovery. The 7.13 boundary pass made no changes on this panel. CRASS had fewer tolerant FP at 1× and both 3× settings.

## Limitations and upgrade guidance

**Joint can replace a genuine rare variant.** No prior matched 7.11 reference identities were lost in this all-version comparison. An earlier independent study recorded one lost exact identity at 6× under added errors in w07, failing that study's zero-loss requirement. The replicated option retained that case. Neither policy guarantees retention on unseen data. Joint can reconstruct a sequence never observed in full. Read fingerprints are proxies for distinct fragments.

The results come from selected simulated communities. A reported FP means a call was unmatched against the chosen reference. Of the 807 tolerant FP for joint, 707 were supported by one high-confidence genomic annotation track and had both repeat flanks in the source. When scored against the union of high-confidence calls, the unmatched count was 68 for 7.12 and 109 for CRASS. The two panels answer different questions.

Use a separate output directory. Retain the 7.11 result and review exports when minor alleles matter. This public research release runs offline. The hosted web service is versioned separately.
