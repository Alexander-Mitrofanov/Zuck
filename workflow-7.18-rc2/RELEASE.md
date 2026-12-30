# Zuck 7.18-rc2

This Linux candidate changes the execution of the two opt-in recovery policies. The default 7.12 workflow, recovery table, native programs, trained models, scoring rules and switch at 125 bases are unchanged. The earlier accuracy limitations remain. No improvement in detection accuracy is claimed.

## What changes during a run?

* The two consumers of the discovery stage use one result. Input order, decoded contents, configuration and evidence are checked during the same invocation. There is no persistent cache.
* Both parent programs still run sequentially on Joint unless you request `--overlap-stages`. The option starts independent commands for the same input. It applies to `--policy short125` and `--policy recovery-joint`. It has no effect on scheduling when Rapid is selected alone.
* Output paths and the `z718_` FASTA identifiers stay the same. The selector records the requested and actual schedule and the elapsed interval for the parent commands. The second consumer's discovery time includes checking the reused result. Never add concurrent durations to infer total time.
* Use `--verify-result` with the package that produced the output. The top-level completion record identifies this version and manifest. Verification checks the selected result. It cannot establish biological correctness.

## Operating limits

Use this candidate on small, paired libraries with one read length between 100 and 150. Use the 7.12 default when recovery is inappropriate. The optional switch has missed full-length spacers at low coverage and rare variants on some simulations. Input order can affect results. The 7.17 component hit a software limit on the first full-size library in an earlier simulation. Neither recovery policy has validated full-size performance. The launcher imposes no aggregate memory or scratch limit.

Overlap may increase simultaneous resource demand. The embedded 7.12 workflow sets a four-thread OpenMP limit for its own child programs. Budget for all concurrent processes, including decoded inputs and scratch. The launcher inherits its process group. For cancellation, use a dedicated scheduler allocation or a process group that contains only the job. Signalling a shared group could interrupt unrelated work. A signal to the launcher alone can leave the selector running through both stages. The launcher waits for it and withholds its completion record. A hard deadline should cover the entire group. If either parent fails, the other may finish before the error is reported. Use a fresh directory after any failure. A stage log or an inner record cannot establish successful completion. Check the command's exit status and the final top-level `run.json`.

The [user guide](README.md) lists inputs, output files, verification instructions and prerequisites. This is a release candidate. Performance comparisons on simulated inputs do not establish the speed, peak memory or accuracy of a full field sample.
