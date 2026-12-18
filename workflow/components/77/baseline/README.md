# Zuck 7.6 research edition

In the verified Linux x86-64 distribution, use Python 3.11 or later. No additional fitting software is required.

```bash
sha256sum -c SHA256SUMS
python3 -B zuck76.py --input-files R1.fastq.gz R2.fastq.gz --output-folder result
```

Supply one or two ordered Phred+33 FASTQs, plain or gzip, and an empty or new folder. Use synchronized mates. See the embedded 7.5 instructions in `baseline/README.md`. Require a successful exit and `zuck76.json`. Check the recorded policy and resource limits.

* `competition.fasta` is the new selective view. It starts with `v75/strict.fasta`. Each withheld type points to a retained representative. No sequence is edited. Consult the accompanying release verdict before choosing this view.
* `competition.tsv` has one row for every 7.5 strict type, including every retained alternative. Look at decision, reason and parent. Blank fields mean a measurement was unavailable or unnecessary. Support fields count read hits, distinct fragment sequences or offsets. Parent site support uses the minimum across changed sites. Child support uses the maximum. The individual column is inherited from the earlier model.
* `spacers.fasta` preserves the full primary inventory. All earlier evidence and views remain in `v75/`, including the original strict inventory and unchanged arrays. Use the full output when rare variants matter.
* `zuck76.json` records the baseline, inputs, counts, checksums, active rule and any limitation. A limited scan abstains from additional filtering.

The competition screen considers direct, equal-length neighbors in unambiguously oriented members of the same repeat family. It looks for a uniquely supported alternative at each substitution. It can withhold a genuine singleton, including one observed with intact flanks. Distinct fragment sequences do not establish independent molecules. The published comparisons use simulated read mixtures and computational references. They cannot guarantee biological accuracy or preservation of recall on other data.

This is a research package. The 7.5 distribution, native software and associated terms remain inside `baseline/`.
