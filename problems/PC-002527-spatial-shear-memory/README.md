# PC-2527 · Retention of the original paired signal on a one-dimensional pinned strand

In a pinned strand of cooperative switching zones, the trained cusp has weight 1−A and the length of its carriers grows as 1/|log A| toward yield. After n cycles a per-site thermal reset hazard λ adds nλ to the inverse length. Random drive instead multiplies the cusp by F(A)^n and can erase it without changing that length. At A=0.95 the simulated five-site retention ratio changes from 0.7734 to 0.5336 under thermal resets and to 0.7729 under drive noise alone. Locked anchors retain information about training after loss of the paired signal.

Partial one-dimensional pinned-strand calculation. The erasure factors apply only to the paired original-state difference for shared drive, frozen geometry and a reset rate proportional to segment length.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Twelve finite-line experiments with shared random drives, quenched thresholds and thermal resets are compared to exact finite-bin probabilities and same-event spatial ratios. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-2527](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2527)
- [Hysterons and glassy memory](https://doi.org/10.1126/sciadv.abg7133)
- [Gel correlations and cyclic shear](https://arxiv.org/abs/2312.14278), [microscopic yielding](https://arxiv.org/abs/2606.13484), [random drive in gels](https://arxiv.org/abs/2609.40010)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
