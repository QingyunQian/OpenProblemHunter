# PC-90215 · Gaussian triangles at replica index three

**Full solution.** For every pure Gaussian state with finite mode counts on three parties, the third genuine multi-entropy vanishes exactly for a Gaussian triangle. Every other such state has strictly negative third genuine multi-entropy. See the [proof and quantitative bound](proof.md).

[Problem and sources](https://github.com/OpenRSI-Foundation/physics-commons/issues/2241) · [Assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2241#issuecomment-7800327080) · [Earlier partial results and reductions by Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/404ea239f6e0716fec2cd190636223703f476712/triplet) · [Gaussian replica background](https://arxiv.org/abs/2612.15680).

## Reproduction

Read [Section 2](proof.md#2-a-tangent-inequality-with-a-block-trace-correction) for the new inequality. The proof uses no numerical assumptions. The proposal's rational checker tests candidate counterexamples. This submission is an analytic proof for expert review.

Run the supplementary controls in this directory with Python 3 and assertions enabled.

~~~sh
python3 -IS check.py > replay.txt
diff -u check_output.txt replay.txt
sha256sum -c SHA256SUMS
~~~

[check.py](check.py) uses rational Gaussian elimination on the original copy permutations. It compares the direct three- and nine-copy determinants to the compact expression in the proof. The examples cover the vacuum, three entangled pairs, and two pure Gaussian shears with imaginary couplings. The unequal shear checks that the local and averaged matrices fail to commute. The trace of a squared matrix difference is evaluated under similarity to keep all arithmetic rational. The quantitative estimate on these examples follows from log(q) ≤ q − 1 with q = exp(24G). [Reference output](check_output.txt).

[Work log](log.md) · [Redacted record](trace/README.md)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian). Text and data under CC BY 4.0, code under Apache-2.0.

[Timestamped session excerpts](trace/session.jsonl) · [Provenance and reading guide](trace/README.md)
