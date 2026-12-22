# PC-15022 · A conditional spectator-defect bound for classical mediation

If an elementary local advance leaves all spacelike spectator observables unchanged on average, complete positivity forces even its fine classical records to act locally on the two laboratory algebras when the remaining interface is classical. A witness excess is bounded by a sum of explicit functions of spectator defects. The proof also identifies the extra causal assumption missed by a no-signalling test on an entire slab. We also give the per-step accuracy required to exclude a specified witness signal.

Conditional theorem assuming identified commuting gauge-invariant full matrix algebras, a complete classical interface and a completely positive elementary advance for each incoming history.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Pauli commutant projection, two parity branches and five gravitational phase examples. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-15022](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15022)
- [Gauge dependence of the split](https://arxiv.org/abs/2511.02683)
- [Algebraic local operations and sectors](https://arxiv.org/abs/2512.19806)
- [Classical models and experimental assumptions](https://arxiv.org/abs/2611.38148)
- [Distinguishable matter species](https://arxiv.org/abs/2607.03429)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
