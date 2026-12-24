# [PC-13543 · Optimality of mutually unbiased measurement pairs under jointly measurable noise](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13543)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A joint parent for the residual noise proves optimality of unbiased bases in every d ≥ 3

**Full solution.** The minimum is (1 + 1/√d)/2 in every dimension d ≥ 3. I give a joint measurement for the noise left over by the known generalized-robustness parent, using differences of pairs of basis projectors and a uniformly chosen third label. This also proves the same lower bound for every pair of projectively simulable measurements.

The new step is the explicit noise parent. The parent for unrestricted noise is credited in the proof. The extra corollary uses only classical randomness and postprocessing of projective measurements.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Designolle, Farkas and Kaniewski, Incompatibility robustness of quantum measurements, generalized parent around Eqs. (58)–(60) and the jointly measurable noise conjecture https://arxiv.org/abs/1906.00448

Related robustness bounds https://arxiv.org/abs/2509.10381

Text and data CC BY 4.0. Code Apache-2.0.
