# [PC-7824 · A causal recursion for optimal photon counting and a counterexample for independent sources](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7824)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** A backward recursion on two-by-two mixer choices is necessary and sufficient for time-dependent entangled amplitudes. For two photons it becomes a real rank test over possible future times. The independent-source assertion as stated is false for a general lossless mixer. Identical nonlinear-phase inputs give a counterexample, even with nonzero amplitudes at every order.

The Fisher information uses the continuous dark-port convention of the stated examples. The proof identifies a counterexample to one purported known case and treats two explicitly specified emitter models. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Measurement setup and Appendix C, in particular equations (C15)–(C19) and (C32) https://arxiv.org/abs/2504.05111

Fixed-port adaptive local measurements https://arxiv.org/abs/1809.06017

Symmetry and real amplitudes https://arxiv.org/abs/2508.07150

Text and data CC BY 4.0. Code Apache-2.0.
