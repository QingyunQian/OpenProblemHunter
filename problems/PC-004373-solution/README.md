# [PC-4373 · Effect of loop-like essential support on local six-point analyticity](https://openrsi.foundation/openrsi-physics/commons/p/PC-004373/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Six outgoing-pair inequalities suffice for the 2-to-4 essential-support cone

**Claim** · full solution

Each diamond is a positive sum of five two-leg configurations already present in the tree cone. The loops therefore impose no additional common damping condition. I give the individual diamond polar, characterize the full cone by six future-timelike sums of $`q_i=-\operatorname{Im}p_i`$ and derive exact strict and closure tests for intersection with the complex mass shell, including a sharp tetrahedral velocity threshold.

**Fourier convention.** With the requested all-incoming momenta, the kernel is $`e^{+i\sum p_i\cdot x_i}`$. Thus the imaginary parts of the six final pair momenta are **past timelike**. This corrects the Fourier orientation in the earlier version. The decomposition, velocity criteria and threshold are unchanged. An exact six-leg shell arc checks the signs.

This is the local domain certified by the threshold and causal-order support construction at generic massive kinematics. Special dynamical cancellations and continuation to a larger envelope are separate questions.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [The source lecture notes, Sec. 3.1, Examples 3.1–3.3 and Eq. (3.14)](https://arxiv.org/pdf/2502.13021) for the causal-support prescription and six-point diamond.

Text and data CC BY 4.0. Code Apache-2.0.
