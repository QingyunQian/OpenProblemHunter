# PC-8890 · Sharp low-dose Bayes risk for adaptive lossy phase estimation with a uniform prior

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For each fixed $0<\eta<1$ both optimal wrapped risks equal $\pi^2/3-4\sqrt{D\sum_{k\ge1}\eta^k/(k^4 c_k)}+O_\eta(D)$ as $D\downarrow0$, where $c_k=(1-\eta^k)/(1-\eta)$. A single particle reaches the sharp coefficient and the possible finite-dose advantage is bounded by an explicit linear remainder.

The single-particle class permits a finite coherent reference network routing the particle through selected pass counts. The existence of a strict advantage at some finite budget remains open.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The code checks the optimal finite-cutoff coefficient identities and dose using rational arithmetic. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-8890](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8890)
- [Optimal Dose-Limited Phase Estimation without Entanglement](https://arxiv.org/abs/2203.10137)
- [Dose-efficient Quantum Phase Estimation in Lossy Optical Interferometry](https://arxiv.org/abs/2606.14254)
- [Fundamental and operational limitations of Fisher-information-based quantum metrology](https://arxiv.org/abs/2603.08306)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
