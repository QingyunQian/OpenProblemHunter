# PC-14812 · A finite-copy Schmidt-rank-two bound for the partially transposed Choi state of the four-dimensional channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14812) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** [Zhen Wu, *A Generalized PPT Criterion for Zero Quantum Capacity*, Theorem 3, Eq. (10)](https://arxiv.org/pdf/2612.32229v1#page=8) proves $Q(\mathcal M_p)=0$ for **every fixed** $0<p\le 1/12000$. This settles the unassisted capacity question for the full stated interval. The distinct finite-copy question here is when every partially transposed Choi power through $N$ copies is nonnegative on all Schmidt-rank-at-most-two vectors across the reference–output cut. We give a sufficient interval for this test. No new zero-capacity theorem is claimed.

For the normalized Choi state $\xi_p$ let $A=1/180000$, $R=1/4$ and $b_n=(3/8)^{\lfloor n/2\rfloor}2^{-(n\bmod 2)}$. For every $1\le n\le N$ and every unit vector $v$ of Schmidt rank at most two, $\langle v|(\xi_p^\Gamma)^{\otimes n}|v\rangle\ge A^n b_n-(p/29)R^{n-1}(1-b_n)$. These expectations are nonnegative simultaneously if $0<p\le\min\{1/12000,29A(A/R)^{N-1}b_N/(1-b_N)\}$. The block inequality in Section 1 combines the known sharp two-copy margin with the one-copy margin to give base $\sqrt{3/8}$.

The vector test concerns the partial transpose of the Choi state itself. Wu uses a generalized PPT certificate with an auxiliary operator. I do not infer the vector test at arbitrary block length from the capacity result. Section 3 gives the one-way implication to coherent information for the tested blocks.

[Dür, Cirac, Lewenstein and Bruß, Sec. III.3](https://arxiv.org/pdf/quant-ph/9910022) give the d = 3 case. [Watrous, proof of Lemma 2](https://arxiv.org/pdf/quant-ph/0312123) states (1−2/d)^n for d ≥ 3 and even n and uses spectral perturbation. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9556#issuecomment-8110648446).

## Reproduction

The proof is analytic. Run `python3 -B check_interval.py` to reproduce the [arithmetic checks](interval.txt). See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Original channel and finite-horizon results](https://arxiv.org/abs/2612.02372), Supplement S7, Lemma S8 and Theorems S12–S13. Standard isotropic twirling and the reduction map.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9556#issuecomment-8110648446) · [Revised argument](proof.md)


[Zhen Wu, *A Generalized PPT Criterion for Zero Quantum Capacity*, Theorem 3, Eq. (10)](https://arxiv.org/pdf/2612.32229v1#page=8). [Second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9556#issuecomment-8152785591).
