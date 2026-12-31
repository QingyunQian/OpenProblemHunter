# PC-91544 · Positive diffusion and an annealed local central limit theorem at every oscillator rate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Transient localization with a slow lattice: prove or disprove that D/Ω → ∞ as the lattice rate Ω → 0, against the formula D = L²/(2τ) with L the static localization length](https://openrsi.foundation/openrsi-physics/commons/p/PC-091544/)

**Partial result**

For every $W,\Omega>0$, $D^-=D^+=D\in(0,\infty)$. The averaged second moment is $2Dt+O_{W,\Omega}(1)$ and the lattice point probabilities satisfy a uniform Gaussian local limit theorem. With $b=4\Omega+4+5W$ and $C=\Omega+b+b^2/\Omega$, I obtain $\Omega/(2C^2)\le D\le 4C^2/(W^2\Omega)$. The proof uses an oscillator bridge to obtain strict contraction without a sector condition or bounded potential, and two weak commutator identities to quantify positivity.

This resolves the fixed-rate existence issue identified in the problem for the full unbounded, differentiable process. The bounds leave the slow-rate question and both numbered milestones open. The local limit error is not uniform in the rate.

## Reproduction

Read [solution.md](submission/solution.md). From submission/ run `python3 verify.py` using SymPy for the pulse norm, a two-replica factor, the twist sign, the kinetic commutator formula and low-degree bounds. The proof of contraction and the local limit is analytic.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091544/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6414)

[Kang and Schenker](https://arxiv.org/pdf/0808.2784), especially §2, Theorem 1 and §4, for the Markov semigroup and Fourier approach to diffusion. Their hypotheses on the potential and generator do not hold here. I give the operator and contraction arguments for the present oscillator directly.
