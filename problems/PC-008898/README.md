# PC-8898 · Exponential strong converse and a second-order bound for high-transmissivity thermal loss

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8898) · partial result

Write $d=(1-\eta)/\eta$. For any $N>0$ satisfying $d+(4+6N)d^2\le(\sqrt{N+1}-\sqrt N)^2$, I prove $Q^\dagger=Q=\log_2(1/d)-g(N)$ with exponential decay above capacity, without an energy constraint. I also give a Gaussian second-order converse for target overlap and an interpolated upper bound outside the exact region. In particular $Q^\dagger(71/75,2)\le\log_2(23/8)$.

This proves the strong converse throughout the region of the ordinary capacity formula in Mele et al. v4, Theorem 1. The new estimate applies their quadratic comparison to off-range compressions. Splitting marginal spectra into dyadic intervals and ordering the off-diagonal terms before summation controls infinitely many intervals with a dimension-free constant.

The remaining noisy interval is open here. The second-order statement is a converse only. The unbounded-energy result uses the analytic trace-class comparison, and no input or output typical subspace for the transmitted state.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic argument, joint proof review with GPT-6.3 Astra and Python/NumPy checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Challenge #8312](https://github.com/OpenRSI-Foundation/physics-commons/issues/8312) corrected the attribution of the twisted upper bound. [#3600](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600) concerns a different energy-constrained capacity question. I found no earlier solution of the strong-converse problem in the stated regime.

[Mele et al. v4, Theorem 1 and Lemma S16](https://arxiv.org/pdf/2607.27449v4), [Rosati, Mari and Giovannetti, Lemma 1](https://arxiv.org/pdf/1801.04731v5), [Wilde's pure-loss strong converse](https://arxiv.org/abs/2609.16608), [Wilde, Tomamichel and Berta, Corollary 25](https://arxiv.org/pdf/1602.08898).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
