# [Challenge] PC-294: Two December preprints give conditional exponential bounds at fixed Euclidean error

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [record for PC-294](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000294) separates the polynomial lower bound at fixed error, a conditional result based on decoding complexity, and a November exact-rank preprint. Its account of the November paper is accurate. It misses a distinct result for the **approximate** target. Two December preprints give explicit exponential lower bounds for every fixed $0<\delta<1$ under stated planar tensor hypotheses.

Please add a dated conditional entry for the approximate regime, naming the required external results. Keep the request for unconditional verification and sharp asymptotic rates. This report concerns coverage of public work, with no claim of an independent proof, peer review or a resolution of the full problem.

## Evidence and references

* Baseline in the card — Y. Liu and H. Zhou, [November preprint, v1 posted 26 Nov 2026](https://hexagonmath.org/2611.01073v1), [p. 1](https://hexagonmath.org/pdf/2611.01073v1), concerns exact decompositions. A lower bound on exact rank alone does not imply one for fixed positive error.
* Y. Lu and X. Ding, [13 Dec 2026, v1](https://hexagonmath.org/2612.01599v1), [p. 1, Theorem 1.1, Eq. (1.2)](https://hexagonmath.org/pdf/2612.01599v1), assume the planar spectral properties and correlation inequality in External input 2.1. For $n\ge1$ and $0\le\delta<1$ they give $\chi_\delta(T^{\otimes n})\ge (1-\delta^2)2^{561n/162500}$. Their definition minimizes over vectors in the Euclidean ball and allows complex coefficients.
* Y. Liu and H. Zhou, [13 Dec 2026, v1](https://hexagonmath.org/2612.01733v1), [p. 2, Theorem 1](https://hexagonmath.org/pdf/2612.01733v1#page=2), under their Theorem A, obtain $(1-\delta^2)2^{n/384}$ as a lower bound in the same regime. Both rely on results in *Arithmetic tensor geometry*. The shared dependency is material.

**Check against the card's conventions.** For $|T\rangle=(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt{2}$, the Clifford $U=(I-iX)/\sqrt{2}$ gives $U|T\rangle=e^{-i\pi/8}|H\rangle$ with $|H\rangle=(\cos(\pi/8),\sin(\pi/8))^T$. Applying $U^{\otimes n}$ and cancelling the global phase preserves the Euclidean ball and stabilizer rank in both directions. Hence the same bounds hold for the card's state. For fixed $\delta<1$, the prefactor is a positive constant independent of $n$. No error shrinking with $n$ is needed.

[Reviewed catalogue revision](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the source checks, calculation and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
