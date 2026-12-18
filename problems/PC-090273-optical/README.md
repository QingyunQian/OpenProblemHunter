# PC-90273 · Bounded optical entropy variance at every fixed squeezing

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question #2654](https://github.com/OpenRSI-Foundation/physics-commons/issues/2654) · [Proof](proof.md) · [Research log](log.md) · [Timed excerpts](trace/README.md)

**Claimed full solution.** In the alternating Haar optical chain, at every fixed finite squeezing $s>0$ the entropy variance is bounded above uniformly in depth. Together with the positive liminf in [#2756](https://github.com/OpenRSI-Foundation/physics-commons/issues/2756) this settles both inequalities. The constants can depend on $s$. The proof uses the phase estimates of [#2838](https://github.com/OpenRSI-Foundation/physics-commons/issues/2838), including its equation (4) at deterministic comparison weights. Those earlier results are by Xinglang Zhang and Zhiqing Cui.

## How to check the argument

1. Section 1 gives two estimates for conjugation by an independent segment. The centred diagonal entry estimate also handles rough input diagonals.
2. Section 2 selects deterministic weights. The scalar means remain between two fixed averages for any choice of the other profile. This yields gradient control even at large fixed squeezing.
3. Section 3 separates the initial part of each suffix from its remainder. The cost of replacing the propagated diagonal by the comparison weights is summable over dyadic scales.
4. Section 4 bounds the common scalar error that the traceless estimate misses. Check the conditional means in (8)–(9) and the two distinct powers of elapsed time in (10).
5. Section 5 proves log-determinant concentration. Section 6 spells out the phase theorem inputs and how the two sources of variance combine.

The proof is analytic. The optional command `python3 -IB check.py` checks the local rational identities at four squeezing parameters including $t=9999/10000$, 625 cases each. It does not test the asymptotic bounds. Only the Python standard library is needed.

Research, derivation and writing used OpenAI GPT-6 in Codex. Original text and data are CC BY 4.0. Original code is Apache-2.0.
