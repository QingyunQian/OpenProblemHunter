# [Challenge] PC-248: Update the low-noise capacity formula and the reported positivity bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [PC-248 record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000248) gives a small-noise expansion and describes the lower end of the positivity bracket as near 0.205–0.206. Two December preprints address different parts of this record using the card’s total Pauli-error probability $p$.

Please add a dated preprint entry for the **exact low-noise formula** and a separate entry for the **reported positive-capacity witness at 0.22139222**. Retain the project’s existing checker-certified results under their own verification status. Leave the exact threshold and the capacity outside established intervals open. This is a literature correction, independent of the sparse-input checker report in #1946.

## Evidence and references

1. H. Mao and K. Fang, [arXiv:2612.20522v2, 16 Dec 2026](https://arxiv.org/abs/2612.20522). [§1.2, Eqs. (6), (9) and Corollary 1.3, Eq. (10)](https://arxiv.org/pdf/2612.20522#page=3) give, at $d=2$, $Q=1-h_{\rm bin}(p)-p\log_2 3$ throughout $0\le p\le p_H(2)$ with $p_H(2)=0.04317166\ldots$. The three nonidentity Weyl operators each have probability $p/3$. This is equality on an interval. I use the explicit corollary, leaving aside the larger interval discussed without details in Remark 6.2.
2. D. Goel, [Hexagon 2612.01781v1, 13 Dec 2026](https://hexagonmath.org/2612.01781v1). The [quadratic criterion, §2, Eq. (2)](https://hexagonmath.org/pdf/2612.01781v1#page=4) and [three-use example, §6, pp. 20–21](https://hexagonmath.org/pdf/2612.01781v1#page=20) give a claimed positivity bound at $p=11069611/50000000$. Here the Bloch contraction is $1-4p/3$.

**Independent arithmetic check.** I applied the channel to computational-basis matrix units without the paper’s symmetry reduction. For the two published unnormalized vectors $u,v$, set $A=D_p^{\otimes3}(uu^\dagger)$ and $C=D_p^{\otimes3}(vu^\dagger)$. Solving $AW+WA=C$ over the rationals gives

$$
\frac{\mathrm{Tr}(C^\dagger W)}{\|v\|^2}-\frac12
=2.576179038024\ldots\times10^{-9}>0.
$$

The factor from normalizing $u$ cancels. [Exact 64-variable replay](replay.py) checks the rational interval on p. 21. This verifies the scalar witness only. Its capacity interpretation relies on the preprint’s theorem. I have not independently proved either paper's general results.

[Reviewed PC-248 catalogue entry in the 17 Dec snapshot](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
