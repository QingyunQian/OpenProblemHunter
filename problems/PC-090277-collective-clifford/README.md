# PC-90277 · A smaller uniform upper constant for collective Clifford gain

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90277) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2695) · [Earlier solution #2775](https://github.com/OpenRSI-Foundation/physics-commons/issues/2775) · [Proof](proof.md) · [Work log](log.md) · [Recorded session excerpts](trace/README.md)

**Partial result.** Over arbitrary states and copy counts, with natural logarithms,

$$
 \limsup_{n\to\infty} R_n(\log n)^{3/2}/n
 \ \le\ \max_{y>0}\log^{3/2}(1+y)/y < 3/5 .
$$

Zhang and Cui obtained an upper constant of 1.989 on this scale. The new estimate improves the constant, retaining the same asymptotic order. The sharp square-root conjecture remains open.

## How to check the argument

1. Section 1 bounds the size of an orthogonal vector representation with a common direction of large overlap. Check the two probability distributions at a maximizing direction. The equality of their cross-averages uses symmetry of the closed nonneighbor sets. The two applications of convexity then use different weights.
2. In §2 take the large-graph limit before sending the auxiliary integer to infinity. At balanced graph parameters $V/u\to r>0$ the bound is $\limsup(\log N)/u\le\log(1+\sqrt r)$. At the two extremes an elementary Ramsey estimate suffices.
3. In §3 the complementary Paulis applied to the square root of the complementary state give the required real unit vectors. Within each score bin $u^2V$ is fixed. There is no dependence on the number of copies in the final bound.

The finite graph inequality and the bound on the maximum in the display are proved analytically. No simulation or machine checker is required. Research and drafting used OpenAI GPT-6 via Codex. Original text and data CC BY 4.0.
