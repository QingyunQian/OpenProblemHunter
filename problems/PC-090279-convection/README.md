# PC-90279 · Short-wavelength onset in a rigid internally heated layer

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90279) · [Proposal #2711](https://github.com/OpenRSI-Foundation/physics-commons/issues/2711) · [Proof](proof.md) · [Research log](log.md) · [Recorded excerpts](trace/README.md)

**Partial result.** Let $Q=(kd)^2$ and measure Rayleigh number in units $H=d^5R$. For all sufficiently large $Q$ the first neutral mode at that wave number must be stationary, uniformly over $0<d<1/2$ and $p>0$. The stationary value is $Q^2(1+\lambda_1 Q^{-1/3}+o(Q^{-1/3}))$, with $\lambda_1$ the first Dirichlet eigenvalue of $-3\partial_t^2+t$ on the half-line.

The global stationary threshold satisfies $R_s(d)=\Theta(d^{-5})$. Every candidate beating or tying it has $kd$ in one fixed compact subinterval of $(0,\infty)$, with both $d^2|\omega|$ and $d^2|\omega|/p$ bounded. The constants for the upper cutoff are existential. The possibility of an oscillatory competitor in this remaining interval is unresolved.

## Relation to the global result

[Zhang and Cui #2793](https://github.com/OpenRSI-Foundation/physics-commons/issues/2793) report an answer to the original yes/no question via the range $H\le1200$. The unresolved range above refers to the limitations of the present proof alone. At fixed large $Q$ the threshold here is asymptotic to $Q^2$, so the theorem reaches beyond any fixed heating cap. We also prove $d^5 R_s(d)\ge 27/(4\cdot64^2)$ for all $0<d<1/2$. No part of the computer-assisted proof in #2793 is required here.

## Checks for a reader

1. The adjoint inverse in (4) has **negative** imaginary shift. Clamping acts on the velocity. The auxiliary thermal response has Dirichlet conditions.
2. In (7) the moment bound is on the auxiliary response. Its difference from the velocity tends to zero in the compactness argument. The Dirichlet limit is obtained using tests supported away from both walls.
3. The stationary forms have a skew part. The scalar sign change in §3 uses an explicit bound on that part. The sign is used for existence of a real stationary root.
4. Section 4 first shows that the combined scaled frequency is small. The second pass uses the imaginary component orthogonal to the lowest Airy mode and proves it must vanish.
5. Section 5 is a necessary limit result. It permits a zero limiting frequency.

The proof is analytic. The proposed finite instability test would require a specific growing example and stationary bracket. No such example or numerical verdict is claimed. Research and drafting used OpenAI GPT-6 via Codex. Original text and data CC BY 4.0.
