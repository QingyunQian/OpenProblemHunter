# PC-4655 · Joint consistency tests for a three-term integrated memory reconstruction

**Partial result.** An algebraic consistency and uncertainty test only. No claim of measured cancellation, independently obtained raw integrals, or glass scaling survives.

The reviewer identified inconsistency in the old WCA inputs. The third term shares the same memory parameter. The prior data directory is historical and excluded from this result.

## Algebra at fixed nonzero wavevector

Assume equal free diffusivity, orthonormal species coordinates, a symmetric positive invertible static matrix $S$, and integrable relaxation and memory. Let $q=D_0 k^2$ and $K$ be the integrated irreducible memory. In the matrix GLE
$\dot F+qS^{-1}F+K(t)*\dot F=0$,
integration with $F(0)=S,F(\infty)=0$ gives $q\int F=S(I+K)S$. This order of factors matters.

In the archived reconstruction put $A=I-S$. The assigned terms are
$$
 I_1=A^2+SKS,\quad I_2=-2A^2+AKS+SKA,\quad I_3=A^2+AKA .
$$
Their sum is $(S+A)K(S+A)=K$ for **every** fitted matrix. The number-number entry of the pure $K_{cc}$ contribution has coefficients $S_{nc}^2(1,-2,1)$, even with arbitrarily poor concentration estimates. This proves only a property of the reconstruction. In particular an error in the unreported concentration tail can change the separate terms without changing their sum.

## Exact joint correction test

With one component let $A=1-S$, $u=A^2(1,-2,1)$ and $w=(S^2,2AS,A^2)$. Under the stated identities the corrected data must be $u+wK$. In particular $I_3=A^2(1+K)$; for $A\ne0$ it fixes $K$ once $S$ is fixed. For any prescribed value $K_0$ the required absolute correction to a raw triplet $x$ is exactly
$$
L(K_0)=\sum_i |x_i-u_i-w_iK_0|\ \ge\ |\sum_i x_i-K_0|.
$$
The sum-only budget misses discrepancies that cancel between entries. For example a perturbation $(t,-t,0)$ to an exact triplet leaves the sum unchanged while costing $2|t|$ to restore at that memory. A fraction requires division by $\sum|x_i|>0$.

If memory is estimated from the same data, minimize $L(K)$. Terms with $w_i=0$ have constant cost. The rest are absolute deviations from $(x_i-u_i)/w_i$ with weights $|w_i|$. The left and right derivatives enclose zero exactly when the weights strictly on either side are each at most half the total. Thus a weighted median is optimal, clipped to $[0,\infty)$ if nonnegativity is imposed. This works even at $S=1$ and for negative $2AS$. It assumes noiseless S. Estimation uncertainty in S needs an additional joint uncertainty model.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004655/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13625#issuecomment-8233321311) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/soft-matter/PC-004655-brownian-mct-small-k-cancellation) · [Sources and checks](README.md)
