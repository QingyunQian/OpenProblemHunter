# PC-4655 · Identifiability and sharp error thresholds for small-wavevector Brownian memory cancellation

**Partial result.** An analytic identity, conditioning theorem and audit of stored summaries. I withdraw the claims of independent BD confirmation, measured asymptotic coefficients, quantitative MCT comparison and a causal explanation of Stokes–Einstein breakdown.

The review identified dependent inputs and conflicting inversions. This revision uses only the two named summary files as numerical inputs. Original correlators, their reduction scripts and sub-22 interpolation provenance are unavailable. No result requiring those inputs is retained.

## Algebra at fixed nonzero wavevector

Assume equal free diffusivity, orthonormal species coordinates, a symmetric positive invertible static matrix $S$, and integrable relaxation and memory. Let $q=D_0 k^2$ and $K$ be the integrated irreducible memory. In the matrix GLE
$\dot F+qS^{-1}F+K(t)*\dot F=0$,
integration with $F(0)=S,F(\infty)=0$ gives $q\int F=S(I+K)S$. This order of factors matters.

In the archived reconstruction put $A=I-S$. The assigned terms are
$$
 I_1=A^2+SKS,\quad I_2=-2A^2+AKS+SKA,\quad I_3=A^2+AKA .
$$
Their sum is $(S+A)K(S+A)=K$ for **every** fitted matrix. The number-number entry of the pure $K_{cc}$ contribution has coefficients $S_{nc}^2(1,-2,1)$, even with arbitrarily poor concentration estimates. This proves only a property of the reconstruction. In particular an error in the unreported concentration tail can change the separate terms without changing their sum. The lowest-shell ratios in [audit.txt](audit.txt) are nonmonotone. At $10^4T=6.4$ even the first four estimates of $K_{nn}/k^2$ vary from about 812 to 337. There is no plateau claim.

## An attainable uncertainty threshold

For independently integrated real numbers $x_i$ let $L=\sum |x_i|>0$, $s=\sum x_i$. Under a joint error budget $\sum|e_i|\le bL$, the exact possible sums form $[s-bL,s+bL]$. The inclusion follows by the triangle inequality and equality follows by placing the correction on one coordinate. Thus $|s|/L$ is exactly the relative budget at which a nonzero sign can first be lost. The least budget needed to agree with another determination $z$ is $|z-s|/L$. This statement assumes no other constraints on errors. For $b<1$ the corrected cancellation ratio is bounded below by $(|s|/L-b)_+/(1+b)$ and above by the smaller of one and $(|s|/L+b)/(1-b)$ by the reverse triangle inequality.

For the first WCA shell at $T=3$ the stored $L$ is 3.490716. Holding that denominator fixed gives the following diagnostic.

| estimator | sum | absolute sum divided by raw L | minimum correction budget |
|---|---:|---:|---:|
|raw|.040595|.011629|0|
|Volterra|.023045|.006602|.005028|
|GLE|.309491|.088661|.077032|

The spread is method sensitivity, not a statistical interval. With replicate runs the appropriate uncertainty of the raw sum would use all covariance entries, $\mathbf1^T\Sigma\mathbf1$ for covariance of the estimators. Means alone cannot determine this quantity. Two replicates offset by opposite vectors of arbitrary length give identical means. No statistical precision or direct comparison of independently measured binary terms is claimed. Neither the original simulation harness nor the scMCT tables enter this result.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004655/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13625#issuecomment-8204996474) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/78d93273c7a82d15318787b12f8978419fc8678a/problems/soft-matter/PC-004655-brownian-mct-small-k-cancellation) · [Sources and checks](README.md)
