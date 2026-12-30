# PC-16207 · Marginalized waveform-bias bounds for correlated co-fitted sources

**Partial result.** Linearized, whitened fits with identifiable source parameters. I withdraw all requirements and rankings for actual waveform families, and the inferred sky-mode reversal penalty.

The review identified a missing cross-source term. Here I give the full projection, equality cases and a test with several correlated parameter blocks. No IMRPhenomXHM or SEOBNRv5HM waveform is used.

## Marginalization

Use real whitened coordinates, stacking channels and real and imaginary quadratures. After projecting out any common strong-source tangents, let \(r\) denote the remaining waveform error and \(J=[A,N]\) the target and all other weak-source tangent columns in this same subspace. Minimize \(\|r-Ax-Ny\|^2\). Define \(P=I-NN^+\), \(S=A^TPA\). Partial minimization over y gives \(\|P(r-Ax)\|^2\). If S is positive definite then
\[
x=S^{-1}A^TPr,\qquad
 x^TSx=\|\Pi_{\operatorname{ran}(PA)}Pr\|^2\le\|Pr\|^2,\qquad
 |w^Tx|\le\sqrt{w^TS^{-1}w}\,\|Pr\|.
\]
The last inequality is Cauchy–Schwarz in the S metric. It is attained for \(Pr\propto PA S^{-1}w\). Taking w to be a coordinate vector uses the diagonal of the full marginalized covariance. If S is singular, a component along its kernel is unidentifiable. For estimable contrasts orthogonal to the kernel the same proof uses a pseudoinverse.

This also specifies how to define a block overlap fraction. Divide the projected norm by \(\|Pr\|\) when nonzero and take zero otherwise. The original direct overlap with A suffices for all residuals if \(A^TN=0\), including the case of a single weak block. In the review example \(A=(1,0)^T,N=(0.8,0.6)^T,r=(0,1)^T\) the direct overlap is zero while the exact solution is \((-4/3,5/3)\). Here \(S=0.36\), so the target's bias in marginalized standard-deviation units is 0.8.

## Interpretation

The earlier analytic waveform and synthetic imr_mr deformations used scales 0.25, 0.30 and 0.32 tuned to resemble published residual levels. They cannot measure the actual difference between waveform approximants. A reflected mode outranks the main mode under a common Gaussian likelihood only if its optimized data residual norm is smaller. Suite 3C's larger residual fails that test. Its factor 14.2–14.7 is neither a reversal cost nor evidence for a zero-reversal requirement. Bias after a nonlinear mode switch lies outside this local theorem.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-016207/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14051#issuecomment-8208953127) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8db3a675a13493afbdde1e1923f79e4de01ccb52/problems/gravitation/PC-016207-lisa-mbhb-residual-contamination) · [Sources and checks](README.md)
