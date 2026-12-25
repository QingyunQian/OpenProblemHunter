# A transducer-invariant determination of complex acoustic Hall viscosity from four transmission matrices

An exact inversion and a sensitivity test for the proposed broadband determination. They separate anisotropy and attenuation without requiring circular eigenmodes. The actual material exponent requires new data.

Two path lengths at each field sign determine the complex Hall coefficient up to orientation by a similarity invariant, even with unknown frequency-dependent transducer matrices. I give a deterministic precision requirement for a slope test and a causal interpolation obstruction to identifying the exponent from a few points.

## Avoid fitting a rotation angle

Use propagation and field along $`c`$ at 4.5 K and field magnitude 12 T. Keep both complex transverse amplitudes. In the local shear model the dynamic moduli at reversed fields satisfy

```math
A_\pm=C_s\pm i\omega\eta J,\quad C_s^T=C_s,\quad J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
```

This is the even and odd decomposition under Onsager transpose symmetry in a matched domain state. The sign convention fixes the handedness of $`\eta`$. Allow complex symmetric attenuation and linear birefringence of any strength. For density $`\rho`$ the outgoing forward propagation matrix obeys $`K_\pm^2=\rho\omega^2 A_\pm^{-1}`$. This follows directly by substituting the two-component displacement into the shear wave equation. Require two propagating transverse degrees of freedom with no unresolved longitudinal conversion in the measured band.

Let gated single-pass transmissions be $`M_{\pm,j}=R e^{iK_\pm L_j} S`$ for $`j=1,2`$. Use two independent launch polarizations and two coherent receive channels. The unknown invertible $`R,S`$ may vary freely with frequency. Define

```math
Z_\pm=\frac1{i(L_2-L_1)}\log(M_{\pm,2}M_{\pm,1}^{-1}),\quad
Q=\frac{\rho\omega^2}{2}(Z_+^{-2}-Z_-^{-2}).
```

Then $`Z_\pm=R K_\pm R^{-1}`$ by functional calculus and $`Q=R(i\omega\eta J)R^{-1}`$. Therefore

```math
\eta^2=\operatorname{tr}(Q^2)/(2\omega^2).
```

No alignment of eigenvectors between fields is required. Attenuation enters the same complex logarithm as propagation. Take the square root continuously with one handedness calibration. If that is unavailable the modulus is already determined. Test $`\operatorname{tr}Q=0`$ and equality of the field-even reconstructed eigenvalue invariants under changing the length pair.

For an unambiguous principal logarithm choose the length difference such that the real propagation phases of both modes differ by less than pi from zero across that difference. Otherwise unwrap from low frequency with independently bounded slowness and fine steps, checking against a third length. A common launch and receiver with calibrated changes of path is needed. Rebonding unmatched samples or taking an echo ratio with unknown reflection matrices does not in general satisfy the factorization. Time-gate reflections or de-embed them before forming the products. Small singular values of a measured transmission flag unstable inversions.

## A quantitative decision test

Set $`q=\omega^{-1}\sqrt{|\operatorname{tr}(Q^2)/2|}`$ for the magnitude, or use the calibrated dispersive part if the power-law claim is for the real component. For an additive matrix error $`E`$ the absolute error in the complex squared coefficient is at most

```math
(2\|Q\|_F\|E\|_F+\|E\|_F^2)/(2\omega^2)
```

by trace Cauchy-Schwarz. Propagate calibration intervals through the inversion, including branch checks. For positive endpoint estimates with relative error bounded by $`e`$ the sign of the log slope is decisive if its magnitude exceeds

```math
\log[(1+e)/(1-e)]/\log(f_2/f_1).
```

At five percent uncertainty this tolerance is 0.189 on 1 to 1.7 GHz and 0.0435 over a decade. A suggested test uses 0.4 to 4 GHz and several interior points to check curvature. A nonzero secant need not be a single scaling exponent. A tilted-field result is not a second frequency window of the same response.

## Why a microscopic assumption is needed for extrapolation

For finitely many frequencies $`\omega_j`$ and positive $`\Lambda`$, add to a candidate coefficient

```math
\delta\eta(z)=a\prod_j(1-z^2/\omega_j^2)/(1-iz/\Lambda)^{2m+4},
```

where $`m`$ is the sample count. This is causal for the stated Fourier convention, satisfies real-time conjugation for real $`a`$, and vanishes at every sampled frequency. It changes the response elsewhere. On any compact positive-frequency interval with a strictly dissipative baseline, sufficiently small perturbations preserve the dissipation margin. Thus even exact discrete values need not select a global exponent. A regular gapped response with nonzero static Hall viscosity has asymptotic real-part exponent zero by even analyticity, which alone does not determine the GHz slope.

## Context and sources

I use the acoustic geometry of arXiv:2510.06443 and the warning in arXiv:2610.17010 about elliptic eigenmodes. My contribution is the two-length invariant, a branch and calibration protocol, and a finite-band identifiability test. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6026) · [arXiv 2510.06443](https://arxiv.org/abs/2510.06443) · [arXiv 2610.17010](https://arxiv.org/abs/2610.17010)
