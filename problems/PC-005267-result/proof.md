# Sharp equal-intensity calibration of cubic and fifth-order handedness by dipole work

A real signed ordering with explicitly specified spectral weights and an operational test on fields of different lowest nonzero orders.

I obtain sharp unit-rms maxima $`1/(6\sqrt6)`$ and $`2/(25\sqrt{10})`$ for two distinct real quadratures of the hierarchy. Weighting by these scales gives a signed score exactly equal to a normalized enantiomer difference in work for a causal electric-dipole response. I give extremizers and a cross-order ranking reversal.

## Choose channels before seeing the fields

Fix fundamental angular frequency $`\omega`$ and common physical rms $`E_*>0`$. Write $`E/E_*=\sum_j e_j\exp(-ij\omega t)`$, $`e_{-j}=\bar e_j`$, $`\sum\|e_j\|^2=1`$. Use bilinear dots. Select the two Fourier tuples $`(-3,1,2)`$ and $`(-2,-1,1,1,1)`$ and their conjugates. Define

```math
X=\Re[e_{-3}\cdot(e_1\times e_2)],\qquad Y=\Im[e_{-2}\cdot(e_{-1}\times e_1)(e_1\cdot e_1)].
```

All other weights are zero. Both are invariant under a time shift and multiply by the determinant of a real orthogonal transformation. Thus so does

```math
S=w X/X_*+(1-w)Y/Y_*,\quad 0<w<1.
```

Order by increasing signed score, or by absolute score with its sign reported separately for strength.

## Exact scales

Hadamard and AM–GM give $`X_*=(1/6)^{3/2}`$, attained by $`e_1,e_2,e_3`$ along three right-handed Cartesian axes of equal length $`1/\sqrt6`$. All other components vanish. Here $`Y=0`$.

Write $`s=\|e_1\|^2`$, $`p=|e_1\cdot e_1|`$. The squared norm of $`\bar e_1\times e_1`$ is $`s^2-p^2`$. Hence

```math
|Y|\le\sqrt{1/2-s}\,p\sqrt{s^2-p^2}\le\sqrt{1/2-s}\,s^2/2.
```

The maximum is $`Y_*=2/(25\sqrt{10})`$ at $`s=2/5`$. It is attained by $`e_1=\sqrt{s}(\cos(\pi/8),i\sin(\pi/8),0)`$, $`e_2=(0,0,1/\sqrt{10})`$ alone. Every zero-sum triple of the available signed frequencies repeats a vector, so the entire cubic correlation vanishes. In contrast $`Y=Y_*`$. The scores for the two examples are $`w`$ and $`1-w`$. For example $`w=2/3`$ favors the three-color field, and $`1/3`$ reverses it without changing either intensity. Both channels are indispensable to this test.

## A causal dipole comparison

Let $`\sigma=\pm1`$ be the material handedness. In units of a polarization $`P_*`$ prescribe the odd part by its positive Fourier amplitudes

```math
p_3=\sigma i\,\frac{w}{3X_*}e_1\times e_2,\qquad
p_2=\sigma\frac{1-w}{2Y_*}(e_{-1}\times e_1)(e_1\cdot e_1).
```

Include conjugates and no other odd channels. The material pseudoscalar turns each axial vector into a polar one. A concrete time-invariant memory realization takes the moving averages of $`E(t-u)e^{-ij\omega u}/E_*`$ over $`0\le u\le2\pi/\omega`$. They give $`e_j e^{-ij\omega t}`$. Insert these filtered vectors in the products and add complex conjugates. This uses real quadrature filters and past fields only, with no magnetic interaction. The response scales are fixed at the calibration intensity.

Since period work per unit time is $`2\omega E_*P_*\sum_{j>0}j\Im(e_{-j}\cdot p_j)`$, the difference between enantiomers divided by $`4\omega E_*P_*`$ is precisely $`S`$. Common linear absorption cancels. One may make the odd term weak enough that total period absorption is positive on the calibrated fields. Measuring this difference on the two tuples and their mirror images tests both order weights and the sign. Changing the response weights can reverse the same comparison, so a claimed instrument-independent preferred ordering needs additional physical input.

## Context and sources

I use the field symmetry and pseudoscalar hierarchy in the question and the idea of moment-based measures. The contribution is the sharp two-channel calibration together with a realizable response functional and an ordering test. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5267) · [arXiv 2503.19433](https://arxiv.org/abs/2503.19433) · [arXiv 2603.26793](https://arxiv.org/abs/2603.26793)
