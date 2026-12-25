# A quantitative compensation test for the two tilted hole nematics

A mechanism for the resistance crossovers with a no-go test for simple quadratic pinning, a saturating alternative and independent predictions at intermediate fields.

For fixed domain contrast, unsaturated quadratic competition calibrated to the observed rotation would predict *more* anisotropy at large tilt. Integrating out a field-stiffened orbital distortion instead gives a saturating orienting field. Using the two observed crossover scales fixes its saturation separately for the two fillings and predicts a field-dependent interval of undetectable anisotropy.

## Model and exclusion

Let a correlated patch have two stripe orientations $`s=\pm1`$, with plus denoting the native one. Assume many equilibrated patches, a weak macroscopic contrast proportional to the mean orientation, and a common detection fraction $`0<m_*<1`$. For example if the local longitudinal tensor is $`\rho_d(I+s e\,{\rm diag}(1,-1))`$ with common Hall term, the first-order response to fixed mean current averages the perturbed tensor on the uniform zeroth-order current. This gives normalized difference $`e\langle s\rangle+O(e^2)`$, independent of $`\rho_d`$. More generally a fixed monotone readout of the aligned fraction suffices. For patch free energy $`-s h`$, $`m=\tanh(h/k_BT)`$ and

```math
T_{\rm vis}=|h|/(k_B\operatorname{arctanh}m_*).
```

At compensation a statistically quarter-turn symmetric patch pattern has zero macroscopic anisotropy even beyond the weak-contrast calculation.

Write $`u=(B_\parallel/B_c)^2`$ with $`B_c\simeq2.5`$ T. A quadratic orienting field must be $`h/h_0=1-u`$ if it reverses there. For sample B, $`p=2.1\times10^{11}`$ per square cm gives $`B_\parallel=p(h_{\rm Planck}/e)\tan(66.2^\circ)/\nu`$, respectively 7.88 and 5.63 T. The extrapolated visibility ratios would be 8.93 and 4.06, versus about 0.5. In particular already at 150 mK the tilted states would be easier to detect. This excludes that explanation within the readout model, without extrapolating the existence of stripes above 150 mK.

## A saturable mechanism

Allow a field-induced internal orbital displacement $`z`$ odd in the in-plane field, costing a confinement energy and a diamagnetic stiffness. The two orientations have different overlap with this mode. Take the patch Hamiltonian

```math
-s h_0+\tfrac12(K+C B_\parallel^2)z^2-\ell_s B_\parallel z,\qquad K,C>0.
```

The linear coupling can arise from the in-plane momentum times transverse position term of minimal coupling, with the field-squared term supplying the stiffening. The variable is a generalized orbital distortion, not a persistent charge current. The effective overlaps require microscopic input. Integrating out the Gaussian gives a common determinant, and lowers the minus state more if $`\ell_-^2>\ell_+^2`$. Thus

```math
h=h_0-\frac{(\ell_-^2-\ell_+^2) B_\parallel^2}{4(K+C B_\parallel^2)},\qquad h/h_0=(1-u)/(1+u/a),\qquad a=K/(CB_c^2).
```

The second equality uses the compensation measurement to eliminate the coupling difference. Both patches remain stable at arbitrarily large field.

With $`T_0=150`$ mK, the reversed-side ratio $`t=T_{\rm vis}/T_0`$ fixes $`a=tu/(u-1-t)`$ uniquely. At $`t=1/2`$ one gets $`a=0.589,0.710`$ for 5/2 and 7/2. These comparable scales need not coincide for different orbital compositions. No choice of the detection threshold enters. A shared $`a=0.64`$ gives about 81 and 68 mK. In the separate fits the maximum reversed-side thresholds are 88 and 107 mK. The latter predictions presume the same Landau level survives.

## Distinguishing mechanisms experimentally

At fixed $`0<t=T/T_0<1`$ the two visibility edges in $`u`$ are

```math
u_-=(1-t)/(1+t/a),\qquad u_+=(1+t)/(1-t/a).
```

The second is absent for $`t\ge a`$. Near compensation the width in tesla to leading order is $`B_c t(1+1/a)`$. A finite residual width on extrapolation to zero temperature would point to nonthermal disorder or a genuinely melted interval. A joint check is collapse of $`T\operatorname{arctanh}m`$ at each fixed field.

A common activated $`\rho_d\propto\exp[-\Delta_\nu/(2k_BT)]`$ and a Hall deviation proportional to the same exponential give Hall resolution $`\Delta_\nu/[2k_B\log(A_\nu/\varepsilon_H)]`$ for amplitude $`A_\nu`$ and tolerance $`\varepsilon_H`$. Neither the compensation condition nor patch orientation requires this gap to close. Anisotropy can appear before a plateau is resolved, and a resolved plateau can coexist with equal longitudinal resistances.

## Context and sources

I use Wang et al., Figs. 3, 4 and S7 of arXiv:2510.01482. The contribution is the inverse test, an explicit microscopic domain variable and a nonmonotone visibility boundary. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5483) · [arXiv 2510.01482](https://arxiv.org/abs/2510.01482)
