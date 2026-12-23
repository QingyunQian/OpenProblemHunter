# A calibration threshold and two distinguishable strain fits for the Sr2RuO4 shear null

Separate the symmetric and orthorhombic contributions allowed by the reported static fits, including unknown origin shifts. The two experiments alone cannot select a microscopic mechanism.

In a common analytic quadratic law a shear-only interpretation would require a relative strain gain over 5.7 even under conservative conversion assumptions. I give a sharp interval for the symmetric projection and construct a different mixed law fitting both protocols at nonzero transverse bias. Sweeping that bias distinguishes them.

## Coordinates and observed quantities

Use numerical percent units throughout. Write $`a=(\epsilon_{xx}+\epsilon_{yy},\epsilon_{zz})`$, $`b=\epsilon_{xx}-\epsilon_{yy}`$ and $`d=2\epsilon_{xy}`$. For a common tetragonal analytic law through second degree,

```math
T=T_0+l^Ta+a^T M a+B b^2+C d^2 .
```

The two symmetric strains can mix already at this order. Terms $`ab`$ and $`bd`$ are forbidden by symmetry. A protected-doublet cusp is a separate, nonanalytic possibility.

For a [100] experiment let the displacement indicator be $`x`$ and the true axial increment be $`u=g x`$. For lateral contraction ratios $`\nu,\nu_z`$, set $`v=(1-\nu,-\nu_z)`$, $`w=1+\nu`$. The path is $`(a_0+vu,b_0+wu,d_0)`$. Thus the fitted coefficient and linear term are

```math
\alpha=g^2(P+B w^2),\quad P=v^T Mv,\qquad
\lambda=g(l^Tv+2a_0^T Mv+2B b_0 w).
```

The minimum is at $`x_0=-\lambda/(2\alpha)`$. Offsets shift that minimum but cannot change this curvature. The cited displacement calibration uses 2.3 mm effective length, or about 0.0435 percent per micrometer. Length error alone gives $`g=2.3\,{\rm mm}/L_{\rm true}`$. Nonlinear slip is not a gain correction.

The 18 reported no-cusp fits have mean $`\bar\alpha=6.47278`$ (rounded), range $`5.86`$ to $`7.50`$ in K per percent squared and minima between $`-0.080`$ and $`-0.016`$ percent. These are descriptive spreads. For example with an assumed true linear term 0.125 K per percent as estimated in Sec. III and unit gain, the common vertex would be near $`-0.00966`$ percent. A true axial offset $`u_0=-0.125/(2\alpha)-x_0`$ accounts for each displacement of the vertex. No strain zero has been inferred from the minimum alone.

## What the null forces

Let the pure shear indicator $`y`$ change $`b`$ by $`c h y`$, with $`h`$ the residual gain after published calibration. Use $`c=1`$ for full difference, or $`c=2`$ in magnitude for tensor shear in axes rotated by 45 degrees. The latter follows by rotating the strain matrix. The piezo study uses optical calibration and a low-temperature capacitance bridge, with a transfer estimate near 80 percent for the stated thicknesses. Do not automatically multiply the reported strains by this factor again.

Interpret the 90 mK per percent squared limit as the second derivative in Table I. Then

```math
|B|\le 0.045/(ch)^2,\qquad
P\in [\alpha/g^2-0.045(w/ch)^2,\ \alpha/g^2+0.045(w/ch)^2].
```

This interval is sharp for curvature alone: for each allowed $`B`$ set $`M=P vv^T/(v^Tv)^2`$ for nonzero $`v`$. The pure cusp slope bound of 9 mK per percent, if applied to an isolated $`K|b|`$ at a traversed zero, gives a [100] cusp coefficient at most $`0.009\,g|w|/(ch)`$ K per percent. A background doublet splitting can round a cusp, so this transfer is conditional.

Even using the smallest axial fit, $`|w|\le2`$ and $`c\ge1`$, the choice $`P=0`$ requires $`g/h\ge\sqrt{5.86/0.18}>5.7`$. With both residual gains between 0.8 and 1.2 the shear fraction in indicator units is at most $`0.405/5.86<7`$ percent. Even if 90 were read as a polynomial coefficient the gain threshold would still exceed 4. This test assumes pure incremental shear without symmetric leakage and a common Hessian across the two specimens.

## Two competing explanations and a null test

Use nominal gains, $`\nu=0.3`$, an arbitrary fixed $`\nu_z`$, and the pooled curvature. One solution has $`B=C=0`$ and the symmetric matrix above with $`P=\bar\alpha`$. It predicts the same symmetric shift for the same symmetric strains achieved by a different loading direction. This is a stringent external test, particularly given the weak [110] response discussed in the uniaxial paper. No fit to that third protocol is claimed.

A distinct explanation allows mixed higher derivatives. In Fig. S4 the full-transfer upper estimates for the two in-plane principal pre-strains are 0.12 and 0.31 percent. Rotating the unequal bias axes by 45 degrees allows a background $`d_*`$ of magnitude up to 0.19 percent during a $`b`$ sweep. The value is not a measured bias. For any nonzero such bias set

```math
T=T_0+l^Ta+\frac{\bar\alpha}{w^2}b^2(1-d^2/d_*^2)^2 .
```

This invariant analytic surface fits the axial curvature at $`d=0`$ including arbitrary constant axial offsets and gives a shear null at $`d=d_*`$ for the entire scan. It also predicts a weak pure $`d`$ scan at $`b=0`$. It needs tuning: for $`c=h=1`$ the bias must satisfy $`|1-d^2/d_*^2|\le\sqrt{0.045w^2/\bar\alpha}`$, about 0.108. A scan at half this bias predicts a second derivative $`2\bar\alpha(3/4)^2/w^2`$, above 4 K per percent squared. The constant symmetric fit predicts zero. This provides a large discriminant even with moderate calibration errors. The mixed example is an existence result, not evidence that this particular cancellation occurs.

Finally $`P`$ identifies only one combination of three symmetric quadratic coefficients. With ordinary linear elasticity, in-plane stress directions alone give proportional symmetric strains. A c-axis load and a combined load spanning a second direction are needed to reconstruct the quadratic form.

## Context and sources

I use Table I, Sec. III and the calibration discussion in arXiv:1807.07197 and Table I, Methods, Fig. S4 and Eq. S19 of arXiv:2509.10215. The new analysis profiles out offsets and gives both a quantitative exclusion and an explicit competing surface. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5630) · [arXiv 1807.07197](https://arxiv.org/abs/1807.07197) · [arXiv 2509.10215](https://arxiv.org/abs/2509.10215)
