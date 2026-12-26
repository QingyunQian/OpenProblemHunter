# Which direction survives a change of state?

The sign of $`\operatorname{Im}C`$ alone is insufficient. There are three separate issues here: local monotonicity, the two clock limits, and what data specify a higher-order state. I use the conditional rule and the **differentiate first, restrict second** constraints of [De Lorenci, Martin, Pinto-Neto and Soares, Eqs. (43)–(51), (62), (69)–(75)](https://arxiv.org/pdf/gr-qc/9701024). In particular I do not impose normalizability or a constraint on configurations outside their homogeneous restriction.

## 1. A criterion and its limits

Fix $`\bar a,\bar\phi`$ and a finite list of candidate manifolds. Write $`t=\xi`$ and

```math
\psi_{rj}(C,t)=B_{rj}(C)e^{iCtF_j},\qquad
 \frac{P_j}{P_l}=\frac{|\psi_j|^2}{|\psi_l|^2}.
```

Here $`r=1,2`$ labels the family and each $`B`$ is its actual nonvanishing clock-independent exponential. Ties in $`F`$ require separate prefactors. For $`\psi_j=e^{tF_j}A_j(t)`$ and $`F_j>F_l`$ the log odds derivative, away from zeros, is

```math
2(F_j-F_l)+2\operatorname{Re}(A'_j/A_j-A'_l/A_l). \tag{1}
```

Nonnegative derivatives for every ordered pair imply monotone motion of the maximizing $`F`$ (up to ties). The clock limits require much less. The original extremal winners persist if all $`\log |A_j|=o(|t|)`$ at both ends and the extremal states are present there. An asymptotic expansion in $`\hbar`$ at fixed clock time alone gives neither a uniform derivative bound in (1) nor such a bound on the tails.

## 2. Part (a) — higher orders on the slice

There is a concrete freedom in the problem as posed. Even imposing the restricted constraint beyond transport order does not give a closed evolution for the homogeneous trace. I exhibit this for $`S=S_2(-i)`$, with **no change of leading action or addition of another $`C`$**.

The operator (43) has contact terms. To give an explicit prescription use its interior functional derivatives, with compactly supported variations as in checking the Hamilton–Jacobi equation. Discard pure contact distributions in coincident Hessians (point split, retain the regular part), setting the explicit ordering $`\delta(0)`$ to zero in the same prescription. This respects the radial reparametrization of the smooth kernels used below. The construction also works if a finite local contact prescription changes the residual below by a density independent of $`\phi`$ on homogeneous fields and acts unchanged on the smooth cross derivatives. The point is lack of implication under the given assumptions. No unique renormalized full midisuperspace operator is specified by leading WKB.

Use the source's radial density convention, with the angular average implicit in integrals. Set

```math
w=e^{\alpha-\beta},\quad q=e^\alpha,\quad
 V=\int w,\quad Q=\int q,\quad \bar t=Q^{-1}\int q\,\xi .
```

All functionals use the same fixed spatial integration domain for a given manifold. Here $`V`$ is proportional to physical volume. Take an amplitude $`A=A(V,\bar t)`$ and define the density $`R`$ on the homogeneous configurations by

```math
\hat H_0(e^{iS/\hbar}A)=-i\hbar e^{iS/\hbar} R .
```

This is easily made explicit. On constant $`\phi,\xi`$ the first and last terms of the integrand (49) are spatial derivatives for variations of the geometry. Thus $`S_\alpha=u=4i\sqrt{C+3}\,e^{\alpha-\beta/2}`$, $`S_\beta=-u/2`$ in the interior, and $`S_\phi=i\sqrt{2C+3}\,\beta'e^{-\beta}`$, using subscripts for functional derivatives. The Hamilton–Jacobi part cancels by the original solution. The Hessian of the local action has only contact terms. The smooth second derivatives of $`A`$ in $`(\alpha,\alpha)`$ and $`(\alpha,\beta)`$ on the slice are $`w^2 A_{VV}`$ and $`-w^2 A_{VV}`$, since the weighted mean of a constant clock is unchanged by metric variations. Consequently (43) gives

```math
R=m(q/Q) A_{\bar t} - \tfrac12 u A_V + \tfrac{3i\hbar}{8}w A_{VV}.
 \tag{2}
```

In particular this expression is independent of $`\phi`$.

The nonconstant scalar

```math
b=w^{-1}S_\phi=i\sqrt{2C+3}\,e^{-\alpha}\beta'
```

is crucial. In the homogeneous metrics $`\beta=-2\ln(a\sigma)`$, so its radial profile is proportional to $`\sigma'/\sigma`$. Choose a reparametrization-covariant density $`h_0`$ of integral zero with $`\int b h_0=1`$. For instance use two smooth bumps of unit integral in proper radial distance, supported on disjoint interior subintervals with different averages of $`b`$, and divide their difference by its pairing with $`b`$. The supports can avoid every coordinate pole. This works in a neighborhood of each slice configuration. Equivalently choose normalized small radial intervals inside the fundamental domain in proper-distance units. The coefficient functions below depend on geometry and $`\bar t`$ only, extending (2) off the slice by the displayed formulas.

Put

```math
h=-(\int R)h_0,\qquad g=-(R+b h)/m,\qquad
 U=\int(h\,\phi+g\,\xi).
```

Both $`h,g`$ have zero integral identically, including off the slice. These are ordinary integrals of scalar densities, so $`U`$ satisfies the momentum constraint. In particular $`q\,d\chi`$ is proper radial length, $`\beta`$ is a scalar, and the radial derivative in $`b`$ is a proper-distance derivative. For constant matter fields $`U=0`$ for **every** geometry. All its purely geometric derivatives then vanish. At the slice $`U_\phi=h`$, $`U_{\phi\phi}=0`$ and $`U_\xi=g`$ (the coefficient derivatives multiply constants times derivatives of zero integrals). Hence

```math
\hat H_0\left[e^{iS/\hbar}(A+U)\right]_{\rm restricted}
      =-i\hbar e^{iS/\hbar}(R+b h+m g)=0 . \tag{3}
```

The notation on the left means that the full derivatives act before restriction. In particular the transport term $`b h`$ would have been lost by setting the matter gradients to zero at the start.

This constructs extensions of the **same single WKB branch** with a freely variable homogeneous prefactor. It solves the specified restricted functional equations in the stated prescription. It neither solves nor purports to determine evolution off the slice. If a particular off-slice state or extra initial data there are required, those are additional inputs.

For example take

```math
A(V,\bar t)=\exp[\epsilon\hbar\,T(V)\,\bar t^3]
```

with real smooth $`T`$ and $`\epsilon>0`$ in fixed units. On bounded clock intervals $`A=1+O(\hbar)`$ and $`U=O(\hbar)`$ for (2). The logarithm is an ordinary higher-order action correction there. At fixed $`\bar a`$ take the sphere and a flat torus of smaller volume. The former has $`F=0`$, the latter $`F>0`$. With $`T(V)=V`$ the log odds of torus versus sphere acquire $`2\epsilon\hbar(V_T-V_S)t^3`$, reversing both clock limits. For a longer finite comparison with distinct volumes one can choose a single smooth $`T`$ taking values in reverse $`F`$ order at those volumes by interpolation. Even a uniformly bounded correction to log modulus, obtained by replacing $`\bar t^3`$ with $`\sin(\bar t^2)`$, can spoil (1) while leaving both asymptotic winners unchanged.

The cubic example is deliberately nonuniform in clock time, and (3) is what makes it more than an extrapolation of a truncated asymptotic series. If one *adds* a uniform subexponential bound, the endpoint statement in Sec. 1 applies instead.

## 3. Part (b) — arbitrarily narrow one-branch packets

Use one family, for instance $`r=2`$. Compare a sphere $`S`$ and a flat torus $`T`$ with $`F_T=F>0`$. Two terms $`C_0=-i`$, $`C_1=-i+\delta`$ with $`\delta>0`$ arbitrarily small and coefficients $`1,\eta`$ give

```math
\psi_T=e^{Ft}(B_T(C_0)+\eta B_T(C_1)e^{i\delta Ft}),
 \qquad
 \psi_S=B_S(C_0)+\eta B_S(C_1).
```

Pick $`\eta`$ to cancel the torus at a chosen $`t_0`$ while keeping the sphere nonzero. Only one phase on the cancellation circle can annul the sphere. The torus then vanishes at $`t_0+2\pi n/(\delta F)`$ for arbitrarily large positive integers $`n`$ and dominates at the intervening antinodes. There is no eventual winner. These are not admixtures of the opposite branch.

An ordinary narrow integral can have the same property. On $`C=-i+u`$ take a weight $`1/B_T(C)`$ on $`|u|\le\delta`$, zero elsewhere, choosing a common analytic branch in this small neighborhood. The torus is $`2e^{Ft}\sin(\delta Ft)/(Ft)`$ with the removable value understood. The sphere is the integral of $`B_S/B_T`$, nonzero for all sufficiently small $`\delta`$ by continuity. Thus this example needs no distributional weights. One can even take an analytic contour density multiplying $`dC`$ on a small contour enclosing the two simple poles of a Cauchy kernel with the prescribed residues, recovering the discrete example by the residue theorem.

For clarity, **generic finite sums with distinct growth rates do retain endpoint ordering**. Let $`d_\alpha=-\operatorname{Im} C_\alpha>0`$, and combine coincident terms first. If each extremal rate is unique and has nonzero weight in every sector, then at $`+\infty`$ the exponent of the modulus is $`\max_\alpha d_\alpha F_j`$, and at $`-\infty`$ it is $`\min_\alpha d_\alpha F_j`$, multiplied in each case by $`t`$ in the logarithm. Both functions of $`F_j`$ are strictly increasing. For $`F_j=0`$ require the constant sum to be nonzero. The leading exponential dominates by a strictly positive rate gap for each nonzero $`F_j`$. This explains why coherent counterexamples can be missed by comparing envelopes.

Even with distinct rates a finite-time dip to zero is possible by choosing the coefficient ratio, generically without canceling the sphere. Conversely the sphere can be canceled identically by setting $`\eta=-B_S(C_0)/B_S(C_1)`$ with $`C_1=-i(1+\delta)`$. The torus is then present at both ends and the smallest-$`F`$ winner has been removed. The conditional prescription does not forbid this tuning.

## 4. Part (c) — two families

At exactly the same $`C=-i`$, a linear combination has the form

```math
e^{tF_j}\left(u B_{1j}(-i)+v B_{2j}(-i)\right).
```

The single-state ordering is therefore exact on its nonvanishing sectors. But a sector may disappear. For example take $`u=B_{2S}`$, $`v=-B_{1S}`$. The sphere vanishes identically while the torus remains generically. Indeed the coefficient of $`\phi`$ in both actions vanishes on the full sphere by the surface term in (48)–(49). On the flat fundamental cell the common integral of $`\beta'e^{-\beta}`$ is nonzero, and the two multiplying constants $`\sqrt{(3-C)/2}`$ and $`i\sqrt{2C+3}`$ differ at $`C=-i`$. Hence the two ratios cannot be identical functions of the conditioning value $`\bar\phi`$. Isolated choices of conditioning data are unnecessary.

If the two $`C`$'s are allowed to differ, use the two-term formula in Sec. 3 with $`B(C_0)`$ from family one and $`B(C_1)`$ from family two. Its cancellation circle and repeated nodes require only nonzero prefactors, so they apply unchanged. The distinct-rate endpoint criterion applies as well.

Thus a monotone preference is a property of nonvanishing single exponents or of additional control on their prefactors and interference. The sign selection by itself supplies no such control.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
