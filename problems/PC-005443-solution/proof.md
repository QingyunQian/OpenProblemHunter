# Peak equality by embedding the slice saddle into the two-point saddle

**Yes, within the landscape calculations of the question.** In the zero-temperature one-step solution the off-diagonal overlap of different states and the two susceptibilities already specify a zero-complexity solution of the transverse stationarity problem. Imposing full stationarity costs one more equation. It is exactly the derivative of the Franz–Parisi potential. Below I give the parameter map, including the radial optimization and the determinant term. In particular the result does not follow just from differentiating the lower bound on the energy.

I use the one-step symmetry breaking (1RSB) constrained ground state, replica-symmetric (RS) reference and RS complexity of [Kent-Dobias, Appendices A and C](https://arxiv.org/pdf/2306.12779). This is an identity in those saddle calculations, with their usual physical branch selection. It is not a theorem about convergence of finite-size random critical point counts. The peak is interior, on the regular gapped ground-state branch. No continuation through a phase transition is needed.

## 1. The conditional field

Write a point as $`q\sigma_0+u`$, where $`u\perp\sigma_0`$, $`|u|^2/N=A=1-q^2`$. In differentiating the field use $`q,u`$ as **independent** coordinates. Put $`F=f'(1)`$, $`H=f''(1)`$, $`l=f'`$. The conditional mean per spin and covariance per spin, with $`X=u_i\cdot u_j/N`$, are

```math
\begin{aligned}
 m(q)&=E_0 q^3\quad\text{(pure)},\\
 m(q)&=(4E_0+\mu_0)q^3+(-3E_0-\mu_0)q^4\quad\text{(mixed)},\\
 C(q_i,q_j,X)&= f(q_iq_j+X)-l(q_i)l(q_j)X/F-c_0(q_i,q_j).
\end{aligned}
```

Indeed the pure components at the reference are fixed by their sum $`E_0`$ and degree-weighted sum $`-\mu_0`$. Gaussian regression on the transverse gradient subtracts the term linear in $`X`$ because its variance is $`F`$ per coordinate. Conditioning on the two scalar values subtracts a function $`c_0`$ independent of $`X`$. It will cancel, including its derivatives, in diagonal-minus-off-diagonal differences. This conditioning is the Schur complement for the single distinguished reference replica. As in the reference calculation, at exponential order the gapped reference determinant supplies its bulk log potential, which cancels in the normalization. Finite-rank outliers do not enter the intensive log determinant. We count stationary neighbors of all indices.

## 2. Slice calculation

Write $`c`$ for the inter-state total overlap, $`B=c-q^2`$, $`\Delta=1-c=A-B`$. Put

```math
U=l(q)^2/F,\quad U_1=l(q)f''(q)/F,\quad
 C_d=F-U,\quad C_o=l(c)-U,\quad
 K=f(1)-f(c)-U\Delta.
```

Let $`z`$ be the zero-temperature breaking parameter, $`r=1/y_1`$ in Appendix C, and $`T=r+z\Delta`$. Equation (84) there is

```math
V=m(q)-\tfrac12\left[zK+r C_d+B/T+z^{-1}\log(T/r)\right].
 \tag{1}
```

The $`c,r,z`$ equations give respectively

```math
C_o=B/T^2,\qquad C_d-C_o=\Delta/(rT),\qquad
 z^2(K-B\Delta/T^2)=\log(T/r)-z\Delta/T .
 \tag{2}
```

They imply $`zK+r C_d=B/T+z^{-1}\log(T/r)`$, so

```math
V=m-zK-r C_d,\qquad V'=m'+q/T+T U_1 .
 \tag{3}
```

For the derivative differentiate (1) at fixed $`c,r,z`$. These equations also work at $`B=0`$ without dividing by $`B`$. For the pure cubic the solution has $`c=q^2`$.

## 3. Keeping the longitudinal equation in the complexity

Here is an explicit RS action in the conditional coordinates, to make the comparison reproducible. Impose energy $`E`$ and gradient $`-\mu\sigma`$ by the exponential sources

```math
N\beta(E-H_N/N)-Ng(\partial_q H_N/N+\mu q)
 -t\cdot(\nabla_u H_N+\mu u).
```

Here $`H_N`$ is the Hamiltonian, $`\beta`$ a counting multiplier and $`t,g`$ response variables integrated on Fourier contours. The intensive transverse overlaps of replicas $`i,j`$ are those of $`u_i,u_j`$, $`t_i,u_j`$, and **minus** those of $`t_i,t_j`$. Use diagonal entries $`(A,R+a,D+b)`$ and off-diagonals $`(B,a,b)`$. Thus $`R,D`$ are differences. Define

```math
W=\Delta D+R^2,\quad S=BD+\Delta b+2Ra,\quad
 p=\frac{2}{\mu+\sqrt{\mu^2-4H}},\qquad
 L(\mu)=Hp^2/2-\log p .
```

The last expression is the shifted semicircle log determinant in the positive bulk regime, with $`L'=p`$ and $`L\sim\log\mu`$ at infinity. For fixed $`q`$ use $`C`$ at $`q_i=q_j=q`$, subscripts 1 and 2 denoting partial derivatives in the **separate** longitudinal arguments. Define

```math
P(X,y,e)=\beta^2 C+2\beta g C_1+g^2 C_{12}
 +(2\beta y-e)C_X+2gy C_{1X}+y^2 C_{XX}.
```

Then the RS complexity action per replica is

```math
\mathcal S=1+L-\mu(R+a+gq)+\beta(E-m)-gm'
 +\tfrac12\left[\log W+S/W+P(A,R+a,D+b)-P(B,a,b)\right].
 \tag{4}
```

To derive it, contract the Gaussian sources in pairs. Differentiating $`X`$ once produces $`y`$ and taking one derivative at each end also produces the direct pairing $`-e`$. The replica sum divided by the number $`n`$ gives its diagonal plus $`(n-1)`$ times its off-diagonal, hence the difference in (4) at $`n=0`$. For the transverse position and Fourier variables the Gram matrix has blocks $`\left(\begin{smallmatrix}\Delta&iR\\iR&D\end{smallmatrix}\right)`$ on the replica identity and $`\left(\begin{smallmatrix}B&ia\\ia&b\end{smallmatrix}\right)`$ on the all-ones matrix. Its log determinant per replica at zero is $`\log W+S/W`$ by expanding the single longitudinal replica block. The two real vector volumes supply $`1+\log(2\pi)`$ per site and replica before the Fourier normalization subtracts $`\log(2\pi)`$. This yields (4), equivalently doing the reference elimination before imposing the neighbor ansatz in Eq. (43) of the source.

## 4. The map and the one missing equation

At any regular point of (1)–(2) with $`z>0`$ and $`r<1/\sqrt H`$, set

```math
E=V,\quad \beta=z,\quad R=r,\quad D=zr,\quad
 a=b=g=0,\quad \mu=1/r+Hr.
 \tag{5}
```

Thus $`p=r`$ on the physical resolvent branch, $`W=rT`$, and $`S/W=Bz/T`$. At these values $`\mathcal S=z(E-V)=0`$ by (1): the constant and the $`Hr^2`$ contributions cancel. More importantly this is a saddle, as the following substitution shows.

* The $`\beta`$ equation is $`E-m+zK+rC_d=0`$. The $`\mu`$ equation is $`p-r=0`$, so the radial shift is selected by the count. In the pure case the homogeneous identity also gives $`\mu=-3V`$. Indeed $`3m=qm'`$ and using the peak equation and (2) in $`3(m-zK-rC_d)`$ gives $`-1/r-Hr`$. Equivalently, the source for the gradient contracted with the point is redundant with the energy source by Euler's identity.
* Twice the $`b`$ derivative is $`\Delta/W-(C_d-C_o)`$. Twice the $`D`$ derivative is $`(\Delta+B)/W-\Delta S/W^2-C_d`$. Both vanish by (2).
* The $`a`$ derivative is $`-\mu+z(C_d-C_o)+rH+r/W`$. The $`R`$ derivative is $`-\mu+z C_d+rH+(r/W)(1-S/W)`$. Both vanish by (2) and $`\mu=1/r+Hr`$.
* Twice the $`B`$ derivative is $`S D/W^2-z^2 C_o=0`$. Here the derivative is at fixed $`A`$. The two explicit terms linear in $`D/W`$ from the log and the fraction cancel.

The longitudinal response $`g`$ has **not** been discarded. Its derivative is

```math
\begin{aligned}
 \partial_g\mathcal S
 &=-m'-\mu q+z[q(F-l(c))-\Delta U_1]+r[qH-U_1]\\
 &=-m'-q/T-TU_1=-V'.
\end{aligned}
```

This is the desired equality criterion. At the peak the cost-free choice $`g=0`$ really enforces full stationarity. Away from an extremum it generally fails. Also $`\partial_q\mathcal S=-z V'`$ at (5), by differentiating the embedded action at fixed $`E`$ along the slice saddles (the varying parameters have zero derivatives in the action and $`g`$ stays zero).

## 5. Why this is the lower edge

In the prescribed calculations start with the **physical slice ground state**, not an arbitrary algebraic extremum of (1). The map keeps its transverse overlaps and susceptibilities. Equivalently, one may omit the longitudinal delta function in the count, i.e. set its multiplier identically zero. Equations (2) and (5) give precisely the ground-state count on the slice, with the gapped transverse determinant, zero entropy and increasing slope $`\partial_E\mathcal S=z>0`$. Restoring the delta function at its typical value costs zero extensive rate, as the vanishing $`g`$ derivative explicitly verifies. The determinant changes by only one row and column in going from the slice to the sphere, hence does not change the intensive saddle value on the regular branch. A negative isolated mode is allowed. Thus the stationary-point calculation reaches the energy $`V`$ with zero complexity, with the required overlap equation and free radial optimization. The opposite inequality $`E_{\min}\ge V`$ holds even before replica calculations by inclusion. Hence $`E_{\min}(q_*)=V(q_*)`$. This reasoning concerns the zero-complexity limit, with energies and overlaps understood in shrinking windows. It does not assume that a finite-system slice minimizer at exactly the limiting overlap is an exact stationary point.

[Check](check.py) solves (2) and $`V'=0`$ independently of (4), then evaluates (4) and all nine first derivatives by complex steps, including $`q`$. The example pure reference energy is chosen here. The mixed parameters are those of Fig. 10 in the source.

| reference | $`q_*`$ | $`V`$ | $`\mu`$ | $`\mu-2\sqrt H`$ |
|---|---:|---:|---:|---:|
| pure, $`E_0=-1.167`$ | 0.50944004 | −1.15723218 | 3.47169653 | 0.00759491 |
| mixed, $`E_0=-1.71865,\mu_0=6.1`$ | 0.59090975 | −1.69824016 | 6.01304019 | 0.01304019 |

As additional branch checks the code tests the two one-step stability inequalities and neighboring potential values. It differentiates the full action twice at two steps and eliminates saddle variables by a Schur complement. At fixed energy the optimized mixed radial curvature is about $`-5.089`$. The curvature of the zero edge is $`-\mathcal S^{\rm opt}_{qq}/z`$, about $`-0.07144`$ and $`-0.17586`$ respectively, confirming the local maxima. In the pure case the redundant fixed-$`\mu`$ problem is skipped. These are checks on branch identification, not inputs to the algebraic equality.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
