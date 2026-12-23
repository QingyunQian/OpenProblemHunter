# Pole matching in a biaxial Nahm rewrite of the charge-one radial ansatz

## Revised result

Changing the initial triple in the same three-dimensional Lie algebra produces an Eguchi–Hanson metric after a choice of pole location. The bolt scale depends on that choice. This does not establish a color-to-kinematics map compatible with the operator prescription.

### What is chosen and what is forced

Fix singular gauge, a basis, a preferred axis and the radial charge-one ansatz. Both generated algebras are isomorphic to $`\mathfrak{su}(2)`$. In particular the evaluation below is a change of initial data, not a realization of the full area-preserving algebra in [eq. (78)](https://arxiv.org/abs/2205.02136). Retaining equal entries gives $u=v$, hence $W=1$ on the flat quotient after placing the pole. Nor does adjoining the rule in eqs. (58),(61) on a disjoint domain derive agreement with it. The BPST potential is of order $\rho^2/r^3$, linear in the seed at fixed radius. At large metric radius $R$ the deformation $W-1=-16a^2/R^4$ starts at order $\rho^4$. In the asymptotic convention $R\sim2r$ this gives $-c^2\rho^4/r^4$. The linear weak-field scalings do not match.

More generally set $`\tau_0=-\alpha/\rho^2`$ and take the triple $`(d,d,\lambda d)`$ times $`p_0=\rho^2/(1+\alpha)`$ with $`\lambda>1`$. Conservation of $v^2-u^2=a^2$ gives $`a=d p_0\sqrt{\lambda^2-1}`$ and $`a(\tau_*-\tau_0)=c=\operatorname{arcosh}\lambda`$. Imposing $`\tau_*=0`$ gives $`d=c(1+\alpha)/(\alpha\sqrt{\lambda^2-1})`$. Choosing $\alpha=1$ sets the slice at the half value of the gauge profile. Choosing $\lambda=2$ is arbitrary. At this slice the bolt area is $`\pi R_0^2=4\pi c\rho^2`$, varying continuously with anisotropy. Keeping $d=2c/\sqrt{\lambda^2-1}$ fixed instead gives $`a=2c\rho^2/(1+\alpha)`$ and $`\tau_*=(1-\alpha)/(2\rho^2)`$. A positive pole leaves the metric truncated at the end of the interval and a negative pole occurs at finite gauge radius. Thus there is no slice invariance or demonstrated extension to other representatives or charges.

## 1. Recover the radial problem

Use the center $`x_0`$ and scale $`\rho>0`$ of the gauge class. These can be read off from the center and fitted width parameter of its action density proportional to $`\rho^4/(|x-x_0|^2+\rho^2)^4`$. Put $`r=|x-x_0|`$. In a singular gauge away from the center, write the BPST representative as

$$
A=\sum_i F_i(r)\sigma_i,\qquad F_i=f T_i,\qquad f=\rho^2/(r^2+\rho^2).
$$

Here $`d\sigma_i=-\sigma_j\wedge\sigma_k`$ for cyclic $`(i,j,k)`$, the unit sphere has metric $`\sum\sigma_i^2/4`$, and $`[T_j,T_k]=T_i`$. The orientation is $`dr\wedge\sigma_1\wedge\sigma_2\wedge\sigma_3`$. A constant gauge rotation just rotates the color basis used in the next step. The limiting pure gauge at zero is removed with the degree-one angular transition function. For a normalization check, with $`\mathrm{tr}(T_i T_j)=-\delta_{ij}/2`$,

$$
-\int\mathrm{tr}(F_A\wedge F_A)/(8\pi^2)
=6\int_1^0(f^2-f)\,df=1 .
$$

This uses the full $`SU(2)`$ sphere of volume form $`\sigma_1\sigma_2\sigma_3`$ with integral $16\pi^2$ on the **gauge** side.

The radial self-duality equation and a change of variables are

$$
F_i'=(2/r)([F_j,F_k]-F_i),\qquad
\tau=-r^{-2},\quad P_i=r^2F_i,\quad
\dot P_i=[P_j,P_k].
$$

Indeed the angular curvature is $`[F_j,F_k]-F_i`$ while $`*(dr\wedge\sigma_i)=r\sigma_j\wedge\sigma_k/2`$. The gauge solution is $`P_i=(\rho^{-2}-\tau)^{-1}T_i`$. At $`\tau_0=-\rho^{-2}`$ its three initial coefficients are all $`p_0=\rho^2/2`$.

## 2. The replacement, including its extra choice

Start with three free color letters $`t_i`$. Expand $`P_i=\sum_{m\ge0} C_{im}(\tau-\tau_0)^m`$ using

$$
C_{i0}=p_0 t_i,\qquad
(m+1) C_{i,m+1}=\sum_{a+b=m}[C_{ja},C_{kb}].
$$

Evaluation on $`T_i`$ is the gauge solution. For the kinematic evaluation take left-invariant vector fields $`L_i`$ dual to $`\sigma_i`$ on $`SO(3)`$. They preserve Haar volume, descend from the double cover and obey $`[L_j,L_k]=L_i`$. Fix once for all

$$
c=\operatorname{arcosh}2,\qquad d=2c/\sqrt3,\qquad
(t_1,t_2,t_3)\longmapsto(dL_1,dL_2,2dL_3).
$$

Replace each color bracket by the commutator of these differential operators. In this kinematic basis the cyclic structure coefficients are $2d,2d,d/2$, instead of $1,1,1$. They obey Jacobi. For instance the first-order terms for slots 1 and 3 become $`2d^2 p_0^2 L_1`$ and $`d^2 p_0^2 L_3`$. Thus applying a linear map **after** reducing the color brackets would give a different and incorrect answer. The rule acts on the free Lie trees, respects antisymmetry and Jacobi and is not a homomorphism of the already evaluated color quotient. The recurrence proves equality of the integration weights to every order. Its local series is convergent by analytic ODE theory. Continue the resulting solution along the real radial interval.

The axis ratio two is a fixed choice of kinematic polarization. Isotropic evaluation leaves the Euler top isotropic and gives a flat metric. The overall constant locates the outer pole at $\tau=0$. Neither choice is inferred from the winding. Choosing a different privileged axis gives an isometric unmarked output. The basis $`T_i`$ is attached to the Maurer–Cartan coefficients, so a global rotation of the input does not rotate these coefficients relative to the replacement slots.

## 3. Sum the kinematic trees and check gravity

Write the new triple as $`(uL_1,uL_2,vL_3)`$. Its equations are $\dot u=uv,\ \dot v=u^2$. With $a=c\rho^2$ the solution is

$$
u=a\,\mathrm{csch}(-a\tau),\qquad v=a\,\coth(-a\tau).
$$

It matches the three initial values since $\cosh c=2$, $\sinh c=\sqrt3$. In particular $v^2-u^2=a^2$ and $u,v$ are positive throughout $`-\infty<\tau<0`$.

Use the volume-preserving-frame metric with $`f_i=(u,u,v)`$,

$$
g=f_1 f_2 f_3\left(d\tau^2+\sum_i\sigma_i^2/f_i^2\right).
$$

For clarity, its anti-self-dual orthonormal-frame forms are

$$
\Omega_i=f_j f_k\,d\tau\wedge\sigma_i-f_i\,\sigma_j\wedge\sigma_k.
$$

Their exterior derivatives vanish precisely because $`\dot f_i=f_j f_k`$. A closed orthonormal quaternionic triple is parallel. Indeed the induced skew connection has three one-form entries and the equations $`\sum_j\omega_{ij}\wedge\Omega_j=0`$ force them all zero by applying the Hodge star and the quaternion identities. Hence the metric is Ricci flat with self-dual curvature in this orientation. This also checks the determinant factor in the frame prescription.

Set $R^2=4v$, $`R_0^2=4a`$, $`W=1-R_0^4/R^4`$. Using $dR/d\tau=2u^2/R$ gives

$$
g=\frac{dR^2}{W}+\frac{R^2}4(\sigma_1^2+\sigma_2^2+W\sigma_3^2).
$$

The range is exactly $`R_0<R<\infty`$. Infinity has infinite radial distance. Near the bolt take $`s^2=R_0(R-R_0)`$. The normal part is $`ds^2+s^2(d\psi+\cos\theta\,d\varphi)^2`$ to leading order, with smooth even corrections in $s$ to the radial and angular coefficients in polar form. The $`SO(3)`$ period $2\pi$ removes the conical singularity. Adding the zero section of the circle bundle's associated disk bundle gives the complete Eguchi–Hanson space. The bolt is a totally geodesic two-sphere of area $`\pi R_0^2=4\pi c\rho^2`$, so the metric is nonflat and the scale survives up to isometry. Translation changes the choice of radial origin only. Global color orientation disappears. No quotient was applied to the original charge integral.

Sources for the [operator copy and winding issue](https://arxiv.org/abs/2205.02136), [volume-preserving frames and Nahm systems](https://arxiv.org/abs/hep-th/9610069) and [Eguchi–Hanson geometry](https://homes.luddy.indiana.edu/hansona/papers/EguchiHanson-AnnPhys1979.pdf). The new step here is the specified two evaluations of the same radial bracket expansion, including the polarization and global interval matching.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
