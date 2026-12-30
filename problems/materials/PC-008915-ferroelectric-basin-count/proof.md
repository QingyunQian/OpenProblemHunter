# PC-8915 · Exact basin counts and a log-fit obstruction for two homogeneous BaTiO3 potentials

**Partial result.** Complete model-specific counterexamples in these homogeneous polar spaces. Partial answer to the broader crystal-class question. No classification of crystal classes is claimed.

Liebsch and Sobolev already report coexistence for the Li potential. The increment is the off-axis exclusion for both fits, a sharp approximation obstruction and an explicit extra condition for extinction.

## Relation to prior coexistence data

[Liebsch and Sobolev](https://arxiv.org/pdf/2005.06663) already report the 388–402 K paraelectric–tetragonal coexistence window using Li et al. I do not claim its discovery. The additional work is to exclude all other minima, including low-symmetry orientations, across a specified temperature interval in both fits and derive the sharp uniform log-error obstruction for their symmetry-quotiented counts. The two mixed eighth-order coefficients have been corrected against [Table V](https://arxiv.org/pdf/0706.3261). They vanish on axes but enter the crucial off-axis exclusion.

## Model-specific answer

No universal exponential follows from converged sampling. In a fixed, homogeneous, zero-field BaTiO₃ polar-mode search space at zero applied pressure, the count on heating is **1 → 2 → 1** in each of two independently parameterized thermodynamic potentials. The first step creates a new minimum. This matters even for a smooth empirical interpretation of the proposed law. In particular, the failure does not rely merely on integrality.

The exact count in $380\le T\le410$ K is
\[
 C(T)=1+{\bf1}_{T_0<T<T_f}.
\]

| potential | $T_0$ (K) | $T_f$ (K) |
|---|---:|---:|
| Bell–Cross, sixth order | 381 | 394.97799 |
| Li et al., eighth order | 388 | 401.85284 |

These are limits of local stability in the specified fitted potentials. They are not proposed as precise experimental spinodals. At 380, 390 and 410 K both models give counts 1, 2 and 1, respectively, within the crystalline regime. No straight line through the logarithmic counts exists even on this subinterval, so none extends through melting and onward to a prescribed intercept. Any affine approximation to the three log counts has maximum absolute error at least $(\log 2)/2$. Indeed the middle fitted value is a convex combination of the two fitted endpoints. A constant at half the peak attains the bound. Thus even the best uniform multiplicative fit incurs a factor of at least $\sqrt2$. The existence of one basin on a solid-state plateau says nothing about a unique temperature above melting.

## Search space and data

Take a single perovskite cell, allowing the full three-component homogeneous polar distortion, with strain relaxed at fixed zero stress. The coordinates $P_i$ are the polarization components (C/m²) of the uniform polar displacement mode. Use the zero-field Devonshire single-domain Gibbs potentials in Eq. 22 and Table V of the BaTiO₃ reference, in its SI and kelvin convention. This is a structural effective free energy with stable coordinates eliminated. In a displacement parametrization the polar effective charge converts the three mode coordinates locally to $P_i$. A smooth invertible change of these coordinates preserves minima. If the remaining coordinates $w$ relax to a unique stable local branch $w_*(P)$, then
\[
 G(P,w)\ge G(P,w_*(P))
\]
locally with equality only on the branch. Thus minimizing along that branch preserves strict local minima of the structural problem in its neighborhood. Equivalently one can retain strain explicitly by adding a positive quadratic elastic penalty about its polarization-dependent relaxed value. This leaves the count unchanged.

The fixed structural space here excludes other cell sizes, domain walls and unrelated reconstructive packings. The numerical result is about published finite-temperature potentials in this space. It is not an ab initio enumeration of all packings of BaTiO₃. A counterexample in a fixed space suffices to test a putative general law for fixed spaces. The general argument below also specifies when the same obstruction persists in a larger space.

Count strict local minima, including metastable ones, once modulo parent cubic symmetry and sign. No temperature-dependent lifetime cutoff is used. Write $(x,y,z)=(P_1^2,P_2^2,P_3^2)$ and $x_i$ for these three variables. In units of $10^9$ J/m³ the potential is
\[
 G=\sum_i(Ax_i+B x_i^2+D x_i^3+H x_i^4)
 +\sum_{i<j}(C_2 x_i x_j+J x_i^2 x_j^2)
 +\sum_{i\ne j}(E x_i^2 x_j+I x_i^3 x_j)
 +xyz[F+K(x+y+z)].
\]
Here $C_2$ denotes a coefficient, distinct from the basin count. In the order $A,B,C_2,D,E,F,H,I,J,K$ the data are

* Bell–Cross: $.000334(T-381),-2.045+.00469T,.323,24.45-.0552T,4.47,4.91,0,0,0,0$.
* Li et al.: $.0004124(T-388),-.2097,.7974,1.294,-1.950,-2.5,38.63,25.29,16.37,13.67$.

## Completeness of the count

Permutation symmetry allows $x\ge y\ge z\ge0$. At fixed $u=x+y$ and fixed $z$, differentiate in $r=xy$. The result is
\[
 W=C_2-2B+(E-3D)u+(F-2E)z
 +(I-4H)u^2+2(J-2I+2H)r+(K-3I)uz+(K-2J)z^2 .
\]
Equivalently $G_x-G_y=-(x-y)W$. If $y>0$ and $W>0$, shifting a little from $y$ to $x$ decreases $r$ and the energy, even for $x=y$. This excludes a local minimum. On an axial stationary solution $x>0,y=z=0$, $W>0$ gives $G_y=G_z=xW>0$, the required transverse stability in the original mode coordinates.

**Sixth order.** At any stationary point with $x>0$,
\[
 0=G_x\ge A+2Bx+3Dx^2+C_2(y+z).
\]
The quadratic part including $A$ is positive and increasing from $x=.06$ onward. Completing the square gives $C_2(y+z)\le B^2/(3D)-A<.024 C_2$. Consequently $W\ge C_2-2B-6(.084)>0$ because both angular coefficients of $u,z$ exceed $-6$. All the inequalities hold throughout the interval, checked by exact polynomial sign tests in the verifier. This rules out every off-axis minimum and proves transverse stability for axial stationary points.

**Eighth order.** For $y>0$, stationarity implies $G_y=0$. The following bound also applies at $y=0$:
\[
 G_y\ge A+b(x+z),\qquad
 b=C_2+2B-(E+F/2)^2/(4I)-E^2/(3I)>.2266 .
\]
Indeed $2By\ge2B(x+z)$, $F xz\ge F(x^2+z^2)/2$, and the other potentially negative terms combine into $(E+F/2)(x^2+z^2)+2Ey(x+z)$. Complete squares against $I(x^3+z^3)+3Iy^2(x+z)$. The remaining terms are nonnegative. Hence $x+z\ge.016$ gives $G_y>0$ even at 380 K. In the other case $u<.032$ and $z<.016$. Here $K-3I=-62.20$ is negative. Retaining this term at its most adverse box value, also using $K-2J=-19.07$ and dropping nonnegative contributions, gives
\[
 W\ge1.2168-5.832(.032)-129.23(.032)^2-62.20(.032)(.016)-19.07(.016)^2>.860 .
\]
Thus off-axis minima are again impossible, and either bound proves transverse stability at an axial stationary solution.

**Axial and central points.** At zero the origin is a strict minimum exactly for $A>0$. At equality the negative axial quartic rules it out. For the axial branch put $t=|P|^2>0$. The derivative in $t$ is
\[
 d(t)=A+2Bt+3Dt^2+4Ht^3.
\]
Since $B<0,D>0,H\ge0$, $d$ has a single minimum on the positive half-line and grows to positive infinity. Only its larger positive zero can be a local minimum of the potential. A double zero at the fold is not a local extremum. The discriminant has exactly one temperature root between 380 and 410 for each model. The script isolates it using rational polynomial arithmetic. At 390 K there are two positive simple roots, and at 410 K none. For $A\le0$ a positive upcrossing always exists. Root continuity and the sign at 0 now give precisely the table above, including the endpoint convention. All nonzero axial minima are symmetry copies. Exhausting stationary types eliminates any need to infer convergence from random search frequencies.

## Sufficient conditions beyond the two potentials

More generally, for a smooth family of free energies on a compact structural domain with no escape of stationary points across its boundary, isolated nondegenerate stationary orbits persist locally by the implicit function theorem (remove rigid zero modes first). Compactness excludes new ones away from the old neighborhoods. The finite resolved count is locally constant between changes of stability. An exact nonconstant exponential is already impossible on any such interval. This observation alone would allow a useful approximate trend in a large space with many small steps.

A stronger obstruction occurs for a first-order displacive transition with a newly stable high-symmetry basin while the symmetry-broken one survives, followed by extinction of the latter. The signs $B<0,D>0,H\ge0$, an upward crossing of $A$ and transverse stability do not by themselves guarantee extinction. Write $t_*(T)>0$ for the unique positive root of $2B+6Dt+12Ht^2=0$. The minimum of the axial derivative is $A-3Dt_*^2-8Ht_*^3$. Require this difference to cross from negative to positive exactly once after the origin stabilizes, with no return crossing. Assume the origin has only its one stability change, the axial upper branch remains transversely stable up to the fold and there are no extra changing orbits. This ensures extinction and the asserted sequence. For the review example $B=-1,D=1,H=0$, the required threshold is $1/3$, never reached by $0.3\tanh(T-T_0)$. If unrelated basins persist, their constant count $m$ changes the sequence to $m+1,m+2,m+1$ and the log-error bound to $\tfrac12\log[(m+2)/(m+1)]$. This also covers a larger crystal space with no compensating bifurcations. Additional structures can hide such a signal in a coarse fit. Approximate linearity in a many-basin material can therefore be an empirical observation without being a law of equilibrium basin counts.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008915/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14040#issuecomment-8208940860) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0fc2e300045d23f3468b9a744f9c63ba40209ba0/problems/materials/PC-008915-ferroelectric-basin-count) · [Sources and checks](README.md)


I thank [the independent community reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/14040#issuecomment-8195741864) for flagging the two coefficient errors and the extinction condition. I use the rounded 388 K convention of Wang et al., Table V, throughout, rather than converting the original Li temperature of 115 °C to 388.15 K.
