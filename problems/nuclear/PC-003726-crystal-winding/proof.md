# PC-3726 · Color compensation and a pinned-boundary vortex comparison

**Partial result.** Fixed-phase model only. No equilibrium for an isolated rotating sample or dependence of the splitting on transverse pairing structure has been established.

The review identified the no-flow counterexample. I retain the compensation test, give a boundary-energy realization of the fixed trace and reproduce the opposite-sign control.

## Not every crystal carries baryon circulation

Take the conventional spin-zero antitriplet matrix $\Phi_{ai}(\mathbf x)$ with color row and flavor-pair column, normalized so that a quark has baryon charge $1/3$. Under baryon angle $\beta$ and an antitriplet color matrix $G\in SU(3)$ it transforms by $e^{2i\beta/3}G\Phi$. I assume no additional order parameter breaking baryon symmetry. Color matrices below act in this representation.

For the two active stars of [the crystal calculation](https://arxiv.org/pdf/hep-ph/0702021), take
$$
 \Phi=\operatorname{diag}(0,\Delta_2 f_2(\mathbf x),\Delta_3 f_3(\mathbf x)).
$$
The functions are the full plane-wave sums for either CubeX or 2Cube45z. For **every** $\beta$, the one constant transformation
$$
 G=\operatorname{diag}(e^{4i\beta/3},e^{-2i\beta/3},e^{-2i\beta/3})
$$
compensates the baryon rotation everywhere, including at nodes, without moving the lattice or changing a derivative. Diagonal neutralizing color backgrounds are preserved too. Thus picking phases of these gaps does not establish physical baryon breaking. In particular I disagree with the superfluid inference in the rigidity paper **when applied to this strict truncation**. Its elastic response and the possibility of dislocations are separate matters.

More generally, a common fixed proper color subspace permits compensation by choosing the determinant on its complement. Pointwise rank alone need not suffice in the presence of gradients and gauge backgrounds. Conversely a nonzero determinant anywhere transforms with $e^{2i\beta}$ and rules out continuous compensation at fixed spatial point. The physical baryon angle is modulo $2\pi$ on gauge singlets. The full-rank order leaves the $\mathbb Z_2$ subgroup. An arbitrarily small additional condensate can change this conclusion.

## A specified crystalline superfluid

For the requested comparison when both defects exist, take locked diagonal gaps with common nonvanishing layered amplitude $v(z)=v_0(1+\epsilon\cos Qz)$, $0<\epsilon<1$, and phases $\theta_i$. Hold the layer displacement fixed, impose an azimuthal bias about $z$ and take an integral number of periods. This is a uniaxial, three-flavor London model, with translations broken by the modulus. Include no dislocations. No translation can compensate the determinant phase of this real positive pattern. This is a comparison crystal, not a claim about the ground state of QCD.

Let $\Theta=\sum_i\theta_i$. The phase manifold including color rotations is $U(3)$, with determinant inducing an isomorphism on $\pi_1$ since $SU(3)$ is simply connected. For a diagonal representative take windings $n_i\in\mathbb Z$, $m=\sum_i n_i$. The average phase has circulation $2\pi m/3$. In velocity units multiply by the conversion factor from pair-phase gradient to velocity, for example $1/(2\mu_q)$ at small velocity and quark chemical potential $\mu_q$ in natural units. A common-phase vortex has $m=3$.

In the limit of negligible color penetration length outside regulated cores, minimize the transverse energy
$$
 \frac{3K(z)}2\sum_i|\nabla\theta_i-a_i-\mathbf u/3|^2,\qquad
 \sum_i a_i=0,\qquad \mathbf u=\gamma\,\mathbf e_z\times\mathbf x ,
$$
where $K(z)=K_0[v(z)/v_0]^2$ and $\gamma$ is the bias coefficient in determinant-gradient units. Longitudinal twists cost positive energy. Minimization gives $a_i=\nabla\theta_i-\nabla\Theta/3$ and the remaining energy density $K(z)|\nabla\Theta-\mathbf u|^2/2$. These are the diagonal color connections including the gauge coupling. They are flat outside cores and have integrated fluxes $2\pi(n_i-m/3)$, with common holonomy $e^{-2\pi i m/3}$ up to orientation convention. The three elementary representatives $n=e_i$ sum to zero color flux. A color rotation conjugates the flux. The integer representative $(1,1,1)$ needs none.

## Straight vortex solution with a common outer boundary

Use a disk of radius $R$ in each transverse plane. Fix $\theta_i=\arg w$ on the boundary, where $w=(x+iy)/R$. Use the same renormalized point-core prescription for all configurations. For each column with vortex center $z_i$ in the **unit disk**, take
$$
 \theta_i(w)=\arg[(w-z_i)(1-\bar z_i w)] .
$$
The second factor never vanishes in the disk, and on the unit circle the product is $w|1-\bar z_i w|^2$. These phases have the prescribed windings. They minimize the exterior phase problem for fixed centers since the determinant phase is harmonic off the cores, the imposed bias field is solenoidal and the extra single-valued Dirichlet variation has nonnegative gradient energy. The same configuration solves every slice. The longitudinal energy vanishes. The \(z_i\) are transverse positions, unrelated to the axial coordinate $z$.

Group coincident centers into charges $q_i$ summing to three. Restrict to defects with positive circulation in this sector. Normalize by $\pi\int K(z)\,dz$, write $L=\log(R/\xi)$ with common microscopic cutoff $\xi$, and $b=\gamma R^2$. Use logarithmic core subtraction with finite core constants $e_q$ in these units. This defines the point-vortex model. Up to common terms the biased energy is
$$
 E=L\sum_i q_i^2-2\sum_{i<j} q_iq_j\log|z_i-z_j|
 -\sum_{i,j}q_iq_j\log|1-\bar z_i z_j|
 +b\sum_i q_i |z_i|^2+\sum_i e_{q_i}.
$$
For example, use the log modulus of each product as a stream function. On the outer circle its outward radial derivative is 1 and its mean is zero, by the disk log expansion. Green's identity on the punctured disk then gives each center's regular part with a minus sign, including both image cross terms. The divergent self log is replaced by $L$. For the bias cross term the angular integral of $\partial_\varphi\Theta$ is $2\pi$ times the enclosed winding. Radial integration gives $-b\sum q_i(1-|z_i|^2)$, with the same constant $-3b$ for every competitor. This gives a radial penalty under the specified bias.

## Which class wins

Set $L=12$ and $e_q=q e_1$, dropping the common constant. The image term is nonnegative since it equals $\sum_{k\ge1}|\sum_i q_i z_i^k|^2/k$. A triple core is minimized on axis with energy 108. A double plus a single costs at least $60-4\log 2>57.22$. For three separated centers set $S=\sum |z_i|^2/3$. Their three squared separations sum to at most $9S$. The arithmetic-geometric mean bound gives
$$
 E\ge 3L-3\log(3S)+3bS\ge 3L+3+3\log(b/3).
$$
For $b>1$ an equilateral triangle of radius $1/\sqrt b$ achieves the last bound plus just $-3\log(1-b^{-3})$ by the image series. At $b=16$ the true split minimum lies in **[44.02192,44.02267]**. It exists in the interior because the image term diverges at the boundary and the pair term diverges at coincidence. In particular all minimizers here have three separated unit windings. The bound does not need an assumption of exact triangular symmetry of the minimizer. The gap to a double core even tolerates a reduction of 13 units in $e_2-2e_1$ at these parameters.


## What the wall does

The disk is a fixed-trace variational problem. For instance an exterior phase source with boundary energy $J\int_{\partial D}\sum_i(1-\cos(\theta_i-\arg w))\,ds$ penalizes trace deviations and in the hard pinning limit fixes the three traces modulo $2\pi$. In any bounded-penalty family the mismatch of the unit phasors goes to zero in boundary $L^2$ by the chord identity. Such a source may exchange current. This is a mathematical boundary control, with no assertion that a QCD sample supplies one.

Indeed the boundary value of the log modulus for one core is $\log|1-\bar z_i w|^2$. Its tangential derivative gives minus the normal derivative of the phase by Cauchy–Riemann. It is generally nonconstant, so the wall is permeable. For no normal current replace the product by $(w-z_i)/(1-\bar z_i w)$, whose modulus on the circle is one. This reverses the image energy. For the same radius-$1/4$ equilateral triangle one obtains $39+3\log(16/3)+3\log(1-16^{-3})\simeq44.02120$, below the pinned lower bound. The negative self-image can diverge to minus infinity as a core approaches the wall in that point model. No absolute minimizer in a closed rotating container follows.

In the straight, full-rank example $K(z)$ supplies an overall multiplier. The splitting comparison therefore does not identify any effect of a transverse crystal pattern. The rank and compensation test addresses a separate question about symmetry. Finite penetration, transverse modulation and boundary escape are unresolved.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003726/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13725#issuecomment-8206185954) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/nuclear/PC-003726-crystal-winding) · [Sources and checks](README.md)
