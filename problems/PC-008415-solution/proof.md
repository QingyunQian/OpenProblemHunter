# A scalar-dressed trial spinor for the slow cubic branch

Put $`d=\Delta_-`$, $`D=3-d`$, $`\nu=D-d`$. In units $`8\pi G=L=1`$, with empty AdS assigned zero energy, I obtain

```math
\boxed{\quad E_f\ \ge\ \frac{d\nu}{3}(f+s)
      \int_{S^2}|\alpha|^{3/d}d\Omega .\quad} \tag{1}
```

This holds for **each** globally available lower-branch parameter $`s`$. Hence $`f\ge-s_c`$ suffices, including equality even if the supremum $`s_c`$ is approached only by a sequence. A global branch alone does not remove the boundary-potential condition from this argument. For $`f+s<0`$ the right side is not a uniform lower bound.

Here are precise sufficient hypotheses. Use the Einstein-scalar action with bulk Lagrangian $`\mathcal R/2-(\nabla\phi)^2/2-V(\phi)`$. Take $`V(0)=-3`$, $`V'(0)=0`$, $`V''(0)=d(d-3)`$, smooth with a Taylor expansion through the required orders, and a global real $`C^2`$ solution $`P_s`$ as specified in the question, with the expansion differentiable. The same $`s`$ is available on both half-lines. Assume $`1/2<d<1`$, $`d\ne3/5,3/4`$. Use smooth complete spin initial data satisfying the constraints, with a compact interior, no inner boundary, and the usual differentiable asymptotically global AdS end with round, static boundary metric and scalar coefficients obeying the stated mixed condition. More precisely use a geodesic collar with the ordinary power expansions through response order and their differentiated estimates. The data can be taken on a constant boundary-time slice of this collar. No spherical symmetry or time symmetry of the fields is assumed. Additional boundary terms from excisions are outside the claim.

The issue raised in [Holographic Time Crystals vs Penrose, Sec. 3.2](https://arxiv.org/pdf/2502.01723) is whether odd nonlinear powers obstruct the spinor bound of [Faulkner, Horowitz and Roberts](https://arxiv.org/pdf/1006.2387). The argument below uses a trial spinor to compute the charge. Its correction to a Witten spinor is handled by a bulk norm, so one need not discard potentially divergent terms in a formal spinor expansion.

## 1. The same local function controls the counterterms and the radial warp

Use $`g=du^2+h_{ab}dx^a dx^b`$, $`r=e^u/2`$, so the reference metric on a constant-time slice is $`du^2+F^2 d\Omega^2`$, $`F=\sinh u`$. Write $`N_0=\cosh u`$. A term of weight $`w`$ is of order $`r^{-w}`$ in relative frame components. Define

```math
P_0(\phi)=1+\frac d4\phi^2+\sum_{3\le n<3/d}p_n\phi^n
```

by solving $`2P_0'^2-3P_0^2=V`$ through all scalar powers of weight below three. The multiplier of $`p_n`$ is $`2(nd-3)`$. In particular $`p_3=g_3/[6(d-1)]`$. There is no undetermined local analytic coefficient at weight three. All odd terms below that weight are included. By hypothesis,

```math
P_s-P_0=-\frac{s d\nu}{6}|\phi|^{3/d}+o(|\phi|^{3/d}).
```


Write $`K=h^{-1}\partial_u h/2`$ and let $`K_{\rm AdS}`$ refer to the same round collar. The useful estimates are

```math
K=K_{\rm AdS}+(P_0-1)I+O(r^{-3}),\qquad
 \partial_u\phi+2P_0'(\phi)=-\nu\beta\,r^{-D}+o(r^{-D}). \tag{2}
```

To verify the recursion, the tangential Einstein and scalar equations are

```math
\partial_u K+(\operatorname{tr}K)K
 =\operatorname{Ric}(h)-d_{\!x}\phi\otimes d_{\!x}\phi-VI,\qquad
 \partial_u^2\phi+(\operatorname{tr}K)\partial_u\phi+\Box_h\phi=V',
```

where one index on the right of the first equation is raised with $`h`$. Dropping boundary derivatives, $`K=P I`$, $`\partial_u\phi=-2P'`$ solve these equations by the superpotential identity. Boundary curvature first contributes the universal vacuum weight-two term. Its scalar corrections and tangential scalar stresses have weight at least $`2+2d>3`$. In the scalar equation curvature and boundary derivatives first affect weight $`2+d>D`$. Hence the local flow fixes all the indicated lower forced terms. Explicitly the scalar indicial roots are $`d,D`$, and the trace-free and trace metric evolution for deviations of $`K`$ has leading homogeneous weights three and six respectively. Thus below weight three no homogeneous metric deviation is missed. The independent scalar term is $`\beta r^{-D}`$, giving $`(-D+d)\beta`$ in (2). Its first metric effect has weight $`d+D=3`$. This counting also explains the two excluded resonances.

Choose $`\omega(\infty,x)=0`$ and $`\partial_u\omega=P_0(\phi)-1`$. On a time slice the cut metric is

```math
g_{AB}=F^2 e^{2\omega}(q_{AB}+O(r^{-3})),\qquad
 \omega=O(r^{-2d}),
```

where $`q`$ is unit round. The lapse is $`N=N_0 e^\omega(1+O(r^{-3}))`$. The frame components of the slice extrinsic curvature are $`O(r^{-1-2d})+O(r^{-3})`$, since the boundary is static and a frame time derivative costs one weight. The shift is negligible in the finite charge. Let $`k`$ denote the trace of the outward second fundamental form of the cut in the slice.

## 2. Hamiltonian normalization

Take the Dirichlet action with Gibbons–Hawking term and local counterterm density $`-2P_0-\mathcal R[h]/2`$ on the radial boundary. No additional finite scalar functional is included in this scheme. The outward scalar variation is $`-\partial_u\phi-2P_0'`$, so the finite scalar boundary variation at fixed boundary metric is $`\nu\beta\,\delta\alpha`$ by (2). The gravitational variation has no extra source term for fixed boundary metric because the local stresses through weight below three cancel by (2). Consequently adding the finite boundary action $`-\nu W(\alpha)`$ with $`W'=\beta`$ implements the mixed variational problem. Its stress adds $`+\nu W`$ to the energy density. For the stated condition $`W=f d|\alpha|^{3/d}/3`$.

In particular the boundary time Hamiltonian is

```math
E_f=E_0+\nu\int W\,d\Omega,\qquad
 E_0=\lim_{u\to\infty}\int dA\, N
 \left[-k+2P_0+\frac{1}{F^2}\right]. \tag{3}
```

Here $`E_0`$ denotes the Dirichlet stress expression evaluated on the given data. Indeed variation of the radial metric gives $`(\operatorname{tr}K)h_{ab}-K_{ab}-2P_0h_{ab}+G_{ab}[h]`$. Its time-normal component is the displayed bracket up to terms vanishing in the integral. The intrinsic Einstein term gives half the cut scalar curvature plus terms quadratic in cut time curvature, hence $`1/F^2+O(r^{-2-2d})+O(r^{-4})`$. These errors vanish after multiplication by $`N\,dA`$. The boundary stress generates boundary time translations by the on-shell metric variation, with the scalar variation canceled by $`W`$. Equivalently its flux vanishes since $`\delta\beta\wedge\delta\alpha=0`$. This specifies the same energy zero and boundary scheme in (1) and (3).

## 3. Positive spinor charge without a formal correction expansion

Use spatial Hermitian gamma matrices, anti-Hermitian $`\gamma^0`$, the spacetime spin connection restricted to the slice and

```math
\widehat\nabla_i=\nabla_i+\tfrac12 P_s\gamma_i,\quad
 \mathscr D=\gamma^i\widehat\nabla_i,\quad
 L_\phi=\gamma^\mu\partial_\mu\phi-2P_s'.
```

The integrated Witten–Nester identity in these units is

```math
\int_{\partial\Sigma}\operatorname{Re}
 \langle\psi,(\widehat\nabla_u-\gamma_u\mathscr D)\psi\rangle\,dA
 =\int_\Sigma\left(|\widehat\nabla\psi|^2-|\mathscr D\psi|^2+
               \tfrac14|L_\phi\psi|^2\right)dV. \tag{4}
```

This is the usual square completion using the constraints, as in [Amsel and Marolf, (6.2)–(6.9)](https://arxiv.org/pdf/hep-th/0605101), with their spin connection function $`P_s/2`$ and the Dirac square retained before imposing the Witten equation.

In a radially parallel frame let $`\chi`$ be reference unit-sphere spinor data with $`\nabla_A^q\chi=-\gamma_A\gamma_u\chi/2`$. Take the complete orthonormal set obtained from constant Cartesian spinors restricted to the sphere. Transport frames by the asymptotic metric identification. On the end set

```math
\psi_*=e^{\omega/2} T\chi,\qquad T=e^{-u\gamma_u/2},
```

extending smoothly with a cutoff in the interior. For $`\omega=0`$ on exact AdS these are the hyperbolic Killing spinors. The dressing is important when $`4d\le3`$.

In fact $`\widehat\nabla\psi_*`$ and $`L_\phi\psi_*`$ are in $`L^2`$. To see the cancellation, the growing component has $`\gamma_u=-1`$ and magnitude $`O(r^{1/2})`$. Its radial derivative correction $`\omega'/2`$ cancels $`(P_0-1)\gamma_u/2`$. In angular frame derivatives the shape correction is $`(P_0-1)\gamma_A\gamma_u/2`$, canceling the corresponding superpotential term there. The smaller spinor component costs an extra weight one. The intrinsic angular connection changes, derivatives of $`\omega`$ along the cut, and slice time curvature cost at least $`1+2d`$ or three. Thus $`\widehat\nabla\psi_*=O(r^{1/2}(r^{-1-2d}+r^{-3}))`$. By (2) the scalar square root is $`O(r^{1/2}(r^{-D}+r^{-1-d}))`$. Both are integrable in square with volume $`O(r^2)du\,d\Omega`$, precisely using $`d>1/2`$ and $`D>3/2`$.

For clarity, the Dirac correction can be solved in unweighted $`H^1`$. Up to the real scalar multiplication $`3P_s/2`$, $`\mathscr D`$ is formally skew-adjoint: the slice Dirac operator is skew and the extrinsic trace term is a real multiple of $`\gamma^0`$. Its adjoint is therefore minus the operator for $`-P_s`$. Outside a compact set the real part estimate from $`P_s\to1`$ controls the $`L^2`$ norm by the Dirac norm, also for the adjoint. The compact-support identity (4), valid also with $`-P_s`$, controls first derivatives modulo the $`L^2`$ norm. A cutoff and compact Rellich embedding give closed range up to finite kernel. The maximal $`L^2`$ graph domains lie in $`H^1`$ by local ellipticity and the same estimates on exhaustion cutoffs of bounded gradient. Any kernel spinor is supercovariantly parallel by (4) and density. It must vanish: along outward radial rays its norm cannot decay faster than $`e^{-(1/2+o(1))u}`$ by the parallel equation, inconsistent with square integrability for a nonzero spinor on a patch. This also excludes the adjoint kernel. Hence there is $`\zeta\in H^1`$ with $`\mathscr D\zeta=-\mathscr D\psi_*`$.

The right side of (4) for $`\psi_*+\zeta`$ equals that for $`\psi_*`$, since this holds first for compactly supported corrections and then by $`H^1`$ approximation and the integrability just proved. The corrected right side is nonnegative. Thus the **trial** surface integral has nonnegative limit, without any assumption that pointwise boundary terms of a formal spinor correction vanish.

## 4. Compute the surface term

Take twice the average over the reference orthonormal spinors. The volume argument makes this sum nonnegative. The radial derivatives drop from (4), leaving $`-\gamma_u\gamma^A\widehat\nabla_A`$. The shape and $`P_s`$ terms give $`-k/2-P_s\gamma_u`$. Since the normalized traces of $`T^2`$ and $`T\gamma_u T`$ are $`N_0`$ and $`-F`$, respectively, the result is

```math
Q_s=\lim_{u\to\infty}\int dA\left[
 -k e^\omega N_0+2P_s e^\omega F+\frac{2}{F}\right]\ge0. \tag{5}
```

For the intrinsic angular term use $`T\gamma_A T=\gamma_A`$ and the reference equation for $`\chi`$. The $`e^\omega`$ in the bilinear cancels the inverse angular frame factor, giving $`2/F`$ up to $`O(r^{-4})`$. The angular spin connection difference is a tangential bivector and has zero contracted trace with $`\gamma_u\gamma^A`$. Scalar prefactor gradients give zero real part. Slice extrinsic curvature terms also have zero averaged trace by the single time gamma. These statements hold without assuming constant $`\alpha`$.

Finally (2) gives $`-k+2P_s=O(r^{-2})`$, so the lapse can be replaced as in (3). The difference

```math
2/F+2P_s e^\omega(F-N_0)-e^\omega N_0/F^2
 =O(r^{-3})+O(r^{-1-2d})
```

vanishes after area integration. Therefore

```math
Q_s=E_0+\lim\int dA\,2N(P_s-P_0)
 =E_0-\frac{s d\nu}{3}\int|\alpha|^{3/d}d\Omega .
```

Together with (3) this proves (1). The mechanism is that every local cubic, quartic and quintic contribution below weight three occurs in **both** charges via the same $`P_0`$. No parity assumption on $`V`$ entered. Logarithmic resonances and necessity of the sufficient boundary inequality are not claimed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
