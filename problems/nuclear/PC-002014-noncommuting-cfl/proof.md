# PC-2014 · An inertia obstruction for weak neutral gluon condensates on a regular gapless branch

**Partial result.** A local obstruction only. The screening input is from the published neutral NJL calculation. I do not establish an obstruction at finite amplitude outside the ball or exhibit a stable microscopic solution.

The freely adjusted sixth-order completion is withdrawn as evidence for dense QCD. The new obstruction uses the same untruncated potential on the neutral and spatial directions. It does not assign Wilson coefficients after choosing a condensate.

## Input and domain of the obstruction

Use a gauge-fixed homogeneous thermodynamic potential $W(A,\xi)$ including the Yang–Mills term. The coordinates $\xi$ include all independent gap amplitudes and chemical potentials for the neutrality constraints, after removing exact redundant directions. Impose **all** $W_\xi=0$, with the chemical potential equations expressing vanishing charges. One must not minimize in the chemical potentials. Let $(0,\xi_0)$ be an isotropic solution. The mixed spatial-scalar Hessian vanishes there by rotations. Work in fixed units with canonical spatial coordinates and fixed Euclidean coordinates for $\xi$.

As a concrete screening input, take [Fukushima, Fig. 14 and Sec. III](https://arxiv.org/pdf/hep-ph/0506080#page=14), $\mu=500$, cutoff 800, zero-stress reference gap 25, $T=0.5$, $M_s^2/\mu=100$, all energies in MeV. This is inside the reported negative 1,2 screening region at that temperature and below the reported endpoint of the coupled solution. I use **only the sign** from the published calculation, not a precision mass extracted from pixels. The additional regularity hypothesis below is explicit. I have not reconstructed the numerical gap/charge Hessian from that figure.

## Full-potential test

Assume $W$ is twice continuously differentiable and the reference block $B_0=W_{\xi\xi}$ is invertible. Put $b=\sigma_{\min}(B_0)>0$. Let $U$ be a physical spatial subspace on which $W_{AA}\le-a I$, $a>0$, at the reference. One may choose the negative color pair for a spatial polarization. Denote the full Hessian by $H$ and $\delta=\|H(A,\xi)-H(0,\xi_0)\|_2$. Then
$$\delta<\min(a,b)\quad\Longrightarrow\quad
 n_-\big(W_{AA}-W_{A\xi}W_{\xi\xi}^{-1}W_{\xi A}\big)\ge\dim U.$$

Indeed, if $q$ eigenvalues of $B_0$ are negative, its perturbed block still has exactly $q$ by the singular gap. On the direct sum of $U$ and the negative eigenspace of $B_0$ the original quadratic form is at most $-\min(a,b)$ times the squared norm. This subspace stays negative. Completing the square in $\xi$ splits the inertia of $H$ into the inertia of its nuisance block and that of the displayed Schur complement. The latter is exactly the constrained Hessian by differentiating $W_\xi(A,\xi(A))=0$. Thus any stationary spatial solution within the ball retains a negative homogeneous mode. A positive gradient penalty cannot repair the zero wave vector. No restriction on commutators or alignment of the fields is needed. The bound can be sharp for general blocks. Starting from $-I_2$ add a unit rank-one projector with nonzero first component. The scalar second block remains negative but the profiled eigenvalue becomes zero at norm one.

## A source-space sufficient condition

If $\|\nabla^3W\|\le C$ throughout the straight segment from the reference, it suffices to have $\|(A,\xi-\xi_0)\|<\min(a,b)/C$. This uses the actual shifted gaps and charges, not their frozen values. On a smooth neutral branch with $\|W_{\xi\xi}^{-1} W_{\xi A}\|\le L$ along a radial path it suffices that $|A|\sqrt{1+L^2}<\min(a,b)/C$.

For example, for an affine Hermitian Nambu Hamiltonian of dimension $d$ with unit-direction source norm bounded by $M$, the regulated term $-(T/2)\sum_n\int\log\det(i\omega_n-H_{\rm NG})\,d^3p/(2\pi)^3$ has third derivative bounded by
$$
 dM^3\frac{\Lambda^3}{6\pi^2}\frac{7\zeta(3)}{4\pi^3 T^2}.
$$
The two cyclic orderings after three derivatives cancel the prefactor one half in the bound. Each resolvent norm is at most $1/|\omega_n|$ and the odd-frequency sum gives the stated factor. Add bounds for any non-loop, counterterm and other sectors separately. Finite temperature is important. This does not provide a zero-temperature estimate through gap closing. Without measured $b$ and full derivative bounds there is no numerical exclusion radius claimed. A finite-amplitude solution may evade the test. The archived designed completion cannot decide that question.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002014/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13761#issuecomment-8206591897) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acb45afed8ab6c843c6cab5e6b743c42dc98842/problems/nuclear/PC-002014-noncommuting-cfl) · [Sources and checks](README.md)
