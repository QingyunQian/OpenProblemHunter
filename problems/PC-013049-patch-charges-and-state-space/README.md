# PC-13049 | A patch obstruction and the Hilbert space of the residual constraints

**Result.** Under zero spatial surface charges there is no regular perturbative lift of the ordinary expanding-patch particle S-matrix with charge-free gravitational dressing. Even replacing invariant Fock vectors by a positive group-averaged Hilbert space loses radial packet data, including data at zero center-of-mass momentum. We give the averaging map explicitly. This answers the obstruction alternative under specified assumptions.

## 1. Boundary problem

Use the full spatial $\mathbb R^d$ slices of the flat expanding patch, $d\ge3$. Assume the background solves the equations, the scalar has zero classical profile, and use a positive-mass free scalar sector with BD phase convention. Require the following.

1. The variational problem and symplectic form admit the patch translations and simultaneous dilation of conformal time and spatial coordinates as gauge transformations. All their spatial surface charges and variations vanish through quadratic order, including the term linear in the second-order metric. There is no extra corner or reference system carrying these charges. One implementation for the charge argument is to regulate the generators on balls, take variations whose weighted surface terms for these Killing fields vanish as the ball grows, and impose the zero value of the charges. We do not presume that generic matter data can obey this boundary problem.
2. A putative particle prescription has a regular weak-gravity expansion on the linearized state space or its distributional constraint completion. In the frozen limit it must recover the inner products as well as the transitions of arbitrary fixed-metric scalar packets, with no residual compensating hard charge in other sectors. A tensor-product lift with gravitational vacuum at leading order is the simplest case.

The surface condition is material. The existence of surface charges in flat slices is discussed in [Kastor and Traschen](https://arxiv.org/abs/hep-th/0206105). The global linearization-stability results [0810.5163](https://arxiv.org/abs/0810.5163) and [2610.24073](https://arxiv.org/abs/2610.24073) by themselves do not impose this condition in an open patch.

## 2. The constraint which persists as Newton's constant decreases

For a constant spatial translation $\xi$, integrate the ADM momentum constraint by parts. With the specified surface condition its generator is

$$
G_\xi=\int d^d x\,(\pi^{ij}{\cal L}_\xi g_{ij}+p_\phi{\cal L}_\xi\phi).
$$

The term linear in a metric fluctuation integrates to the omitted surface term, since the background momentum is spatially constant. The background metric has zero spatial derivative. Write $g=\bar g+\kappa h$ and $\pi=\bar\pi+\kappa^{-1}p_h$ for canonically scaled first variations. The surviving quadratic condition on reduced linear data is

$$
\mathbf P_{\rm TT}+\mathbf P_\phi=0,\qquad
(P_\phi)_i=\int p_\phi\,\partial_i\phi .
$$

The two powers of the gravitational coupling cancel. Pure linear gauge directions drop out of the quadratic symplectic generator. More generally for a background Killing field $X$ the first variation of its Hamiltonian is $\Omega(\delta,\mathcal L_X\bar\Phi)=0$ on the constraint phase space with no surface term. Differentiating again gives the quadratic moment map $\Omega(\delta,\mathcal L_X\delta)/2$ for the linearized representation. Equivalently smear the second-order constraints with the background Killing lapse and shift. Their adjoint linear operator annihilates that pair and the remaining boundary term vanishes by hypothesis. This gives the dilation constraint as well. This reasoning applies separately to in and out data, before imposing any interaction-dependent map.

On finite particle sectors translations act by total comoving momentum. The zero-total-momentum hyperplane is measure zero in the ordinary product momentum measures. Thus a normalizable invariant vector in the finite-particle Fock sum has no nonvacuum components. Even for approximate constraint implementations, the commuting matter and dressing momentum spectral measures obey

$$
\Pr(|P_\phi|>2b)\ \le\
\Pr(|P_\phi+P_{\rm dress}|>b)+\Pr(|P_{\rm dress}|>b),\qquad b>0 .
$$

This follows from the triangle inequality on their joint spectrum and does not require a product state. A cloud with total momentum going to zero in probability cannot recover a scalar packet supported away from zero. Many individually soft quanta with finite **total** momentum would violate assumption 2.

## 3. Distributional states do not restore the missing packet labels

There is a more refined test even for a scalar pair at rest. Consider group averaging of just the translation–dilation subgroup on the leading scalar sector. Use $n\ge2$, one-particle measure $d^d p$ and the dilation-covariant mode phase of the flat slicing. For the other sign convention replace $t$ by $-t$. On test wavefunctions

$$
(U(a,t)\psi)(p)=e^{ia\cdot P}e^{dnt/2}\psi(e^t p),\qquad P=\sum_i p_i .
$$

The group law is $(a,t)(b,u)=(a+e^t b,t+u)$. Left and right Haar measures are $e^{-dt}d^da\,dt$ and $d^da\,dt$. Use the inversion-symmetric geometric mean, as in [the group averaging prescription](https://arxiv.org/abs/gr-qc/9902045). In particular the nonunimodular factor cannot be omitted. This is the half-density implementation of the residual gauge quotient.

Choose $P$ and $D=d(n-1)$ relative coordinates $q$, absorbing the constant Jacobian into the normalization. Smear first on smooth compact wavefunctions away from $q=0$. Integrate translations distributionally to set $P=0$. The averaged form is, up to the fixed Fourier normalization,

$$
\int d^Dq\,dt\,\overline{\psi(0,q)}\,e^{Dt/2}\varphi(0,e^tq)
=\int_{S^{D-1}}d\Omega\,\overline{A\psi(\Omega)}A\varphi(\Omega),
$$

$$
A\psi(\Omega)=\int_0^\infty\frac{dr}{r}\,r^{D/2}\psi(0,r\Omega) .
$$

This uses only $q=r\Omega$ and $r'=e^t r$. The expression is finite and positive on this domain. One can use a Gaussian translation regulator and take the translation limit first. The radial supports give a compact interval of $t$ for overlapping test functions. The completion after dividing by null vectors is precisely $L^2$ of the shape sphere with the appropriate exchange symmetry, since one can choose a compact radial function of unit moment for any smooth allowed angular function. Additional constraints can reduce this space further.

In particular $r^{-D/2} f'(\log r)Y(\Omega)$ with nonconstant compact smooth $f$ and allowed $Y$ gives a nonzero center-of-mass packet with zero image. Extend it smoothly in $P$ with a compact bump equal to one at zero. This example is insensitive to the normalization of translation volume. For two particles even the relative **magnitude** has disappeared. Purely invariant distributions using a different density convention still identify the entire dilation orbit up to a fixed character. They cannot preserve all the radial inner products by a common normalization.

## 4. Consequence and escape conditions

Taking a trivially interacting matter theory already requires the frozen transition to reproduce the identity inner product of the null example. No operator on the indicated quotient can do so. Counterterms in a scattering kernel cannot fix a failure of the asymptotic-state embedding. This obstruction is independent of late-time convergence of scalar time integrals.

One can instead freeze the metric **before** imposing these gravitational constraints. Translations and dilation then act as physical background symmetries and the [fixed-metric asymptotic prescription](https://arxiv.org/abs/2309.07092) retains all packet labels. Alternatively allow surface charges, or add relational degrees of freedom with compensating charges. Neither modification is ruled out here. The distinction also explains why an [interacting gauge sector on a prescribed geometry](https://arxiv.org/abs/2610.20707) is not a counterexample. No prescription with nonzero gravitational surface charges is claimed.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
